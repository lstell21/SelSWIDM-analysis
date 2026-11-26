# Pipeline for the final batches (A19: analysis plan items 1-4 and 6-10).   Rscript tests/test_final_pipeline.R
#   1. The new and changed functions on hand-built inputs with known answers (items 1 and 4: test_mechanism.R,
#      test_phase3.R).
#   2. The pipeline targets on the current data.
source("tests/setup.R")


cat("\n## item 3: compare_groups(), mann_whitney_z(), cohen_d_ci()\n")
x <- c(1, 2, 2, 5); y <- c(2, 3, 4)
# ranks of (1, 2, 2, 5 | 2, 3, 4): 1, 3, 3, 7 | 3, 5, 6; U = 14 - 10 = 4, E(U) = 6, tie term 3^3 - 3 = 24,
# sd = sqrt(4 * 3 / 12 * (8 - 24 / 42)), z = (4 - 6 + 0.5) / sd
check("mann_whitney_z(): z from U with the tie-corrected variance and wilcox.test()'s continuity correction",
      isTRUE(all.equal(mann_whitney_z(x, y), -1.5 / sqrt(8 - 24 / 42))) &&
        isTRUE(all.equal(2 * pnorm(-abs(mann_whitney_z(x, y))), wilcox.test(x, y, exact = FALSE)$p.value)))
set.seed(1)
a <- rexp(400, 1); b <- rexp(300, 1.3)
cg <- suppressWarnings(compare_groups(a, b)); cg_rev <- suppressWarnings(compare_groups(b, a))
check("compare_groups(), outcomes: Mann-Whitney, signed z (> 0: first group larger), r = z / sqrt(n), p = 2 Phi(-|z|)",
      grepl("Wilcoxon", cg$method) && cg$Z > 0 && isTRUE(all.equal(cg_rev$Z, -cg$Z)) &&
        isTRUE(all.equal(cg$`effect size (r)`, cg$Z / sqrt(700))) && isTRUE(all.equal(cg$`p-value`, 2 * pnorm(-abs(cg$Z)))) &&
        cg$U == wilcox.test(a, b)$statistic && is.null(cg$is_normal))
r1 <- tanh(rnorm(500, 0.8, 0.3)); r0 <- tanh(rnorm(400, 0.5, 0.3))   # equal spreads on the z scale
cc <- compare_groups(r1, r0, is_correlation = TRUE)
z1 <- fisher_r_to_z(r1); z0 <- fisher_r_to_z(r0)
check("compare_groups(), correlations: Welch's t on Fisher z whatever the spreads (no Bartlett pre-test), d on z",
      cc$method == "Welch Two Sample t-test" && isTRUE(all.equal(unname(cc$t), unname(t.test(z1, z0)$statistic))) &&
        isTRUE(all.equal(cc$`effect size (cohen_d)`, cohen_d(z1, z0))) && cc$`effect size scale` == "Fisher z" &&
        isTRUE(all.equal(cc$desc_group1$mean, mean(r1))) && isTRUE(all.equal(cc$desc_group1_z$mean, mean(z1))))
d <- cc$`effect size (cohen_d)`; se <- sqrt(900 / (500 * 400) + d^2 / 1800)
check("cohen_d_ci(): d +- 1.96 sqrt((n1 + n2) / (n1 n2) + d^2 / (2 (n1 + n2))) (Hedges and Olkin)",
      isTRUE(all.equal(unname(cc$cohen_d_ci), d + c(-1, 1) * qnorm(0.975) * se)) && identical(names(cc$cohen_d_ci), c("lo", "hi")))
# A20: at the final batch sizes (about 47,000 runs per condition) integer n1 * n2 overflowed to NA
set.seed(2)
xa <- round(runif(50000), 3); ya <- round(runif(50000), 3)
za <- withCallingHandlers(mann_whitney_z(xa, ya), warning = function(w) stop("warning: ", conditionMessage(w)))
check("mann_whitney_z() and cohen_d_ci() at 50,000 runs per group: finite, no integer overflow, p as wilcox.test()",
      is.finite(za) && isTRUE(all.equal(2 * pnorm(-abs(za)), wilcox.test(xa, ya)$p.value)) &&
        all(is.finite(cohen_d_ci(0.5, 50000L, 50000L))) &&
        isTRUE(all.equal(unname(cohen_d_ci(0.5, 50000L, 50000L)), 0.5 + c(-1, 1) * qnorm(0.975) * sqrt(1e5 / 2.5e9 + 0.25 / 2e5))))


cat("\n## item 2: burn-in from the data (add_phase_time(), the time axis of Figure 1)\n")
# one BOTH run with a 30-round burn-in: static arm 31-34, dynamic arm 35-38, post-epidemic 39-40
both <- data.frame(sim.cnt = 1, sim.round = 1:40,
                   sim.stage = c(rep("pre-epidemic", 30), rep("active-epidemic", 3), "stopped-epidemic",
                                 rep("active-epidemic", 3), "stopped-epidemic", rep("post-epidemic", 2)),
                   nb.ep.structure = c(rep("static", 34), rep("dynamic", 6)))
ph <- add_phase_time(both)
check("add_phase_time(): with a 30-round burn-in each arm's outbreak starts at t.phase 31 (burn-in + 1)",
      identical(ph$t.phase[ph$phase == "static"], c(31, 32, 33, 34)) && identical(ph$t.phase[ph$phase == "dynamic"], c(31, 32, 33, 34)) &&
        identical(ph$t.phase[ph$phase == "post"], c(35, 36)) && identical(ph$t.phase[ph$phase == "pre"], as.numeric(1:30)))
dyn <- function(zeta) do.call(rbind, lapply(1:2, function(i) data.frame(
  sim.cnt = i, nb.selective = c("selective", "random")[i], nb.ep.structure = "dynamic", sim.round = 1:(zeta + 6),
  sim.stage = c(rep("pre-epidemic", zeta), rep("active-epidemic", 5), "stopped-epidemic"),
  net.assortativity.risk.perception = runif(zeta + 6), net.clustering.av = runif(zeta + 6))))
lim <- function(p) p$scales$get_scales("x")$limits
check("plot_change_homophily() / plot_change_clustering(): x from 1 to burn-in + 30 (40 at 10 rounds, 60 at 30)",
      burn_in_rounds(dyn(30)) == 30 && identical(lim(plot_change_homophily(dyn(30))), c(1, 60)) &&
        identical(lim(plot_change_homophily(dyn(10))), c(1, 40)) && identical(lim(plot_change_clustering(dyn(30))), c(1, 60)))


cat("\n## item 6: the take-off threshold, the interval of the difference, reversal\n")
td <- data.frame(nb.isselective = rep(c(1, 0), each = 100),
                 net.dynamic.pct.rec = c(rep(c(0.03, 0.08, 0.15, 0.5), c(10, 10, 20, 60)), rep(c(0.03, 0.08, 0.15, 0.5), c(20, 10, 30, 40))))
t10 <- takeoff_test(td); t5 <- takeoff_test(td, takeoff_pct = 5); t20 <- takeoff_test(td, takeoff_pct = 20)
p1 <- 0.8; p0 <- 0.7
check("takeoff_test(): take-off share by threshold (10 %: 80 vs 70 %; 5 %: 90 vs 80 %; 20 %: 60 vs 40 %)",
      isTRUE(all.equal(c(t10$diff_pp, t5$diff_pp, t20$diff_pp), c(10, 10, 20))) &&
        identical(with_takeoff(td, takeoff_pct = 20)$takeoff, as.integer(td$net.dynamic.pct.rec > 0.2)))
check("... with the 95 % Wald interval of the difference, selective - random",
      isTRUE(all.equal(c(t10$diff_lo_pp, t10$diff_hi_pp),
                       100 * ((p1 - p0) + c(-1, 1) * qnorm(0.975) * sqrt(p1 * (1 - p1) / 100 + p0 * (1 - p0) / 100)))) &&
        t10$diff_interval == "Wald")
rv <- takeoff_reversal(data.frame(design = "main", scope = "< 0.05", part = "takeoff", takeoff_pct = c(10, 5, 20),
                                  lo = c(1, -3, 0.5), hi = c(4, -1, 2)))
check("takeoff_reversal(): an AME whose interval excludes 0 at 10 % and the other way at 5 % is reversed",
      identical(rv$sign, c("+", "-", "+")) && identical(rv$reversed, c(FALSE, TRUE, FALSE)))


cat("\n## item 9: the top alpha band, the restricted refit below the shading boundary\n")
check("ALPHA_BAND_LABELS ends with 0.8-0.9 (bounds unchanged); the AME inventory follows",
      ALPHA_BAND_LABELS[5] == "0.8-0.9" && identical(ALPHA_BANDS[[5]], c(0.8, 1.01)) &&
        all(c("main | alpha 0.8-0.9 | final") %in% AME_INVENTORY$id) && !any(grepl("0.8-1.0", AME_INVENTORY$id)))
main_p <- tar_read(ss_data_filtered) %>% as_proportion()
r05 <- s_alpha_restricted(main_p, 0.5); r06 <- s_alpha_restricted(main_p, 0.6)
check("s_alpha_restricted(): runs strictly below the cut; at 0.5 the final data's refit (n 66,669, s x alpha -0.8164)",
      r05$n == 66669 && isTRUE(all.equal(r05$estimate, -0.81642198, tolerance = 1e-6)) &&
        r06$n == sum(main_p$nb.alpha < 0.6) && r06$cut == 0.6)


cat("\n## item 5: joint F rows for every interaction of the alpha spline\n")
set.seed(2)
w0s <- (tar_read(ss_data_w0_filtered) %>% as_proportion())[sample(52038, 6000), ]
tm0 <- table_model(W0_TERMS, w0s)
two <- c(W0_TERMS, paste0(ALPHA_SPLINE, ":nb.N"))
tm2 <- table_model(two, w0s)
dc <- center_predictors(w0s)
check("table_model(): with gamma only, the two rows and labels as before",
      identical(tm0$blocks$block, c("alpha (spline and its interaction with gamma)", "alpha x gamma (spline)")))
check("... with a second interaction (N): one row for the spline with both, one per interaction, each a joint F test",
      identical(tm2$blocks$block, c("alpha (spline and its interactions with gamma, N)", "alpha x gamma (spline)", "alpha x N (spline)")) &&
        isTRUE(all.equal(tm2$blocks$F[3], block_test(fit_quasi(two, dc), fit_quasi(setdiff(two, paste0(ALPHA_SPLINE, ":nb.N")), dc))$F)) &&
        tm2$blocks$df[1] == 12)


cat("\n## item 8: batch macros\n")
bt <- list(main = data.frame(nb.N = rep(c(80, 160), each = 3), net.pathlength.pre.epidemic.av = c(3, 3, 150, 3, 3, 3)),
           w0 = NULL,
           tie1 = data.frame(nb.N = 240, net.pathlength.pre.epidemic.av = c(3, 150, 150, 3)))
f <- tempfile(fileext = ".tex")
invisible(write_batch_macros(bt, data.frame(nb.selective = c("selective", "selective", "random", "selective", "random")),
                             list(share_above_015 = 0.835), data.frame(n = 10, cut = 0.6), f))
mac <- readLines(f); unlink(f)
def <- regmatches(mac, regexec("^\\\\expandafter\\\\def\\\\csname batch@([^\\\\]+)\\\\endcsname\\{(.*)\\}$", mac))
def <- def[lengths(def) == 3]; mv <- setNames(vapply(def, `[`, "", 3), vapply(def, `[`, "", 2))
check("write_batch_macros(): per batch perN, runs, excluded, excluded-pct, analyzed; NULL batches skipped",
      identical(unname(mv[c("main-perN", "main-runs", "main-excluded", "main-excluded-pct", "main-analyzed")]),
                c("\\num{3}", "\\num{6}", "\\num{1}", "16.7", "\\num{5}")) &&
        identical(unname(mv[c("tie1-perN", "tie1-excluded-pct", "tie1-analyzed")]), c("\\num{4}", "50.0", "\\num{2}")) &&
        !any(startsWith(names(mv), "w0-")))
check("... s split of the analyzed main-design runs, share with omega >= 0.15, restricted refit",
      identical(unname(mv[c("main-selective", "main-selective-pct", "main-random", "main-random-pct", "main-omega015-pct",
                            "main-restricted-n", "main-restricted-cut")]),
                c("\\num{3}", "60.0", "\\num{2}", "40.0", "83.5", "\\num{10}", "0.6")) && length(mv) == 2 * 5 + 7)


cat("\n## item 10: data checks and the burn-in descriptive\n")
old_designs <- DESIGNS
root <- paste0(gsub("\\", "/", tempfile("dc"), fixed = TRUE), "/")
dir.create(paste0(root, "split/s1"), recursive = TRUE)
writeLines(c("nb.alpha.random=true", "nb.alpha.random.min=0.0", "nb.alpha.random.max=0.9", "nb.N=80"),
           paste0(root, "split/s1/config.properties"))
DESIGNS$main <- list(split = paste0(root, "split"), prefix = root, structure = "dynamic")
set.seed(3)
good <- data.frame(nb.N = 80, nb.alpha = runif(2000, 0, 0.9), nb.omega = runif(2000), net.pathlength.pre.epidemic.av = 3,
                   nb.selective = rep(c("true", "false"), 1000))
check("dc_uniform(): KS against the configured range passes for U[0, 0.9] draws, fails for U[0, 1] draws",
      dc_uniform(list(main = good))$rows$status == "pass" &&
        dc_uniform(list(main = transform(good, nb.alpha = runif(2000))))$rows$status == "FAIL")
check("dc_run_counts(): 'not run' without batch-info.txt, pass / FAIL against its reps per N",
      dc_run_counts(list(main = good))$status == "not run" && {
        writeLines(c("ngrid           : 80", "reps per N      : 2000"), paste0(root, "batch-info.txt"))
        dc_run_counts(list(main = good))$status == "pass" && dc_run_counts(list(main = good[-1, ]))$status == "FAIL" })
sb <- dc_s_balance(list(main = good))
gap <- good; k <- which(gap$nb.selective == "true" & gap$nb.omega < 0.05)
gap$net.pathlength.pre.epidemic.av[k[seq_len(ceiling(0.8 * length(k)))]] <- 150   # 80 % of one condition in one band
check("dc_s_balance(): s share (binomial, Holm) and the exclusion gap within omega bands; each fails when it should",
      all(sb$status == "pass") && dc_s_balance(list(main = good[c(1:1000, seq(2, 2000, 2)), ]))$status[1] == "FAIL" &&
        dc_s_balance(list(main = gap))$status[2] == "FAIL")
rsb <- dyn(30); rsb$net.pct.inf <- ifelse(rsb$sim.stage == "pre-epidemic", 0, 5); rsb$net.pct.rec <- 0
bad1 <- rsb; bad1$net.pct.inf[3] <- 1
bad2 <- rsb[!(rsb$sim.cnt == 1 & rsb$sim.round == 31), ]
check("dc_burn_in(): pass when no burn-in round has an infection and every outbreak starts at burn-in + 1; else FAIL",
      dc_burn_in(list(main = rsb), list())$status == "pass" && dc_burn_in(list(main = bad1), list())$status == "FAIL" &&
        dc_burn_in(list(main = bad2), list())$status == "FAIL")
ok <- data_checks(list(main = good), list(main = rsb), list(), NULL, NULL, list(), NULL)
check("data_checks(): one table of checks 1-6; without a paired batch no check 4 (A37), tie-level checks 'not run' without their data",
      !any(ok$status == "FAIL") && !any(grepl("^4", ok$check)) && all(ok$status[grepl("^5", ok$check)] == "not run"))
DESIGNS$p3 <- DESIGNS$main   # the synthetic batch-info and config, as for main
okp <- data_checks(list(main = good, paired = good), list(main = rsb), list(), check2 = list(), check3 = NULL)
check("... with a paired batch (scope \"all\"): check 4, 'not run' without the start and frozen checks",
      !any(okp$status == "FAIL") && sum(grepl("^4", okp$check)) == 2 && all(okp$status[grepl("^4", okp$check)] == "not run"))
check_error("... and it stops the pipeline when a check fails",
            data_checks(list(main = good[c(1:1000, seq(2, 2000, 2)), ]), list(main = rsb), list(), NULL, NULL, list(), NULL),
            "data checks failed")
DESIGNS <- old_designs; unlink(root, recursive = TRUE)
rb <- dyn(30); rb$nb.N <- 80; rb$nb.alpha <- ifelse(rb$sim.cnt == 1, 0.15, 0.25)
rb$net.degree.av <- ifelse(rb$sim.round == 30, 7.5 + 0.1 * rb$sim.cnt, 7)
rb$net.clustering.av <- 0.4; rb$net.assortativity.risk.perception <- 0.2
bc <- burn_in_change(list(main = rb))
check("burn_in_change(): value at round 30 - value at round 25, by N and alpha bin, pooled over s",
      isTRUE(all.equal(bc$mean_change[bc$quantity == "degree"], c(0.6, 0.7))) &&
        identical(bc$alpha_bin[bc$quantity == "degree"], c("(0.1,0.2]", "(0.2,0.3]")) &&
        all(bc$mean_change[bc$quantity != "degree"] == 0))
check("... and one row saying why when the burn-in is shorter than 30 rounds",
      nrow(burn_in_change(list(main = dyn(10)))) == 1 && grepl("not computable", burn_in_change(list(main = dyn(10)))$note))


cat("\n## item 7: precision\n")
ame <- data.frame(key = c("fs-w1", "fs-pooled", "m2-main-om0", "to-w1", "fs-a5"),
                  statement = "s", outcome = "final size", model_target = c("gradient_main", "gradient_main", "test_c3",
                                                                            "twopart_main", "s_by_alpha"),
                  conditioning = c("averaged over the band's runs", "averaged over all runs", "omega = 0; averaged over all runs",
                                   "averaged over the band's runs", "averaged over the band's runs"),
                  ame_pp = c(3, -1, 2, 6, 0), lo = c(1, -1.4, 1.2, 3.4, -1), hi = c(5, -0.6, 2.8, 8.6, 1), n = 100)
pr <- precision_table(ame, list(welch = data.frame(delta_mean_diff = -1.1, ci_lo = -1.8, ci_hi = -0.4, n_selective = 50, n_random = 50)),
                      list(diff_pp = 3.4, diff_lo_pp = 2.8, diff_hi_pp = 4.0, table = matrix(1:4, 2)),
                      list(`effect size (cohen_d)` = 0.66, cohen_d_ci = c(lo = 0.64, hi = 0.68)), NULL,
                      list(results = data.frame(subset = "all", nb.selective = "selective - random", statistic = "share_formed",
                                                estimate = 0.002, lo = -0.004, hi = 0.008), runs_connected = 4000),
                      list(criteria = list(b_diff_vs_low = c(diff = 45, lo = 40, hi = 50), b_diff_vs_high = c(diff = 50, lo = 45, hi = 55))))
hw <- setNames(pr$rows$half_width, pr$rows$key)
check("precision_table(): the half-width of every interval (pp, d, infections per run), band and batch",
      isTRUE(all.equal(unname(hw[c("fs-w1", "fs-pooled", "p3-delta", "to-w0-unadj", "c1-d-main", "h1-share", "h3-low")]),
                       c(2, 0.4, 0.7, 0.6, 0.02, 0.6, 5))) &&
        identical(pr$rows$scope[pr$rows$key %in% c("fs-w1", "fs-a5")], c("< 0.05", "alpha 0.8-0.9")) &&
        isTRUE(all.equal(pr$rows$mde80, (qnorm(0.975) + qnorm(0.8)) * pr$rows$half_width / qnorm(0.975))))
check("... batch-max: the widest whole-batch effect in pp (not a conditional one: m2-main-om0); band-max: omega < 0.05",
      pr$batch_max$key == "p3-delta" && pr$band_max$key == "to-w1" && !pr$rows$whole_batch[pr$rows$key == "m2-main-om0"])
f <- tempfile(fileext = ".tex"); invisible(write_precision_macros(pr, f)); pm <- readLines(f)
check("write_precision_macros(): \\halfw{key} for every row plus batch-max and band-max",
      any(pm == "\\expandafter\\def\\csname halfw@batch-max\\endcsname{0.70}") &&
        any(pm == "\\expandafter\\def\\csname halfw@band-max\\endcsname{2.60}") &&
        any(pm == "\\expandafter\\def\\csname halfw@c1-d-main\\endcsname{0.020}") &&
        sum(startsWith(pm, "\\expandafter")) == nrow(pr$rows) + 2)
invisible(write_precision_table(pr, f)); pt <- readLines(f); unlink(f)
check("write_precision_table(): two header lines and one row per estimate of the plan's table that exists",
      sum(grepl("\\\\\\\\$", pt)) == 2 + sum(names(PRECISION_TABLE_ROWS) %in% pr$rows$key))


cat("\n## pipeline targets (current data)\n")
dcr <- tryCatch(tar_read(data_check_results), error = function(e) NULL)
if (is.null(dcr)) {
  cat("data_check_results not built -- pipeline section skipped\n")
} else {
  # A37: the paired batch's six checks (1, 2, 3, two of 4, 6) in scope "all" only
  check(sprintf("data checks on the final data: %d checks, all pass (none fails, none 'not run'); the paired batch's in scope \"all\" only",
                if (scope_all) 26 else 20),
        nrow(dcr) == (if (scope_all) 26 else 20) && all(dcr$status == "pass") && (sum(dcr$batch == "paired") == 6) == scope_all)
  c2 <- tar_read(test_c2); c2w <- tar_read(test_c2_w0); c1 <- tar_read(test_c1)
  check("C2: signed z (main negative, omega = 0 positive), |z| = -qnorm(p / 2), r = z / sqrt(n)",
        c2$Z < 0 && c2w$Z > 0 && isTRUE(all.equal(abs(c2$Z), -qnorm(c2$`p-value` / 2))) &&
          isTRUE(all.equal(c2$`effect size (r)`, c2$Z / sqrt(c2$N))))
  check("C1: Welch on Fisher z, Cohen's d inside its interval",
        c1$method == "Welch Two Sample t-test" && c1$cohen_d_ci[["lo"]] < c1$`effect size (cohen_d)` &&
          c1$cohen_d_ci[["hi"]] > c1$`effect size (cohen_d)`)
  if (scope_all) {
    pw <- tar_read(paired_p3)$welch
    check("paired batch (final data): difference in mean Delta -0.65 pp [-1.16, -0.15], p = .011",
          isTRUE(all.equal(round(c(pw$delta_mean_diff, pw$ci_lo, pw$ci_hi), 2), c(-0.65, -1.16, -0.15))) && round(pw$p, 3) == 0.011)
  } else {
    cat("paired batch: scope \"all\" only (A37) -- skipped\n")
  }
  sr <- tar_read(s_alpha_below_cut)
  check("restricted refit below the shading boundary of the main design (final data: alpha < 0.5)",
        sr$cut == shade_of(tar_read(shading), "main")[["from"]] && sr$n == sum(tar_read(ss_data_filtered)$nb.alpha < sr$cut))
  bm <- readLines("reports/batch_macros.tex")
  check(sprintf("reports/batch_macros.tex: %d keys (the paired batch's 5 in scope \"all\" only); main 120,000 runs, 94,294 analyzed, 47,485 selective (50.4 %%)",
                if (scope_all) 32 else 27),
        sum(startsWith(bm, "\\expandafter")) == (if (scope_all) 32 else 27) &&
          any(grepl("batch@paired-", bm, fixed = TRUE)) == scope_all &&
          all(c("\\expandafter\\def\\csname batch@main-runs\\endcsname{\\num{120000}}",
                "\\expandafter\\def\\csname batch@main-analyzed\\endcsname{\\num{94294}}",
                "\\expandafter\\def\\csname batch@main-selective\\endcsname{\\num{47485}}",
                "\\expandafter\\def\\csname batch@main-selective-pct\\endcsname{50.4}") %in% bm))
  ts <- tar_read(takeoff_sensitivity_pp); am <- tar_read(ame_pp_main)
  ten <- ts[ts$takeoff_pct == 10 & ts$design == "main", ]
  check("take-off sensitivity: 7 scopes x 2 parts x 3 thresholds; the 10 % rows are ame_pp_main's",
        nrow(ts) == 42 && setequal(ts$takeoff_pct, c(5, 10, 20)) &&
          isTRUE(all.equal(ten$ame_pp, am$ame_pp[match(paste(ten$scope, ten$part), paste(am$scope, am$part))])))
  pr <- tar_read(precision)
  check("precision: every AME of the inventory has a half-width; batch-max and band-max in the macros",
        all(unique(tar_read(ame_pp_table)$key) %in% pr$rows$key) &&
          any(grepl("halfw@batch-max", readLines("reports/precision_macros.tex"))))
  bc <- tar_read(burn_in_changes)
  check("burn-in descriptive (final data, burn-in 30): rows for main, w0 (and paired in scope \"all\"), none 'not computable'",
        nrow(bc) > 0 && setequal(unique(bc$batch), c("main", "w0", if (scope_all) "paired")) && !any(grepl("not computable", bc$note)))
  check("mechanism: the early windows from the batches' burn-in (final data: rounds 31-35 for H1, 31 and 40 for H3)",
        identical(as.numeric(tar_read(mech_h1)$early_rounds), as.numeric(31:35)) &&
          identical(as.numeric(tar_read(mech_h3)$early_rounds), c(31, 40)))
}

done()
