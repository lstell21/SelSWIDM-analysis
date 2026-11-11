# Phase 3 functions (R/04_phase3.R) on synthetic BOTH data, until the smoke
# test exists.   Rscript tests/test_phase3.R
#   - the guards: no data -> NULL; a 12-run batch -> paired/placebo/check work,
#     the full-batch analyses return NULL
#   - the analyses on >= 1000 synthetic runs built from the main design with
#     gamma < 0.2: the "static arm" is the dynamic outcome of another, randomly
#     drawn run, so it is independent of s and the placebo must find ~0
#   - check_layout() and check_static_frozen() catch what they should
source("tests/setup.R")
quiet <- function(x) suppressMessages(x)


cat("\n## no data yet: the pipeline's p3 targets return NULL\n")
empty <- with_synth_design(file.path(tempfile("nop3"), "split"), design_manifest("p3"))
check("manifest of a missing split is empty", nrow(empty) == 0 && !design_has_data(empty))
check("read targets return NULL", is.null(quiet(read_ss_data_p3(TRUE, empty))) && is.null(quiet(read_rs_data_p3(empty))))
check("check_layout() returns NULL", is.null(quiet(check_layout("p3", empty))))
check("every analysis returns NULL on NULL data",
      all(vapply(list(paired_comparison, placebo_static_arm, alpha_bins_both_arms, model_both_arms,
                      omega_gradient_both_arms, twopart_both_arms, check_static_frozen,
                      plot_homophily_dynamic_arm, plot_alpha_bins_both_arms),
                 function(f) is.null(quiet(f(NULL))), logical(1))))
check("export_plots_if(NULL) writes nothing", is.null(export_plots_if(NULL, "p3_never", 10, 10)))


cat("\n## a 12-run synthetic batch (smoke-test size)\n")
root <- file.path(tempfile("p3synth"), "split")
write_synth_split(root, dirs = c("a", "b", "c"), sims_per_dir = c(4, 4, 4))
with_synth_design(root, {
  man <- design_manifest("p3")
  check("manifest lists the CSVs and batch-info.txt",
        design_has_data(man) && any(grepl("batch-info\\.txt$", man$path)))
  lay <- check_layout("p3", man)
  check("check_layout(): 3 directories, 12 simulations, matches batch-info.txt",
        lay$n_dirs == 3 && lay$total == 12 && isTRUE(lay$total_matches) && all(lay$per_dir$ok))
  ss <- quiet(read_ss_data_p3(TRUE, man)); ssc <- quiet(read_ss_data_p3(FALSE, man)); rs <- quiet(read_rs_data_p3(man))
  check("ss_data_p3_*: read with the paired outcome added",
        nrow(ssc) == 12 && nrow(ss) == 9 && all(c("delta.pct.rec", "takeoff.static", "takeoff.dynamic") %in% names(ss)))
  check("rs_data_p3_filtered: phases added", all(c("phase", "t.phase") %in% names(rs)))
  pc <- quiet(paired_comparison(ss))
  check("paired_comparison() works on the small batch: Welch row and Mann-Whitney row, no signed-rank rows",
        nrow(pc$by_condition) == 2 && nrow(pc$welch) == 1 && nrow(pc$mann_whitney) == 1 && is.null(pc$signed_rank) &&
          isTRUE(all.equal(sum(pc$by_condition$n), nrow(ss))))
  check("... shares reduced / unchanged / increased sum to 1",
        isTRUE(all.equal(rowSums(pc$by_condition[, c("share_reduced", "share_unchanged", "share_increased")]), c(1, 1),
                         check.attributes = FALSE)))
  pl <- quiet(suppressWarnings(placebo_static_arm(ss)))
  check("placebo_static_arm(): unadjusted estimate on the small batch, adjusted skipped",
        is.data.frame(pl$unadjusted) && is.finite(pl$unadjusted$se) && is.null(pl$adjusted))
  ck <- check_static_frozen(rs)
  check("check_static_frozen() passes: frozen while infected, ties revised only in the stopped round",
        ck$n_sims == 9 && ck$max_range_degree == 0 && ck$max_range_assortativity == 0 && ck$max_range_clustering == 0)
  check("... the synthetic stopped round does change (so the pass is not trivial)",
        all(rs %>% filter(phase == "static") %>% group_by(sim.cnt) %>%
              summarise(ch = diff(range(net.clustering.av)) > 0) %>% pull(ch)))
  sh <- ck$start_network_shift
  expect <- rs %>% filter(phase == "static") %>% group_by(sim.cnt) %>% arrange(sim.round, .by_group = TRUE) %>%
    summarise(sel = first(nb.selective),
              dd = last(net.degree.av) - nth(net.degree.av, -2),
              dc = last(net.clustering.av) - nth(net.clustering.av, -2),
              dh = last(net.assortativity.risk.perception) - nth(net.assortativity.risk.perception, -2), .groups = "drop")
  check("start_network_shift(): stopped round vs last active static round, all synthetic runs changed",
        sh$n_sims == 9 && sh$share_changed == 1 && all(sh$by_condition$share_changed == 1))
  check("... mean changes by condition match a direct computation",
        isTRUE(all.equal(sh$by_condition$mean_d_degree, as.vector(tapply(expect$dd, expect$sel, mean)))) &&
          isTRUE(all.equal(sh$by_condition$mean_d_clustering, as.vector(tapply(expect$dc, expect$sel, mean)))) &&
          isTRUE(all.equal(sh$by_condition$mean_abs_d_homophily, as.vector(tapply(abs(expect$dh), expect$sel, mean)))))
  check("... with a test per measure between conditions",
        identical(sh$tests$measure, c("share_changed", "d_degree", "d_clustering", "d_homophily")))
  check("full-batch analyses skip below P3_MIN_N",
        all(vapply(list(alpha_bins_both_arms, model_both_arms, omega_gradient_both_arms, twopart_both_arms),
                   function(f) is.null(quiet(f(ss))), logical(1))))
  pp <- plot_homophily_dynamic_arm(rs)
  check("plot_homophily_dynamic_arm() builds", inherits(pp, "ggplot") && !is.null(ggplot_build(pp)))
  i <- which(rs$phase == "static" & rs$sim.stage == "active-epidemic")[2]
  for (v in c("net.clustering.av", "net.assortativity.risk.perception", "net.degree.av")) {
    thawed <- rs; thawed[[v]][i] <- thawed[[v]][i] + 1e-6
    check_error(sprintf("check_static_frozen() stops when %s changes in an active static round", v),
                check_static_frozen(thawed), "infection was active in the static arm")
  }
})
unlink(dirname(root), recursive = TRUE)


cat("\n## check_layout() failures\n")
root <- file.path(tempfile("p3bad"), "split")
write_synth_split(root, dirs = c("a", "b"), sims_per_dir = c(3, 3))
rs_file <- file.path(root, "a", "data", "nunnerbuskens", "round-summary.csv")
rsa <- read.csv(rs_file, sep = ";"); last <- max(which(rsa$sim.round == 1))
write.table(rsa[seq_len(last - 1), ], rs_file, sep = ";", row.names = FALSE, quote = FALSE)   # partial directory
with_synth_design(root, check_error("a directory with a missing round-summary run stops",
                                    check_layout("p3", design_manifest("p3")), "disagree in a"))
unlink(dirname(root), recursive = TRUE)
root <- file.path(tempfile("p3bad2"), "split")
write_synth_split(root, dirs = c("a", "b"), sims_per_dir = c(3, 3), batch_info = 7)
with_synth_design(root, check_error("a total that disagrees with batch-info.txt stops",
                                    check_layout("p3", design_manifest("p3")), "states 7"))
unlink(dirname(root), recursive = TRUE)
check("batch_info_count(): smoke test, 6 N levels x 2 reps = 12 (not the --reps on the command line)",
      { f <- tempfile(); write_batch_info(f, reps = 2); batch_info_count(f) == 12 })
check("batch_info_count(): five chunks of 6 x 2000 = 60,000",
      { d <- tempfile(); fs <- file.path(d, sprintf("c%d-batch-info.txt", 1:5))
        for (f in fs) write_batch_info(f, reps = 2000); batch_info_count(fs) == 60000 })
check("batch_info_count() is NA without ngrid / reps per N",
      { f <- tempfile(); writeLines("command : ./batch/run-batch.sh --reps 2", f); is.na(suppressWarnings(batch_info_count(f))) })
check("batch_info_count() of no files is NA", is.na(batch_info_count(character(0))))
root <- file.path(tempfile("p3prov"), "split")
write_synth_split(root, dirs = c("c1-n80-s1", "c2-n80-s1"), sims_per_dir = c(3, 5), batch_info = NULL)
prov <- file.path(dirname(root), "provenance")
write_batch_info(file.path(prov, "c1-batch-info.txt"), ngrid = "80", reps = 3)
write_batch_info(file.path(prov, "c2-batch-info.txt"), ngrid = "80", reps = 5)
writeLines("decoy", file.path(dirname(root), "batch-info.txt"))   # chunk files take precedence
with_synth_design(root, {
  lay <- check_layout("p3", design_manifest("p3"))
  check("check_layout(): chunked provenance/ layout, totals summed over chunk files",
        lay$total == 8 && lay$batch_info_total == 8 && isTRUE(lay$total_matches) &&
          identical(lay$batch_info_files, c("c1-batch-info.txt", "c2-batch-info.txt")))
  check("design_manifest() includes the provenance files", sum(grepl("provenance/", design_manifest("p3")$path)) == 2)
})
unlink(dirname(root), recursive = TRUE)


cat("\n## full-batch analyses on >= 1000 synthetic runs (main design, gamma < 0.2)\n")
set.seed(3)
big <- tar_read(ss_data_filtered) %>% filter(nb.gamma < 0.2) %>%
  mutate(nb.ep.structure = "both",
         net.static.pct.rec = sample(net.dynamic.pct.rec)) %>%   # independent of s by construction
  with_static_outcome()
cat("synthetic runs:", nrow(big), "\n")
pl <- placebo_static_arm(big)
check("placebo: adjusted model fitted on the static arm", is.data.frame(pl$adjusted))
check("placebo: s coefficient indistinguishable from zero (|z| < 3)", abs(pl$adjusted$estimate / pl$adjusted$se) < 3)
n_s_terms <- sum(grepl("nb.isselective", MAIN_TERMS, fixed = TRUE))   # s and its interactions: 5 on the final data
check(sprintf("placebo: joint F test of the %d s terms of Model 2, %d df, not significant", n_s_terms, n_s_terms),
      is.data.frame(pl$joint) && pl$joint$df == n_s_terms && pl$joint$p > 0.001 &&
        grepl("nb.isselective:nb.omega", pl$joint$terms))
check("... equals anova() of Model 2 with vs without the s terms",
      isTRUE(all.equal(pl$joint$F, anova(fit_quasi(MAIN_TERMS[!grepl("isselective", MAIN_TERMS)], big %>% as_proportion(), "net.static.pct.rec"),
                                         fit_quasi(MAIN_TERMS, big %>% as_proportion(), "net.static.pct.rec"), test = "F")$F[2])))
ab <- alpha_bins_both_arms(big)
check("alpha_bins_both_arms(): both arms in 0.025-wide gamma bands",
      setequal(unique(ab$bins$arm), c("static", "dynamic")) &&
        setequal(unique(ab$bins$gamma_band), c("0.100-0.125", "0.125-0.150", "0.150-0.175", "0.175-0.200")))
check("alpha_bins_both_arms()$by_condition: reacting arm per condition, 0.05-wide gamma bands",
      setequal(unique(ab$by_condition$nb.selective), c("random", "selective")) &&
        setequal(unique(ab$by_condition$gamma_band), c("0.10-0.15", "0.15-0.20")) &&
        !anyNA(ab$by_condition$fit))
check("... each condition fitted on its own runs",
      { r <- ab$by_condition %>% filter(nb.selective == "random", gamma_band == "0.10-0.15")
        sum(r$n) == nrow(big %>% filter(nb.selective == "random", nb.gamma < 0.15, nb.alpha <= 0.9)) })
check("... difference = dynamic - static per bin",
      isTRUE(all.equal(ab$difference$dynamic_minus_static, ab$difference$dynamic - ab$difference$static)))
pab <- plot_alpha_bins_both_arms(ab)
check("... plot with the arms as line types builds",
      inherits(pab, "ggplot") && !is.null(ggplot_build(pab)) && "linetype" %in% names(pab$mapping))
mo <- model_both_arms(big)
check("model_both_arms(): dynamic arm keeps the s terms, static arm has none",
      any(grepl("nb.isselective", mo$dynamic$coefficients$term)) &&
        !any(grepl("nb.isselective", mo$static$coefficients$term)) &&
        all.vars(formula(mo$static$model))[1] == "net.static.pct.rec")
og <- omega_gradient_both_arms(big)
check("omega_gradient_both_arms(): dynamic arm, delta (pp, main) and delta (empirical logits)",
      nrow(og$dynamic$bands) == 6 && nrow(og$delta_pp$bands) == 6 && nrow(og$delta_elogit$bands) == 6 &&
        og$main_version == "delta_pp")
check("... the dynamic-arm gradient equals omega_gradient() on the dynamic outcome",
      isTRUE(all.equal(og$dynamic, omega_gradient(big %>% as_proportion()))))
check("empirical_logit() is symmetric and finite at 0 and 100 %",
      isTRUE(all.equal(empirical_logit(c(0, 50, 100), 80), c(-1, 0, 1) * log(80.5 / 0.5))))
tp <- twopart_both_arms(big)
check("twopart_both_arms(): both arms and the take-off test",
      nrow(tp$dynamic) == 1 && nrow(tp$static) == 1 && !is.null(tp$takeoff_dynamic$chisq))
pc <- paired_comparison(big)
sel <- big$delta.pct.rec[big$nb.isselective == 1]; rand <- big$delta.pct.rec[big$nb.isselective == 0]
tt <- t.test(sel, rand)
check("paired_comparison() (A19 item 4): main row = difference in mean delta with its 95 % Welch interval and p",
      isTRUE(all.equal(c(pc$welch$delta_mean_diff, pc$welch$ci_lo, pc$welch$ci_hi, pc$welch$p),
                       c(mean(sel) - mean(rand), tt$conf.int[1:2], tt$p.value))))
check("... supplement row = Mann-Whitney with the signed z of compare_groups()",
      isTRUE(all.equal(pc$mann_whitney$p, wilcox.test(sel, rand)$p.value)) &&
        isTRUE(all.equal(pc$mann_whitney$z, mann_whitney_z(sel, rand))))
d <- big %>% filter(nb.omega >= OMEGA_BANDS[[4]][1], nb.omega < OMEGA_BANDS[[4]][2])
hc <- ols_hc1(make_formula(STRATUM_TERMS, "delta.pct.rec"), d)
fit <- lm(make_formula(STRATUM_TERMS, "delta.pct.rec"), data = d)
check("omega_gradient_lm() (A19 item 4): OLS estimate, HC1 standard error (not the classical one), p on n - k df",
      isTRUE(all.equal(og$delta_pp$bands$estimate[4], unname(coef(fit)["nb.isselective"]))) &&
        isTRUE(all.equal(og$delta_pp$bands$se[4], unname(hc$se["nb.isselective"]))) &&
        !isTRUE(all.equal(og$delta_pp$bands$se[4], summary(fit)$coefficients["nb.isselective", 2])) &&
        isTRUE(all.equal(og$delta_pp$bands$p[4], 2 * pt(-abs(og$delta_pp$bands$estimate[4] / og$delta_pp$bands$se[4]),
                                                          hc$n - hc$k))))

cat("\n## A13: paired start of the re-run's paired batch\n")
check("check_paired_start(): NULL without data or without the column (the manuscript's batch)",
      is.null(check_paired_start(NULL)) && is.null(check_paired_start(big)))
check("... counts the pairs when every one starts identical (true/TRUE)",
      identical(check_paired_start(data.frame(paired.start.identical = c("true", "true", TRUE))),
                data.frame(pairs = 3L, identical = 3L)))
check_error("... stops if one pair does not", check_paired_start(data.frame(paired.start.identical = c("true", "false"))),
            "not true in 1 of 2")
check("the final data (rerun) is the default and reads data/rerun/<batch>/; the earlier batches keep their roots",
      DATA_SET == "rerun" && DESIGNS$main$split == "./data/rerun/main/split" && DESIGNS$p3$split == "./data/rerun/paired/split" &&
        SS_DATA_COMPLETE_PATH == "./data/rerun/main/simulation-summary-complete.csv" &&
        DATA_ROOTS$manuscript$main[["root"]] == "./data/" && DATA_ROOTS$manuscript$w0[["root"]] == "./data/runB/" &&
        DATA_ROOTS$manuscript$w0[["split"]] == "merged")

done()
