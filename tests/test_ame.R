# Effects of s in percentage points (R/06_ame.R).   Rscript tests/test_ame.R
#   1. ame_s() on a hand-built logistic model with known answers.
#   2. The pipeline's ame_pp_* targets: every coefficient as printed is
#      reproduced, the CSV matches, and the band AMEs match Claude Science's
#      independent Python values (point estimates, within 0.1 pp).
#   3. A4: the Model 2 rows recomputed as AMEs, the keys, the number format
#      and the macro file.
#   4. A13: the earlier (preprint) batch is retired.
source("tests/setup.R")


cat("\n## ame_s() on a hand-built model\n")
set.seed(1)
n <- 4000
toy <- data.frame(nb.isselective = rep(0:1, n / 2), nb.omega = runif(n), nb.N = sample(c(80, 480), n, TRUE))
toy$y <- rbinom(n, 1, plogis(-0.5 + 0.8 * toy$nb.isselective - 1.2 * toy$nb.omega * toy$nb.isselective +
                              0.002 * toy$nb.N))
fit <- glm(y ~ nb.isselective * nb.omega + nb.N, family = binomial, data = toy)
pr <- function(d, s) predict(fit, transform(d, nb.isselective = s), type = "response")
a <- ame_s(fit, B = 500)
check("AME = 100 * mean difference of predict(type = 'response') over the sample",
      isTRUE(all.equal(a$ame_pp, 100 * mean(pr(toy, 1) - pr(toy, 0)))))
check("... b_model is the mean log-odds difference (b_s + b_sw * mean omega)",
      isTRUE(all.equal(a$b_model, unname(coef(fit)["nb.isselective"] +
                                          coef(fit)["nb.isselective:nb.omega"] * mean(toy$nb.omega)))))
check("... the 95 % simulation interval contains the estimate", a$lo < a$ame_pp && a$ame_pp < a$hi)
m <- ame_s(fit, set = list(nb.omega = 0), at_means = TRUE, B = 500)
at <- data.frame(nb.omega = 0, nb.N = mean(toy$nb.N))
check("at_means with omega set: one case, omega = 0, N at its mean",
      isTRUE(all.equal(m$ame_pp, 100 * unname(pr(at, 1) - pr(at, 0)))) &&
        isTRUE(all.equal(m$b_model, unname(coef(fit)["nb.isselective"]))))
v <- ame_s(fit, set = list(nb.N = 80), B = 500)
check("set without at_means: N = 80 for every run, averaged over the sample",
      isTRUE(all.equal(v$ame_pp, 100 * mean(pr(transform(toy, nb.N = 80), 1) - pr(transform(toy, nb.N = 80), 0)))))
check("the draws are reproducible (fixed seed)", identical(attr(ame_s(fit, B = 500), "sims"), attr(a, "sims")))
check("ame_matrix() rebuilds the model matrix from the data",
      isTRUE(all.equal(unname(ame_matrix(fit, toy)), unname(model.matrix(fit)))))
pc <- predict_draws_ci(fit, toy[1:50, ], B = 500)
check("predict_draws_ci(): the curve is predict(type = 'response'), the band holds it, reproducible (A13)",
      isTRUE(all.equal(pc$fit, unname(predict(fit, toy[1:50, ], type = "response")))) &&
        all(pc$lo < pc$fit & pc$fit < pc$hi) && identical(predict_draws_ci(fit, toy[1:50, ], B = 500), pc))


cat("\n## pipeline targets\n")
tab <- tar_read(ame_pp_table)
# A37: the paired batch's statements (6 rows, 6 keys) in scope "all" only
in_scope <- scope_all | !AME_INVENTORY$model_target %in% AME_PAIRED_TARGETS
check(sprintf("ame_pp_table: %d statements (the paired batch's in scope \"all\" only), every one with an effect and a CI", nrow(tab)),
      nrow(tab) == sum(in_scope) && identical(tab$key, AME_INVENTORY$key[in_scope]) && !anyNA(tab[, c("ame_pp", "lo", "hi")]))
dec <- nchar(sub(".*\\.", "", tab$b_printed))
# final data (A20, 9-10 Nov 2026), at the decimals the manuscript printed; b_printed holds the earlier data's values
b_final <- c(0.225, 0.154, 0.025, -0.177, -0.172, -0.124, -0.080, -0.069, 0.175, 0.175, 0.37, 0.35, 0.06, -0.03, -0.24,
             -0.20, -0.03, -0.05, -0.060, -0.075, 0.105, -0.078, -0.262, 0.075, -0.112, -0.195, -0.070, -0.075, 0.075,
             -0.195, -0.070, -0.075, 0.023, -0.180, 0.097, 0.175, 0.175, 0.33, 0.03, -0.075, -0.082, 0.071, 0.278, 0.225,
             0.154, 0.175, -0.021, -0.152, -0.192, -0.053, 0.196, 0.101, -0.080)[in_scope]
check("every coefficient, at the decimals the manuscript printed, equals the final data's value (A20)",
      length(b_final) == nrow(tab) && all(abs(round(tab$b_model, dec) - b_final) < 1e-9))
check("every interval contains its estimate", all(tab$lo <= tab$ame_pp & tab$ame_pp <= tab$hi))
csv <- read.csv(tar_read(ame_pp_csv))
check("reports/ame_pp.csv holds the table (rounded to 0.001 pp)",
      identical(csv$location, tab$location) && all(abs(csv$ame_pp - tab$ame_pp) < 6e-4))

main <- tar_read(ame_pp_main); w0 <- tar_read(ame_pp_omega0)
bands <- c("< 0.05", "0.05-0.15", "0.15-0.35", "0.35-0.65", "0.65-0.85", "> 0.85")
# omega = 0, then the main-design bands; final data (A20). (Claude Science's values of 22 Oct were the earlier data's.)
cs <- list(final       = c(2.25, 2.84, 1.96, 0.34, -2.60, -2.64, -1.92),
           takeoff     = c(3.97, 4.21, 4.12, 2.34, -0.38, -0.69, -0.60),
           conditional = c(0.34, 0.65, -0.31, -1.24, -3.33, -3.13, -2.32))
for (p in names(cs)) {
  r <- c(w0$ame_pp[w0$scope == "omega = 0" & w0$part == p],
         vapply(bands, function(b) main$ame_pp[main$scope == b & main$part == p], numeric(1)))
  check(sprintf("%s: within 0.1 pp of the final data's values (max |diff| %.3f)", AME_PARTS[[p]],
                max(abs(r - cs[[p]]))), max(abs(r - cs[[p]])) <= 0.1)
}
check("the pp figures build", !is.null(ggplot_build(tar_read(plot_c2_omega_gradient_pp))) &&
        !is.null(ggplot_build(tar_read(plot_c2_twopart_pp))))


cat("\n## A4: one convention, keys, macro file\n")
six <- tab[!is.na(tab$ame_pp_at_means), ]
check("six rows carry A3's at-means value: Model 2 (lines 108, 282, 361) and omega = 0, 0.5, 1 (line 165)",
      nrow(six) == 6 && setequal(six$key, c("m2-main", "m2-w0", "m2-main-om0", "m2-main-om05", "m2-main-om1")) &&
        all(table(six$location)[c("60_results.tex:108", "60_results.tex:165", "60_results.tex:282",
                                  "60_results.tex:361")] == c(1, 3, 1, 1)))
check("... recomputed as AMEs: the sign agrees with b", all(sign(six$ame_pp) == sign(six$b_model)))
om05 <- six[six$key == "m2-main-om05", ]
check(sprintf("... at omega = 0.5 the AME (%.2f) differs from the at-means value (%.2f)", om05$ame_pp,
              om05$ame_pp_at_means), abs(om05$ame_pp - om05$ame_pp_at_means) > 0.05)
# final data (A20); A3 reported -1.85, 2.37, -2.11, -8.18 and 2.77 on the earlier data
a3 <- c("m2-main" = -1.74, "m2-main-om0" = 1.83, "m2-main-om05" = -1.84, "m2-main-om1" = -6.48, "m2-w0" = 3.16)
check("... ame_pp_at_means: the final data's at-means values (A3's convention)",
      all(abs(round(six$ame_pp_at_means, 2) - a3[six$key]) < 1e-9))
check("no statement is evaluated at the means any more", !any(grepl("at their means", tab$conditioning)))
n_keys <- if (scope_all) 42 else 36   # A37: without the paired batch's six (p3-*) in scope "paper"
check(sprintf("%d keys over %d statements (45 in A4; A5 merged m2-w0-gmean into m2-w0; A13 retired pre-pooled, pre-w2; A37: p3-* in scope \"all\" only), rows sharing a key share the estimate",
              n_keys, nrow(tab)),
      length(unique(tab$key)) == n_keys && nrow(tab) == (if (scope_all) 53 else 47) &&
        any(startsWith(tab$key, "p3-")) == scope_all && all(tapply(tab$ame_pp, tab$key, function(x) length(unique(x))) == 1))

check("number format: -0.002 -> 0.0, -0.04 -> 0.0, 2.449 -> +2.4, -2.86 -> -2.9 (sign)",
      identical(fmt_pp(c(-0.002, -0.04, 2.449, -2.86), sign = TRUE), c("0.0", "0.0", "+2.4", "-2.9")))
check("... interval bounds carry no plus", identical(fmt_pp(c(1.86, -1.23, -0.04)), c("1.9", "-1.2", "0.0")))

mac <- readLines(tar_read(ame_pp_macros))
hg_keys <- ame_hg_keys(tar_read(ame_pp_hg))$key   # A32: the 18 keys of the H_G bins after the statements' 42 (36 in "paper")
check("macro file: generated-file notice and date in the first lines",
      grepl("Generated by target ame_pp_macros", mac[1]) && grepl("Written \\d{4}-\\d{2}-\\d{2}", mac[2]))
for (form in c("ppe", "ppv", "ppci")) {
  defs <- sub(sprintf("^\\\\expandafter\\\\def\\\\csname %s@([^\\\\]+)\\\\endcsname.*$", form), "\\1",
              grep(sprintf("^\\\\expandafter\\\\def\\\\csname %s@", form), mac, value = TRUE))
  check(sprintf("... \\%s: every key defined exactly once (%d: %d statements, 18 H_G bins)", form, length(defs), n_keys),
        length(defs) == n_keys + 18 && !anyDuplicated(defs) && setequal(defs, c(tab$key, hg_keys)) &&
          identical(tail(defs, 18), hg_keys))
  check(sprintf("... \\%s: an unknown key prints ??key?? and warns", form),
        any(grepl(sprintf("^\\\\providecommand\\{\\\\%s\\}.*\\\\textbf\\{\\?\\?#1\\?\\?\\}\\\\PackageWarning", form), mac)))
}
w1 <- tab[tab$key == "fs-w1", ][1, ]
check("... values as in the table, e.g. fs-w1",
      sprintf("\\expandafter\\def\\csname ppe@fs-w1\\endcsname{$%s$~pp [$%s$, $%s$]}",
              fmt_pp(w1$ame_pp, TRUE), fmt_pp(w1$lo), fmt_pp(w1$hi)) %in% mac)

cat("
## A13: the earlier batch retired
")
check("no pre-* key in the table, the CSV or the macro file",
      !any(grepl("^pre-", tab$key)) && !any(grepl("^pre-", csv$key)) && !any(grepl("@pre-", mac, fixed = TRUE)))
check("no target reads the earlier batch any more",
      !any(c("preprint_file", "gradient_preprint", "ame_pp_preprint", "plot_app_omega_gradient_replication_pp",
             "plot_app_omega_gradient_replication") %in% tar_manifest()$name))


cat("\n## A5: no statement at gamma's mean\n")
three <- tab[!is.na(tab$ame_pp_gamma_at_mean), ]
check("three rows carry A4's gamma-at-mean value: lines 56, 360 (now m2-w0) and 362 (now w0spec-main)",
      nrow(three) == 3 && identical(sort(three$location), c("60_results.tex:360", "60_results.tex:362", "60_results.tex:56")) &&
        all(three$key[three$location != "60_results.tex:362"] == "m2-w0") &&
        three$key[three$location == "60_results.tex:362"] == "w0spec-main")
check("... ame_pp_gamma_at_mean: the final data's values (A4 reported +2.44, +2.44, -1.34 on the earlier data)",
      all(abs(round(three$ame_pp_gamma_at_mean, 2) - c("60_results.tex:56" = 2.85, "60_results.tex:360" = 2.85,
                                                       "60_results.tex:362" = -1.21)[three$location]) < 1e-9))
check("... now averaged over all runs (gamma not set), sign agrees with b",
      all(three$conditioning == "averaged over all runs") && all(sign(three$ame_pp) == sign(three$b_model)))
check("no statement sets gamma to its mean any more", !any(grepl("gamma at its mean", tab$conditioning)))
m2w0 <- tab[tab$key == "m2-w0", ]
check(sprintf("the m2-w0 rows (lines %s) are identical", paste(sub(".*:", "", m2w0$location), collapse = ", ")),
      nrow(m2w0) == 3 && nrow(unique(m2w0[, c("ame_pp", "lo", "hi", "n", "b_model", "conditioning")])) == 1)
check("the retired keys m2-w0-gmean and w0spec-main-gmean are not defined in the macro file",
      !any(grepl("@(m2-w0-gmean|w0spec-main-gmean)\\\\endcsname", mac)) &&
        !any(tab$key %in% c("m2-w0-gmean", "w0spec-main-gmean")))

done()
