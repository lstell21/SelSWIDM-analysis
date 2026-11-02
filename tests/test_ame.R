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
check(sprintf("ame_pp_table: %d statements, every one with an effect and a CI", nrow(tab)),
      nrow(tab) == nrow(AME_INVENTORY) && !anyNA(tab[, c("ame_pp", "lo", "hi")]))
dec <- nchar(sub(".*\\.", "", tab$b_printed))
check("every coefficient as printed in the manuscript is reproduced by its model",
      all(round(tab$b_model, dec) == as.numeric(tab$b_printed)))
check("every interval contains its estimate", all(tab$lo <= tab$ame_pp & tab$ame_pp <= tab$hi))
csv <- read.csv(tar_read(ame_pp_csv))
check("reports/ame_pp.csv holds the table (rounded to 0.001 pp)",
      identical(csv$location, tab$location) && all(abs(csv$ame_pp - tab$ame_pp) < 6e-4))

main <- tar_read(ame_pp_main); w0 <- tar_read(ame_pp_omega0)
bands <- c("< 0.05", "0.05-0.15", "0.15-0.35", "0.35-0.65", "0.65-0.85", "> 0.85")
# Claude Science, 22 Oct 2026: omega = 0 (Run B), then the Run A bands
cs <- list(final       = c(2.09, 3.73, 3.11, -0.36, -2.86, -3.58, -2.00),
           takeoff     = c(3.43, 6.07, 4.62, 1.49, -1.54, -2.86, -1.00),
           conditional = c(0.55, 0.48, 0.88, -0.96, -3.14, -3.77, -2.67))
for (p in names(cs)) {
  r <- c(w0$ame_pp[w0$scope == "omega = 0" & w0$part == p],
         vapply(bands, function(b) main$ame_pp[main$scope == b & main$part == p], numeric(1)))
  check(sprintf("%s: within 0.1 pp of Claude Science's values (max |diff| %.3f)", AME_PARTS[[p]],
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
a3 <- c("m2-main" = -1.85, "m2-main-om0" = 2.37, "m2-main-om05" = -2.11, "m2-main-om1" = -8.18, "m2-w0" = 2.77)
check("... ame_pp_at_means reproduces the values A3 reported",
      all(abs(round(six$ame_pp_at_means, 2) - a3[six$key]) < 1e-9))
check("no statement is evaluated at the means any more", !any(grepl("at their means", tab$conditioning)))
check("42 keys over 53 statements (45 in A4; A5 merged m2-w0-gmean into m2-w0; A13 retired pre-pooled, pre-w2), rows sharing a key share the estimate",
      length(unique(tab$key)) == 42 && all(tapply(tab$ame_pp, tab$key, function(x) length(unique(x))) == 1))

check("number format: -0.002 -> 0.0, -0.04 -> 0.0, 2.449 -> +2.4, -2.86 -> -2.9 (sign)",
      identical(fmt_pp(c(-0.002, -0.04, 2.449, -2.86), sign = TRUE), c("0.0", "0.0", "+2.4", "-2.9")))
check("... interval bounds carry no plus", identical(fmt_pp(c(1.86, -1.23, -0.04)), c("1.9", "-1.2", "0.0")))

mac <- readLines(tar_read(ame_pp_macros))
check("macro file: generated-file notice and date in the first lines",
      grepl("Generated by target ame_pp_macros", mac[1]) && grepl("Written \\d{4}-\\d{2}-\\d{2}", mac[2]))
for (form in c("ppe", "ppv", "ppci")) {
  defs <- sub(sprintf("^\\\\expandafter\\\\def\\\\csname %s@([^\\\\]+)\\\\endcsname.*$", form), "\\1",
              grep(sprintf("^\\\\expandafter\\\\def\\\\csname %s@", form), mac, value = TRUE))
  check(sprintf("... \\%s: every key defined exactly once (%d)", form, length(defs)),
        length(defs) == 42 && !anyDuplicated(defs) && setequal(defs, tab$key))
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
check("... ame_pp_gamma_at_mean reproduces A4 (+2.44, +2.44, -1.34)",
      all(abs(round(three$ame_pp_gamma_at_mean, 2) - c("60_results.tex:56" = 2.44, "60_results.tex:360" = 2.44,
                                                       "60_results.tex:362" = -1.34)[three$location]) < 1e-9))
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
