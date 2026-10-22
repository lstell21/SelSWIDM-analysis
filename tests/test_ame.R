# Effects of s in percentage points (R/06_ame.R).   Rscript tests/test_ame.R
#   1. ame_s() on a hand-built logistic model with known answers.
#   2. The pipeline's ame_pp_* targets: every coefficient as printed is
#      reproduced, the CSV matches, and the band AMEs match Claude Science's
#      independent Python values (point estimates, within 0.1 pp).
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

done()
