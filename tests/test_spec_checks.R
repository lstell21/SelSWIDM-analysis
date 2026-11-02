# Spec checks (A7b; R/03_specification.R).   Rscript tests/test_spec_checks.R
#   1. The three functions on hand-built data with known answers.
#   2. The pipeline targets against the values the manuscript printed.
source("tests/setup.R")


cat("\n## hand-built data\n")
toy <- data.frame(nb.isselective = c(0, 0, 0, 1, 1, 1),
                  net.assortativity.risk.perception.pre.epidemic = c(-0.1, 0, 0.1, 0.2, NaN, 0.4))
ph <- pre_homophily_by_s(toy)
check("pre-outbreak homophily: mean and SD by s, undefined (NaN) networks dropped and counted",
      identical(ph$subset, c("random", "selective")) && isTRUE(all.equal(ph$estimate, c(0, 0.3))) &&
        isTRUE(all.equal(ph$sd, c(0.1, sd(c(0.2, 0.4))))) && identical(ph$n, c(3L, 2L)) &&
        identical(ph$undefined, c(0L, 1L)))

main <- data.frame(net.dynamic.pct.rec = c(5, 50, 70, 2, 90, 60))   # 4 of 6 take off
w0   <- data.frame(net.dynamic.pct.rec = c(80, 9, 100, 75))         # 3 of 4 take off
tb <- takeoff_by_design_table(main, w0)
check("take-off share and mean size given take-off per design (> 10 %)",
      isTRUE(all.equal(tb$estimate[1:4], c(100 * 4 / 6, mean(c(50, 70, 90, 60)), 75, mean(c(80, 100, 75))))) &&
        identical(tb$n[1:4], c(6L, 4L, 4L, 3L)))
check("... differences omega = 0 - main, with z (share) and Welch (mean) p",
      isTRUE(all.equal(tb$estimate[5:6], c(75 - 100 * 4 / 6, mean(c(80, 100, 75)) - 67.5))) &&
        all(tb$p[5:6] > 0 & tb$p[5:6] <= 1))

set.seed(7)
n <- 3000
sim <- data.frame(nb.isselective = rbinom(n, 1, 0.5), nb.N = sample(seq(80, 480, 80), n, TRUE),
                  nb.d = runif(n), nb.alpha = runif(n), nb.omega = runif(n), nb.gamma = runif(n, 0.1, 0.4),
                  nb.sigma = runif(n, 1, 3))
sim$net.dynamic.pct.rec <- plogis(-1 + 4 * sim$nb.gamma - 0.5 * sim$nb.isselective * sim$nb.alpha +
                                    rnorm(n, 0, 0.3))
sa <- s_alpha_linear_check(sim)
check("s x alpha: two specifications, b near the simulated -0.5 in both, SE and p reported",
      nrow(sa) == 2 && all(abs(sa$estimate + 0.5) < 0.3) && all(sa$se > 0) && all(sa$n == n) &&
        grepl("only interaction", sa$subset[1]) && grepl("s x omega and s x N", sa$subset[2]))


ex <- exclusion_alpha_bins(list(
  b1 = data.frame(nb.alpha = c(0, 0.1, 0.15, 0.2, 0.95, 0.97), nb.isselective = c(0, 1, 0, 1, 0, 1),
                  net.pathlength.pre.epidemic.av = c(3, 100, 3, 3, 150, 4)),
  b2 = data.frame(nb.alpha = c(0.05, 0.99), nb.selective = c("selective", "random"),
                  net.pathlength.pre.epidemic.av = c(2, 120)),
  b3 = NULL))
ex1 <- ex[ex$batch == "b1", ]
check("exclusion by alpha: ten bins per batch, closed on the right, shares and gap selective - random in pp",
      nrow(ex) == 20 && identical(unique(ex$batch), c("b1", "b2")) &&
        identical(ex1$n[1:3], c(2L, 2L, 0L)) && ex1$excluded[1] == 1 && ex1$excluded_pct[1] == 50 &&
        ex1$gap_pp[1] == 100 && ex1$excluded_pct[10] == 50 && ex1$gap_pp[10] == -100 &&
        ex$excluded_pct[ex$batch == "b2"][10] == 100 &&
        isTRUE(all.equal(exclusion_pool(ex, "b1")$excluded_pct[1], 25)))


cat("\n## A13: structural terms, alpha end, shading\n")
check("structural_terms = \"fixed4\": the term sets are the manuscript's, unchanged",
      structural_terms == "fixed4" &&
        identical(MAIN_TERMS, c("nb.isselective", "nb.N", "nb.d", "nb.omega", "nb.gamma", "nb.sigma",
                                ALPHA_SPLINE, paste0(ALPHA_SPLINE, ":nb.gamma"), "nb.N:nb.d", "nb.d:nb.gamma",
                                "nb.omega:nb.gamma", "nb.isselective:nb.omega", "nb.isselective:nb.alpha",
                                "nb.isselective:nb.N")) &&
        identical(W0_TERMS, c("nb.isselective", "nb.N", "nb.d", "nb.gamma", "nb.sigma", ALPHA_SPLINE,
                              paste0(ALPHA_SPLINE, ":nb.gamma"), "nb.N:nb.d", "nb.d:nb.gamma", "nb.isselective:nb.gamma")) &&
        identical(STRATUM_TERMS, setdiff(W0_TERMS, "nb.isselective:nb.gamma")) &&
        identical(ALPHA_STRATUM_TERMS, c("nb.isselective", "nb.N", "nb.d", "nb.alpha", "nb.omega", "nb.gamma",
                                         "nb.sigma", "nb.N:nb.d", "nb.d:nb.gamma", "nb.omega:nb.gamma")) &&
        identical(S_ALPHA_LINEAR_TERMS[8:11], c("nb.alpha:nb.gamma", "nb.N:nb.d", "nb.d:nb.gamma", "nb.omega:nb.gamma")))
check("15 structural candidates: 10 linear pairs and alpha (spline) with each of the other five",
      length(STRUCTURAL_CANDIDATES) == 15 && !anyDuplicated(STRUCTURAL_CANDIDATES) &&
        sum(startsWith(STRUCTURAL_CANDIDATES, ALPHA_SPLINE)) == 5 && all(STRUCTURAL_FIXED4 %in% STRUCTURAL_CANDIDATES))
set.seed(11)
n <- 4000
sc <- data.frame(nb.isselective = rbinom(n, 1, 0.5), nb.N = sample(seq(80, 480, 80), n, TRUE), nb.d = runif(n),
                 nb.alpha = runif(n), nb.omega = runif(n), nb.gamma = runif(n, 0.1, 0.4), nb.sigma = runif(n, 1, 3))
sc$net.dynamic.pct.rec <- plogis(-1 + 3 * sc$nb.gamma + sc$nb.d + 12 * (sc$nb.gamma - 0.25) * (sc$nb.d - 0.5) +
                                   rnorm(n, 0, 0.3))
ss <- structural_screen(sc)
dg <- ss[ss$term == "nb.d:nb.gamma", ]
check("structural_screen(): one row per candidate; spline rows tested by F without a size test; d x gamma (simulated) admitted",
      nrow(ss) == 15 && all(is.na(ss$estimate_per_sd[startsWith(ss$term, ALPHA_SPLINE)])) &&
        all(ss$df[startsWith(ss$term, ALPHA_SPLINE)] == 4) && dg$admitted && dg$candidate == "d x gamma" &&
        identical(ss$admitted, ss$pass_p & ss$pass_size & ss$pass_gain) && sum(ss$admitted) == 1)
check_error("check_structural_terms(): with \"screen\", terms that differ from the screen stop the pipeline",
            check_structural_terms(ss, mode = "screen", in_use = STRUCTURAL_FIXED4), "differ from the screen")
check("... and the screen's own terms pass",
      nrow(check_structural_terms(ss, mode = "screen", in_use = "nb.d:nb.gamma")) == 1)
check("alpha_bin_end(): the largest 0.1 multiple not above max(alpha)",
      identical(c(alpha_bin_end(c(0.2, 0.9999986)), alpha_bin_end(0.9), alpha_bin_end(0.89995), alpha_bin_end(1)),
                c(0.9, 0.9, 0.8, 1)))
tb <- data.frame(batch = "b", alpha_from = head(EXCLUSION_ALPHA_BREAKS, -1), excluded_pct = c(0, 0, 0, 0, 0, 2, 6, 40, 30, 99))
sh <- shading_bounds(tb, c(b = 0.9))
check("shading_bounds(): from the first bin above 5 % to the end, with that bin's share and the one below",
      sh$from == 0.6 && sh$to == 0.9 && sh$share_from == 6 && sh$share_below == 2 &&
        identical(unname(shade_of(sh, "b")), c(0.6, 0.9)))
check_error("... stops if no bin exceeds 5 %", shading_bounds(transform(tb, excluded_pct = 1), c(b = 0.9)), "exceeds")


cat("\n## pipeline targets against the printed values\n")
got <- tryCatch(list(ph = tar_read(w0_pre_homophily), sa = tar_read(s_alpha_spec_check),
                     tb = tar_read(takeoff_by_design)), error = function(e) NULL)
if (is.null(got)) {
  cat("spec-check targets not built -- skipped\n")
} else {
  check(sprintf("pre-outbreak homophily, omega = 0: M = %.3f (random), %.3f (selective); printed -0.002, -0.003",
                got$ph$estimate[1], got$ph$estimate[2]),
        identical(round(got$ph$estimate, 3), c(-0.002, -0.003)))
  check(sprintf("s x alpha only: b = %.3f, p = %.3f; printed b = -0.146, p = .020", got$sa$estimate[1], got$sa$p[1]),
        round(got$sa$estimate[1], 3) == -0.146 && round(got$sa$p[1], 3) == 0.020)
  check("take-off table: both designs and the two differences", nrow(got$tb) == 6)
  csv <- read.csv(tar_read(spec_checks_csv))
  check("reports/spec_checks.csv holds the three tables (2 + 2 + 6 rows)", nrow(csv) == 10)
}
ex <- tryCatch(tar_read(exclusion_by_alpha), error = function(e) NULL)
if (is.null(ex)) {
  cat("exclusion_by_alpha not built -- skipped\n")
} else {
  pooled <- exclusion_pool(ex, "main")$excluded_pct
  check(sprintf("exclusion, main design pooled into Table S4's bands: %s %%; printed 0.0, 0.0, 1.4, 37.7, 64.1",
                paste(sprintf("%.2f", pooled), collapse = ", ")),
        all(abs(pooled - c(0, 0, 1.4, 37.7, 64.1)) <= 0.1))
}
got <- tryCatch(list(screen = tar_read(structural_screen_main), shading = tar_read(shading),
                     ends = tar_read(alpha_ends)), error = function(e) NULL)
if (is.null(got)) {
  cat("A13 targets not built -- skipped\n")
} else {
  check(sprintf("structural screen on the main design: 15 candidates, admitted: %s",
                paste(got$screen$candidate[got$screen$admitted], collapse = ", ")),
        nrow(got$screen) == 15 && identical(read.csv(STRUCTURAL_SCREEN_FILE)$term, got$screen$term))
  check(sprintf("alpha bins end at %s; shading from %s", paste(got$ends, collapse = ", "),
                paste(got$shading$from, collapse = ", ")),
        all(got$ends == 0.9) && setequal(got$shading$batch, c("main", "w0", "paired")))
}

done()
