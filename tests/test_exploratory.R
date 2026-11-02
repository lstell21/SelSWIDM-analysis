# Exploratory diagnostics (R/09_exploratory.R, A12L).   Rscript tests/test_exploratory.R
#   1. The rules on hand-built arms with known answers.
#   2. The pipeline target against Claude Science's rule outcomes of 1 Nov.
source("tests/setup.R")


cat("\n## rules on hand-built arms\n")
arm <- function(alpha, excluded, gamma = rep(0.12, length(alpha)), takeoff = rep(TRUE, length(alpha))) {
  data.frame(nb.alpha = alpha, excluded = excluded, nb.gamma = gamma, takeoff = takeoff,
             alpha_bin = cut(alpha, EXCLUSION_ALPHA_BREAKS, include.lowest = TRUE))
}
a <- seq(0.05, 0.95, 0.1)
r1 <- ex_r1(list(A = arm(a, a > 0.6), B = arm(a, rep(FALSE, 10))))
check("R1: alpha* is the upper edge of the highest bin with every bin up to it at most 25 % excluded in every arm",
      r1$alpha_star == 0.6 && grepl("U\\[0, 0.6\\]", r1$outcome) && nrow(r1$table) == 20)
check("... alpha* >= 0.9 keeps U[0, 1]; below 0.6 stop and discuss",
      ex_r1(list(A = arm(a, a > 0.9)))$outcome == "alpha stays U[0, 1]" &&
        ex_r1(list(A = arm(a, a > 0.5)))$outcome == "stop and discuss")
g <- c(0.11, 0.12, 0.13, 0.16, 0.17, 0.18, 0.21, 0.22)
lowtake <- list("EX-A" = arm(rep(0.3, 8), rep(FALSE, 8), g, g >= 0.15), "EX-P" = arm(rep(0.3, 8), rep(FALSE, 8), g, rep(TRUE, 8)))
r2 <- ex_r2(lowtake, 0.6)
check("R2: gamma_min moves to the first band with at least 5 % take-off; stays 0.1 otherwise",
      r2$main$gamma_min == 0.15 && r2$paired$gamma_min == 0.1)


cat("\n## pipeline target\n")
ex <- tryCatch(tar_read(exploratory), error = function(e) NULL)
if (is.null(ex)) {
  cat("exploratory not built (data/exploratory/ empty) -- skipped\n")
} else {
  check("R1 as written gives alpha* = 0.6 (Claude Science, 1 Nov)", ex$alpha_star == 0.6)
  check("R2 keeps gamma_min = 0.1, R4 passes (900 of 900 pairs)",
        all(grepl("stays 0.1", ex$outcomes$outcome[ex$outcomes$rule == "R2"])) &&
          grepl("900 of 900", ex$outcomes$outcome[ex$outcomes$rule == "R4"]))
  check("no statistic split by s: s appears only in the share check",
        !any(grepl("selective|random|by s", ex$table$diagnostic[!grepl("^check", ex$table$diagnostic)])))
}

done()
