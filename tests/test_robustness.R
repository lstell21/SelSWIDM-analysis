# Robustness batch, part 1 (R/11_robustness.R, A17).   Rscript tests/test_robustness.R
#   1. Rule B, the differences, P5 and the guard on hand-built inputs with known answers.
#   2. The pipeline targets.
source("tests/setup.R")


cat("\n## rule B on constructed cells\n")
cell <- function(quantity, value_y, difference, lo, hi, conn = 500) {
  data.frame(N = 80, alpha_bin = "(0.4,0.5]", quantity = quantity, conn_x = conn, conn_y = conn, n_x = conn, n_y = conn,
             value_x = value_y + difference, value_y = value_y, difference = difference, ci_lo = lo, ci_hi = hi)
}
tab <- rbind(cell("clustering", 0.5, 0.0105, 0.005, 0.016),         # 2.1 % of B's mean, CI above 0: triggers (a)
             cell("clustering", 0.5, 0.0095, 0.005, 0.014),         # 1.9 %: below the threshold
             cell("degree", 8, -0.09, -0.12, -0.06),                 # -1.125 %, CI below 0: triggers (b)
             cell("degree", 8, 0.07, 0.04, 0.10),                    # 0.875 %: below
             cell("assortativity", 0.1, 0.025, -0.001, 0.05),        # above 0.02, but the CI includes 0
             cell("assortativity", 0.1, -0.021, -0.03, -0.012),     # triggers (c)
             cell("excluded", 20, 5.5, 1, 10, conn = 99),            # above 5 pp, but fewer than 100 connected runs
             cell("excluded", 20, 4.9, 1, 9))                        # below 5 pp
tab$N <- c(80, 80, 240, 240, 480, 480, 480, 80)
tab$alpha_bin[c(2, 4, 7, 8)] <- "(0.8,0.9]"
rb <- rule_b_decide(tab)
check("rule_b_decide(): triggers exactly where the threshold is exceeded, the CI excludes 0 and the cell is evaluated",
      identical(rb$cells$triggered, c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE)))
check("... relative thresholds as a share of arm B's mean (clustering 2 %, degree 1 %), absolute for (c) and (d)",
      isTRUE(all.equal(rb$cells$relative[1:4], c(0.021, 0.019, -0.01125, 0.00875))) &&
        identical(rb$cells$criterion, c("a", "a", "b", "b", "c", "c", "d", "d")))
check("... zeta = 30 with the triggering cells listed; a cell with fewer than 100 connected runs is not evaluated",
      rb$zeta == 30 && identical(rb$triggering, c("N = 80, alpha (0.4,0.5]", "N = 240, alpha (0.4,0.5]",
                                                    "N = 480, alpha (0.4,0.5]")) &&
        !rb$cells$evaluated[7] && rb$evaluated == 5 && rb$cells_total == 6)
quiet <- rule_b_decide(tab[c(2, 4, 5, 7, 8), ])
check("... no cell triggers: zeta stays 10", quiet$zeta == 10 && length(quiet$triggering) == 0)

# whole arms: B, and C equal to B except for planted differences
arm_runs <- function(N, n, seed) {
  set.seed(seed)
  d <- data.frame(nb.alpha = runif(n, 0, 0.9), nb.gamma = runif(n, 0.1, 0.4), nb.N = N,
                  net.pathlength.pre.epidemic.av = ifelse(runif(n) < 0.1, 150, 3),
                  net.degree.pre.epidemic.av = rnorm(n, 8, 0.05), net.clustering.pre.epidemic.av = rnorm(n, 0.5, 0.002),
                  net.assortativity.risk.perception.pre.epidemic = rnorm(n, 0.1, 0.005),
                  net.dynamic.pct.rec = runif(n, 0, 100), net.dynamic.epidemic.duration = sample(5:40, n, TRUE))
  d$excluded  <- d$net.pathlength.pre.epidemic.av >= 100
  d$takeoff   <- d$net.dynamic.pct.rec > TAKEOFF_PCT
  d$alpha_bin <- cut(d$nb.alpha, ROBUST_ALPHA_BREAKS, include.lowest = TRUE)
  d
}
arms <- list()
for (N in ROBUST_N) {
  arms[[paste0("B-n", N)]] <- arm_runs(N, 4000, N)
  arms[[paste0("C-n", N)]] <- arms[[paste0("B-n", N)]]
}
check("robust_rule_b(): C identical to B triggers nothing, zeta 10", robust_rule_b(arms)$zeta == 10)
plant <- function(arms, N, bin, col, f) {
  d <- arms[[paste0("C-n", N)]]; k <- d$alpha_bin == bin & !d$excluded
  d[[col]][k] <- f(d[[col]][k]); arms[[paste0("C-n", N)]] <- d; arms
}
a1 <- plant(arms, 240, "(0.4,0.5]", "net.clustering.pre.epidemic.av", function(x) x * 1.03)
a2 <- plant(arms, 240, "(0.4,0.5]", "net.clustering.pre.epidemic.av", function(x) x * 1.015)
r1 <- robust_rule_b(a1); r2 <- robust_rule_b(a2)
check("... clustering +3 % in one cell triggers (a) there and nowhere else; +1.5 % (CI excluding 0) does not",
      r1$zeta == 30 && identical(r1$triggering, "N = 240, alpha (0.4,0.5]") &&
        identical(r1$cells$criterion[r1$cells$triggered], "a") && r2$zeta == 10 &&
        all(r2$cells$excludes_0[r2$cells$N == 240 & r2$cells$alpha_bin == "(0.4,0.5]" & r2$cells$quantity == "clustering"]))
a3 <- plant(arms, 80, "(0.8,0.9]", "net.degree.pre.epidemic.av", function(x) x * 0.98)
a4 <- plant(arms, 480, "[0,0.1]", "net.assortativity.risk.perception.pre.epidemic", function(x) x + 0.03)
a5 <- arms; d <- a5[["C-n80"]]; k <- d$alpha_bin == "(0.1,0.2]"
d$excluded[k] <- d$excluded[k] | runif(sum(k)) < 0.15; a5[["C-n80"]] <- d
check("... degree -2 % triggers (b), assortativity +0.03 triggers (c), about +13 pp excluded triggers (d)",
      identical(robust_rule_b(a3)$cells$criterion[robust_rule_b(a3)$cells$triggered], "b") &&
        identical(robust_rule_b(a4)$cells$criterion[robust_rule_b(a4)$cells$triggered], "c") &&
        identical(robust_rule_b(a5)$cells$criterion[robust_rule_b(a5)$cells$triggered], "d"))
small <- arms; d <- small[["C-n80"]]; k <- which(d$alpha_bin == "(0.2,0.3]")
small[["C-n80"]] <- d[-k[-(1:90)], ]
small <- plant(small, 80, "(0.2,0.3]", "net.clustering.pre.epidemic.av", function(x) x * 1.2)
rs <- robust_rule_b(small)
check("... a cell with fewer than 100 connected runs in C is not evaluated, whatever its difference",
      rs$zeta == 10 && !any(rs$cells$evaluated[rs$cells$N == 80 & rs$cells$alpha_bin == "(0.2,0.3]"]))


cat("\n## differences and their intervals\n")
x <- arms[["B-n80"]][1:300, ]; y <- arms[["B-n240"]][1:200, ]
x$net.assortativity.risk.perception.pre.epidemic[2] <- NaN
dd <- robust_diffs(x, y)
cx <- x[!x$excluded, ]; cy <- y[!y$excluded, ]
tt <- t.test(cx$net.clustering.pre.epidemic.av, cy$net.clustering.pre.epidemic.av)
nd <- newcombe_diff_pp(sum(x$excluded), 300, sum(y$excluded), 200)
check("robust_diffs(): exclusion over all runs (Newcombe, pp), the rest over connected runs (Welch), x - y",
      isTRUE(all.equal(unname(unlist(dd[dd$quantity == "excluded", c("n_x", "n_y", "difference", "ci_lo", "ci_hi")])),
                       c(300, 200, unname(nd)))) &&
        isTRUE(all.equal(unname(unlist(dd[dd$quantity == "clustering", c("n_x", "difference", "ci_lo", "ci_hi")])),
                         c(nrow(cx), mean(cx$net.clustering.pre.epidemic.av) - mean(cy$net.clustering.pre.epidemic.av),
                           tt$conf.int[1:2]))) &&
        all(dd$conn_x == nrow(cx)) && dd$n_x[dd$quantity == "assortativity"] == sum(is.finite(cx$net.assortativity.risk.perception.pre.epidemic)))
check("... seven quantities in A16's order; robust_by_cell(): 9 alpha bins and all, per N",
      identical(dd$quantity, names(ROBUST_QUANTITIES)) &&
        nrow(robust_by_cell(c(arms, setNames(arms[paste0("B-n", ROBUST_N)], paste0("A-n", ROBUST_N))), "B", "A")) == 3 * 10 * 7)


cat("\n## P5: shards, log, projection\n")
check("run_batch_shards(): run-batch.sh's allocation, 1 1 4 9 18 31 for the final grid; 64 at one N",
      identical(run_batch_shards(LEOST_S_PER_RUN$N, 10000), c(1, 1, 4, 9, 18, 31)) && run_batch_shards(240, 5000) == 64)
root <- paste0(gsub("\\", "/", tempfile("rb"), fixed = TRUE), "/")
for (cl in c("B-n80", "B-n240")) {
  dir.create(paste0(root, cl), recursive = TRUE)
  N <- sub(".-n", "", cl)
  writeLines(sprintf("n%s-s%d %s %d", N, 1:2, N, c(10, 20)), paste0(root, cl, "/shard-list.txt"))
}
writeLines(c("[2026-11-03 18:00:00] === final batch robust: test ===",
             "[2026-11-03 18:00:00] B-n80: starting (30 runs per N)", "  launched n80-s1  (N=80, reps=10, pid 1)",
             "  n80-s1       N=80    rc=0   elapsed=100s", "  n80-s2       N=80    rc=0   elapsed=300s",
             "[2026-11-03 18:06:00] B-n80: done, 30 runs (expected 30)",
             "[2026-11-03 18:06:00] B-n240: starting (30 runs per N)",
             "  n240-s1      N=240   rc=0   elapsed=50s", "  n240-s2      N=240   rc=1   elapsed=40s",
             "[2026-11-03 19:36:00] B-n240: done, 30 runs (expected 30)",
             "[2026-11-03 19:36:30] === final batch robust complete ==="), paste0(root, "log.txt"))
lg <- read_final_log(paste0(root, "log.txt"), root)
check("read_final_log(): cell wall time from the start and end lines, s per run = shard elapsed / shard runs",
      isTRUE(all.equal(lg$cells$wall_h, c(0.1, 1.5))) && isTRUE(all.equal(lg$cells$s_per_run, c(12.5, 3.5))) &&
        isTRUE(all.equal(lg$cells$s_per_run_max, c(15, 5))) && identical(lg$cells$rc_nonzero, c(0L, 1L)) &&
        isTRUE(all.equal(lg$job_h, 1 + 36.5 / 60)))
unlink(root, recursive = TRUE)
fake <- data.frame(arm = rep(ROBUST_ARMS, 3), N = rep(ROBUST_N, each = 3))
fake$wall_h <- S11B_ROBUST_H[cbind(as.character(fake$N), fake$arm)]
p1 <- robust_projection(fake, 10)
check("robust_projection(): measured = projected gives S11b's walls and CPU-hours back",
      isTRUE(all.equal(p1$batches$wall_h, S11B_FINAL$wall_10)) && isTRUE(all.equal(p1$batches$cpuh, S11B_FINAL$cpuh_10)))
half <- fake; half$wall_h <- half$wall_h * ifelse(half$N == 80, 1, 0.5)
p2 <- robust_projection(half, 30)
r160 <- 1 - 0.5 * log(160 / 80) / log(240 / 80)
t <- ceiling(10000 / c(1, 1, 4, 9, 18, 31)) * LEOST_S_PER_RUN$main
r <- c(1, r160, 0.5, 0.5, 0.5, 0.5)
check("... r linear in log N between 80 and 240; wall = S11b x max(T r) / max(T), CPU-hours by the weighted mean of r",
      isTRUE(all.equal(p2$ratio_interpolated$ratio, r)) &&
        isTRUE(all.equal(p2$batches$wall_h[1], 60 * max(t * r) / max(t))) &&
        isTRUE(all.equal(p2$batches$cpuh[1], 3570 * sum(LEOST_S_PER_RUN$main * r) / sum(LEOST_S_PER_RUN$main))) &&
        p2$batches$slowest_N[1] == 160 && isTRUE(all.equal(p2$batches$wall_h[4], 1.5 * 0.5)) && p2$arm == "C")


cat("\n## guard\n")
root <- paste0(gsub("\\", "/", tempfile("rg"), fixed = TRUE), "/")
dir.create(paste0(root, "A-n80/split/n80-s1"), recursive = TRUE)
writeLines("nb.N=80", paste0(root, "A-n80/split/n80-s1/config.properties"))
writeLines("started : x", paste0(root, "A-n80/batch-info.txt"))
writeLines("log", paste0(root, "final-log.txt"))
man <- robustness_manifest(root)
man$path <- gsub("//", "/", man$path, fixed = TRUE)
h <- exa80_files_md5(man, root)
check("robust_guard(): NULL without files, the hash when they are unchanged",
      is.null(robust_guard(man[0, , drop = FALSE], root, h)) && identical(robust_guard(man, root, h), h) && nrow(man) == 3)
cat("more\n", file = paste0(root, "final-log.txt"), append = TRUE)
check_error("... and stops when a file changed", robust_guard(man, root, h), "differ from those unpacked")
unlink(root, recursive = TRUE)


cat("\n## pipeline targets\n")
rp <- if (has_data(c(ROBUST_ROOT, EXA80_ROOT), "robustness targets (part 1)"))
  tryCatch(tar_read(robustness), error = function(e) NULL) else FALSE
if (is.null(rp)) {
  cat("robustness not built (data/robustness/ empty) -- skipped\n")
} else if (!isFALSE(rp)) {
  dat <- tar_read(robustness_data)
  check("nine cells: 20,000 / 5,000 / 1,000 runs per arm at N = 80 / 240 / 480, alpha <= 0.9",
        identical(unname(vapply(dat, nrow, 1L)), as.integer(rep(c(20000, 5000, 1000), each = 3))) &&
          all(vapply(dat, function(d) max(d$nb.alpha) <= 0.9, logical(1))))
  check("settings as section 3 asks: runs, switches, zeta and zeta.post, rounds per run, batch-info options",
        rp$settings$ok && all(rp$settings$cells$ok) && nrow(rp$settings$uniformity) == 54)
  r <- rp$p1$results
  check(sprintf("P1: 39 tests (3 comparisons x 13), Holm over all; verdict '%s' follows the rule (smallest Holm p %.3g)",
                if (rp$p1$pass) "pass" else "FAIL", rp$p1$min_p_holm),
        nrow(r) == 39 && all(table(r$comparison) == 13) && isTRUE(all.equal(r$p_holm, p.adjust(r$p, "holm"))) &&
          identical(rp$p1$pass, all(r$p_holm >= 0.05)))
  c80 <- r[r$comparison == "A against EX-A, N = 80", ]
  check("... A at N = 80 has 20,000 runs; the references only alpha <= 0.9",
        c80$n_arm_a[1] == 20000 && c80$n_reference[1] == sum(tar_read(robustness_reference)$ex_a$nb.N == 80))
  rb <- rp$rule_b
  check(sprintf("rule B: zeta %d follows its 108 cell rows (27 cells x 4 criteria; %d evaluated)", rb$zeta, rb$evaluated),
        nrow(rb$cells) == 108 && rb$zeta == if (any(rb$cells$triggered)) 30 else 10 &&
          length(rb$triggering) == nrow(unique(rb$cells[rb$cells$triggered, c("N", "alpha_bin")])))
  check("P4: the arm rule B selects; pooled runs = the sum over N",
        rp$p4$arm == if (rb$zeta == 30) "C" else "B" && rp$p4$table$n[1] == sum(rp$p4$table$n[-1]) &&
          identical(rp$p4$keeps, rp$p4$table$pct[1] >= 5))
  check("P5: 9 cells from the log, 64 shards each, every rc 0; 5 final batches projected per zeta",
        nrow(rp$p5$cells) == 9 && all(rp$p5$cells$shards == 64) && all(rp$p5$cells$rc_nonzero == 0) &&
          identical(rp$p5$cells$runs, as.integer(rep(c(20000, 5000, 1000), each = 3))) &&
          all(vapply(rp$p5$projection, function(x) nrow(x$batches), 1L) == 5))
  csv <- read.csv("reports/robustness_part1.csv")
  p1c <- csv[csv$section == "P1 build check", ]
  check("reports/robustness_part1.csv: P1 with its Holm p, rule B's cells and verdict",
        nrow(p1c) == 39 && isTRUE(all.equal(p1c$p_holm, r$p_holm)) && sum(csv$section == "rule B C - B") == 108 &&
          csv$value_1[csv$section == "rule B verdict"] == rb$zeta)
  check("reports/robustness_part1.md and plots/check/robustness_rule_b.png written",
        file.exists("reports/robustness_part1.md") && file.exists("plots/check/robustness_rule_b.png"))
}

done()
