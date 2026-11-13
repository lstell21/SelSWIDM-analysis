# Cluster check exa80 against EX-A (R/10_cluster_check.R, A16).   Rscript tests/test_cluster_check.R
#   1. The tests, the guard and the settings check on hand-built data with known answers.
#   2. The pipeline targets.
source("tests/setup.R")


cat("\n## tests on hand-built data\n")
nd <- newcombe_diff_pp(56, 70, 48, 80)
check("newcombe_diff_pp(): Newcombe (1998), example (a), 56/70 - 48/80: 20.00 pp, hybrid score CI [5.24, 33.39]",
      isTRUE(all.equal(unname(round(nd, 2)), c(20, 5.24, 33.39))))
x1 <- c(rep(TRUE, 12), rep(FALSE, 88)); x2 <- c(rep(TRUE, 25), rep(FALSE, 75))
sh <- cc_share("a", "q", x1, x2)
check("cc_share(): shares in %, difference exa80 - EX-A in pp, Fisher's exact p",
      sh$exa80 == 12 && sh$ex_a == 25 && isTRUE(all.equal(sh$difference, -13)) && sh$ci_lo < -13 && sh$ci_hi > -13 &&
        isTRUE(all.equal(sh$p, fisher.test(matrix(c(12, 88, 25, 75), 2))$p.value)))
set.seed(3)
y1 <- rnorm(200, 0.3, 1); y2 <- rnorm(150)
mn <- cc_mean("b", "q", y1, y2); ks <- cc_ks("b", "q", y1, y2)
check("cc_mean(): Welch's t-test (difference, CI, p); cc_ks(): KS statistic D and p, medians",
      isTRUE(all.equal(c(mn$ci_lo, mn$ci_hi, mn$p), c(t.test(y1, y2)$conf.int[1:2], t.test(y1, y2)$p.value))) &&
        isTRUE(all.equal(c(ks$statistic, ks$p), c(unname(ks.test(y1, y2)$statistic), ks.test(y1, y2)$p.value))) &&
        ks$exa80 == median(y1))

batch <- function(n, shift = 0) {
  d <- data.frame(nb.alpha = runif(n), nb.omega = runif(n), nb.gamma = runif(n, 0.1, 0.4), nb.sigma = runif(n, 1, 3),
                  nb.d = runif(n), nb.selective = sample(c("true", "false"), n, TRUE), nb.N = 80,
                  net.pathlength.pre.epidemic.av = ifelse(runif(n) < 0.2, 150, 3),
                  net.degree.pre.epidemic.av = rnorm(n, 7.5), net.clustering.pre.epidemic.av = runif(n),
                  net.assortativity.risk.perception.pre.epidemic = c(NaN, rnorm(n - 1, 0, 0.1)),
                  net.dynamic.pct.rec = pmin(100, round(runif(n, 0, 100) + shift, 2)),
                  net.dynamic.epidemic.duration = sample(5:60, n, TRUE))
  d$excluded <- d$net.pathlength.pre.epidemic.av >= 100
  d$takeoff <- d$net.dynamic.pct.rec > TAKEOFF_PCT
  d
}
set.seed(5)
toy <- list(exa80 = batch(300), ex_a = batch(300))
tt <- cluster_check_tests(toy)
k <- toy$exa80$nb.alpha > 0.6 & toy$exa80$nb.alpha <= 0.9
check("cluster_check_tests(): 14 tests (a 4, b 2, c 1, d 6, e 1), Holm over all of them",
      nrow(tt) == 14 && identical(as.vector(table(tt$comparison)[c("a", "b", "c", "d", "e")]), c(4L, 2L, 1L, 6L, 1L)) &&
        isTRUE(all.equal(tt$p_holm, p.adjust(tt$p, "holm"))))
check("... (a) alpha bands closed on the right; (b)-(e) on connected runs; assortativity without NaN",
      tt$n_exa80[3] == sum(k) && tt$n_exa80[1] == 300 &&
        tt$n_exa80[tt$comparison == "b"][1] == sum(!toy$exa80$excluded) &&
        tt$n_exa80[grepl("assortativity", tt$quantity)][1] ==
          sum(!toy$exa80$excluded & is.finite(toy$exa80$net.assortativity.risk.perception.pre.epidemic)))
shifted <- list(exa80 = batch(300, shift = 30), ex_a = batch(300))
# the verdict from the tests alone: cluster_check_exa80() also reads the real
# batch-info files under data/exploratory/ (not in the data deposit; A27)
check("... a shifted final size is found (Holm p < 0.05 for the KS test of final size), the same batch is not",
      cluster_check_tests(shifted)$p_holm[5] < 0.05 && all(tt$p_holm >= 0.05))


cat("\n## guard and settings check on hand-built files\n")
root <- paste0(gsub("\\", "/", tempfile("cc"), fixed = TRUE), "/")
for (b in c("exa80", "EX-A")) {
  dir.create(file.path(root, b, "split", "n80-s1"), recursive = TRUE)
  writeLines(c("started         : 2026-11-03T11:41:23+01:00", "shards          : 16", "platform        : Linux",
               if (b == "exa80") "jvm options     : -Xmx1g", "encounters      : 16",
               paste0("omega           : ", if (b == "exa80") "random" else "0")),
             file.path(root, b, "batch-info.txt"))
  writeLines(c("nb.alpha.random.min=0.0", "nb.alpha.random.max=1.0", "nb.omega.random.min=0.0", "nb.omega.random.max=1.0",
               "nb.gamma.random.min=0.1", "nb.gamma.random.max=0.4", "nb.sigma.random.min=1.0", "nb.sigma.random.max=3.0",
               "nb.d.random.min=0.0", "nb.d.random.max=1.0", "nb.N=80", "nb.phi=0.202532", "nb.zeta=10", "nb.n=300"),
             file.path(root, b, "split", "n80-s1", "config.properties"))
}
st <- cluster_check_settings(toy, root)
check("cluster_check_settings(): batch-info lines classified (identical / expected / provenance / not expected)",
      identical(st$options$status[match(c("started", "shards", "jvm options", "encounters", "omega"), st$options$option)],
                c("identical", "identical", "differs (expected: shards, platform, JVM options)", "identical",
                  "differs (NOT expected)")) && !st$ok)
check("... encounters = nb.phi x (N - 1) = 16, burn-in cap 10, configured ranges compared",
      isTRUE(all.equal(st$fixed$exa80[st$fixed$item == "encounters (nb.phi x (N - 1))"], 16, tolerance = 1e-4)) &&
        st$fixed$exa80[st$fixed$item == "burn-in cap (nb.zeta)"] == 10 && all(st$params$configured_exa80 == st$params$configured_ex_a) &&
        length(st$config_diff) == 0)
man <- data.frame(path = list.files(root, recursive = TRUE, full.names = TRUE))
man$path <- gsub("//", "/", man$path, fixed = TRUE)
exa_root <- paste0(gsub("//", "/", root, fixed = TRUE), "exa80/")
h <- exa80_files_md5(man, exa_root)
check("exa80_guard(): NULL without exa80 files, the hash when they are unchanged",
      is.null(exa80_guard(man[0, , drop = FALSE], exa_root, h)) && identical(exa80_guard(man, exa_root, h), h))
cat("nb.n=301\n", file = file.path(root, "exa80", "split", "n80-s1", "config.properties"), append = TRUE)
check_error("... and stops when a file changed", exa80_guard(man, exa_root, h), "differ from those unpacked")
unlink(root, recursive = TRUE)


cat("\n## pipeline targets\n")
cc <- if (has_data(EXA80_ROOT, "cluster check targets"))
  tryCatch(tar_read(cluster_check), error = function(e) NULL) else FALSE
if (is.null(cc)) {
  cat("cluster_check not built (data/exploratory/exa80/ empty) -- skipped\n")
} else if (!isFALSE(cc)) {
  r <- cc$results
  check("both batches: 300 runs at N = 80; 14 tests",
        r$n_exa80[1] == 300 && r$n_ex_a[1] == 300 && nrow(r) == 14)
  check(sprintf("verdict '%s' follows the rule (smallest Holm p %.3g)", if (cc$consistent) "consistent" else "not consistent",
                cc$min_p_holm),
        identical(cc$consistent, all(r$p_holm >= 0.05)))
  check("settings: no batch-info line differs unexpectedly, nb.* settings and parameter ranges identical",
        cc$settings$ok)
  csv <- read.csv("reports/cluster_check_exa80.csv")
  res <- csv[startsWith(csv$section, "comparison"), ]
  check("reports/cluster_check_exa80.csv: every test with its numbers and the verdict",
        nrow(res) == 14 && isTRUE(all.equal(res$p_holm, r$p_holm)) && isTRUE(all.equal(as.numeric(res$exa80), r$exa80)) &&
          csv$exa80[csv$section == "verdict"] == if (cc$consistent) "consistent" else "not consistent")
  check("plots/check/cluster_check_exa80_ecdf.png written", file.exists("plots/check/cluster_check_exa80_ecdf.png"))
}

done()
