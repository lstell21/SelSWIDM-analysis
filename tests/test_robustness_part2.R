# Robustness batch, part 2 (R/12_robustness_part2.R, A18).   Rscript tests/test_robustness_part2.R
#   1. The arm reader, the between-arm intervals, the statement rules and the macros on hand-built inputs.
#   2. The pipeline targets.
source("tests/setup.R")


cat("\n## the arm reader on a hand-built arm\n")
# three cells, one shard each; runs 1-3 at N = 80, 4 at N = 240, 5 at N = 480; run 2 disconnected
root <- paste0(gsub("\\", "/", tempfile("r2"), fixed = TRUE), "/")
runs <- data.frame(N = c(80, 80, 80, 240, 480), alpha = c(0.11, 0.22, 0.33, 0.44, 0.55),
                   sel = c("true", "false", "true", "false", "true"), path = c(3, 150, 3, 3, 3),
                   rounds = c(3, 2, 4, 3, 2))
write_arm <- function(runs, root, rs_alpha = runs$alpha) {
  for (N in unique(runs$N)) {
    d <- file.path(root, paste0("X-n", N), "split", paste0("n", N, "-s1"))
    dir.create(file.path(d, "data", "nunnerbuskens"), recursive = TRUE, showWarnings = FALSE)
    writeLines(c("nb.N.random.min=80", paste0("nb.N=", N)), file.path(d, "config.properties"))
    k <- which(runs$N == N)
    write.table(data.frame(nb.ep.structure = "dynamic", nb.alpha = runs$alpha[k], nb.selective = runs$sel[k],
                           net.pathlength.pre.epidemic.av = runs$path[k], net.dynamic.pct.rec = 50),
                file.path(d, "data", "nunnerbuskens", "simulation-summary.csv"), sep = ";", row.names = FALSE, quote = FALSE)
    rs <- do.call(rbind, lapply(k, function(i) data.frame(
      sim.round = 1:(2 + runs$rounds[i]), nb.ep.structure = "dynamic", nb.alpha = rs_alpha[i], nb.selective = runs$sel[i],
      sim.stage = c("pre-epidemic", rep("active-epidemic", runs$rounds[i]), "post-epidemic"),
      net.assortativity.risk.perception = i / 10 + c(0, seq_len(runs$rounds[i]) / 100, 0.5))))
    write.table(rs, file.path(d, "data", "nunnerbuskens", "round-summary.csv"), sep = ";", row.names = FALSE, quote = FALSE)
  }
}
write_arm(runs, root)
ar <- read_robust_arm("X", "guard", root)
check("read_robust_arm(): the cells pooled in N order, extend_data()'s sim.cnt and s, connected runs only",
      nrow(ar$complete) == 5 && identical(ar$complete$nb.N, c(80, 80, 80, 240, 480)) &&
        identical(ar$filtered$sim.cnt, c(1L, 3L, 4L, 5L)) && identical(ar$complete$nb.isselective, c(1, 0, 1, 0, 1)))
# the last active-epidemic round of run i holds i / 10 + rounds_i / 100
check("... C1 reads the homophily at each connected run's last active-epidemic round, by s (homophily_at_outbreak_end())",
      isTRUE(all.equal(ar$c1$selective, c(0.13, 0.34, 0.52))) && isTRUE(all.equal(ar$c1$random, 0.43)) &&
        isTRUE(all.equal(ar$end$net.assortativity.risk.perception, c(0.13, 0.34, 0.43, 0.52))))
check("... NULL without the guard", is.null(read_robust_arm("X", NULL, root)))
unlink(root, recursive = TRUE)
root <- paste0(gsub("\\", "/", tempfile("r2"), fixed = TRUE), "/")
write_arm(runs, root, rs_alpha = runs$alpha[c(2, 1, 3, 4, 5)])
check_error("... and stops when the round summaries' runs do not line up with the run summaries'",
            read_robust_arm("X", "guard", root), "do not line up")
unlink(root, recursive = TRUE)


cat("\n## between arms, statement rules, macros\n")
row <- function(arm, key, est, lo, hi, unit = "pp") data.frame(arm = arm, key = key, family = "f", label = key, unit = unit,
                                                             estimate = est, lo = lo, hi = hi, n = 10, p = NA)
rows <- rbind(row("A", "q", 1, 0, 2), row("B", "q", 3, 2, 4), row("A", "r", 1, NA, NA), row("B", "r", 2, NA, NA))
bt <- r2_between(rows, "B", "A")
se <- 1 / qnorm(0.975)
check("r2_between(): difference of estimates, +- 1.96 x sqrt(se_1^2 + se_2^2) with se = half-width / 1.96; no interval without one",
      isTRUE(all.equal(bt$estimate, c(2, 1))) && isTRUE(all.equal(bt$lo[1], 2 - qnorm(0.975) * sqrt(2) * se)) &&
        is.na(bt$lo[2]) && identical(bt$arm, c("B - A", "B - A")))
mk <- function(vals) {   # vals: named list key -> c(est, lo, hi), one arm "A"
  do.call(rbind, lapply(names(vals), function(k) row("A", k, vals[[k]][1], vals[[k]][2], vals[[k]][3])))
}
pos <- c(2, 1, 3); neg <- c(-2, -3, -1); nil <- c(0, -1, 1)
base <- list(c1 = pos, "fs-w1" = nil, "fs-w2" = pos, "fs-w4" = nil, "fs-w5" = neg, "fs-w6" = nil,
             "to-w1" = pos, "to-w2" = nil, "sg-w4" = neg, "sg-w5" = nil)
v <- function(vals, rule) robust2_verdict(mk(vals), rule, "A")
check("robust2_verdict(): S1, S3, S4, S5, S6 hold on signs as stated",
      all(vapply(c("homophily", "sign", "takeoff", "contained", "protects"), function(r) v(base, r), "") == "holds"))
check("... S3 fails with a low band below 0 or a high band above 0, or no high band below 0",
      v(modifyList(base, list("fs-w1" = neg)), "sign") == "does not hold" &&
        v(modifyList(base, list("fs-w6" = pos)), "sign") == "does not hold" &&
        v(modifyList(base, list("fs-w5" = nil)), "sign") == "does not hold")
check("... S6 needs no positive low band (only no negative one); S4 and S5 fail when all intervals include 0",
      v(modifyList(base, list("fs-w2" = nil)), "protects") == "holds" && v(modifyList(base, list("fs-w2" = nil)), "sign") == "does not hold" &&
        v(modifyList(base, list("to-w1" = nil)), "takeoff") == "does not hold" &&
        v(modifyList(base, list("sg-w4" = nil)), "contained") == "does not hold" &&
        v(modifyList(base, list(c1 = neg)), "homophily") == "does not hold")
check("... the statements the arms cannot speak to are 'not testable here'",
      all(startsWith(vapply(c("unsorted", "paired", "interpretation", "design"), function(r) v(base, r), ""), "not testable here")))

tab <- do.call(rbind, lapply(ROBUST2_HEADLINE, function(k) do.call(rbind, lapply(c(ROBUST_ARMS, ROBUST2_COMPARISONS), function(a)
  row(a, k, if (k == "c1") 0.4567 else -1.25, if (k == "c1") 0.4 else -2.04, if (k == "c1") 0.5 else 0.04,
      if (k == "c1") "Fisher z" else "pp")))))
f <- tempfile(fileext = ".tex")
invisible(write_robust2_macros(list(table = tab), f))
mac <- readLines(f)
defs <- regmatches(mac, regexec("^\\\\expandafter\\\\def\\\\csname robust@([^\\\\]+)\\\\endcsname\\{(.*)\\}$", mac))
defs <- defs[lengths(defs) == 3]
mv <- setNames(vapply(defs, `[`, "", 3), vapply(defs, `[`, "", 2))
check(sprintf("write_robust2_macros(): %d keys (%d quantities x A, B, C, ba, cb, each with -ci), none twice",
              length(mv), length(ROBUST2_HEADLINE)), length(mv) == length(ROBUST2_HEADLINE) * 10 && !anyDuplicated(names(mv)))
check("... pp with one decimal and an explicit sign, Fisher z with three; intervals in brackets, math mode",
      identical(unname(mv[c("fs-w1-ba", "fs-w1-ba-ci", "c1-A", "c1-cb-ci")]),
                c("$-1.2$", "[$-2.0$, $0.0$]", "$+0.457$", "[$0.400$, $0.500$]")))
unlink(f)


cat("\n## pipeline targets\n")
rp <- if (has_data(ROBUST_ROOT, "robustness targets (part 2)"))
  tryCatch(tar_read(robustness2), error = function(e) NULL) else FALSE
if (is.null(rp)) {
  cat("robustness2 not built (data/robustness/ empty) -- skipped\n")
} else if (!isFALSE(rp)) {
  m <- rp$meta
  check("three arms, 26,000 runs each (20,000 / 5,000 / 1,000 at N = 80 / 240 / 480)",
        all(m$runs[is.na(m$N)] == 26000) && all(m$runs[!is.na(m$N)] == rep(c(20000, 5000, 1000), 3)))
  da <- tar_read(robustness2_data_A); ea <- tar_read(robustness2_A)
  check("arm A: the connected runs are those with path length < 100; C1's vectors are the end frame's, by s",
        nrow(da$filtered) == sum(da$complete$net.pathlength.pre.epidemic.av < 100) &&
          identical(da$end$net.assortativity.risk.perception[da$end$nb.isselective == 1], da$c1$selective) &&
          identical(da$end$net.assortativity.risk.perception[da$end$nb.isselective == 0], da$c1$random))
  check("... the paper's functions on the arm: omega_gradient() and takeoff_test() give the stored values again",
        isTRUE(all.equal(omega_gradient(da$filtered %>% as_proportion()), ea$gradient)) &&
          isTRUE(all.equal(takeoff_test(da$filtered %>% as_proportion())$diff_pp, ea$takeoff$diff_pp)))
  tab <- rp$table
  check(sprintf("every quantity in A, B, C, B - A and C - B (%d keys); the %d main-design AME keys",
                length(unique(tab$key)), nrow(ROBUST2_AME)),
        all(table(tab$key) == 5) && all(ROBUST2_AME$key %in% tab$key) && nrow(ROBUST2_AME) == 29)
  x <- tab[tab$key == "fs-w1", ]
  check("... B - A and C - B are the differences of the arms' estimates",
        isTRUE(all.equal(x$estimate[x$arm == "B - A"], x$estimate[x$arm == "B"] - x$estimate[x$arm == "A"])) &&
          isTRUE(all.equal(x$estimate[x$arm == "C - B"], x$estimate[x$arm == "C"] - x$estimate[x$arm == "B"])))
  st <- rp$statements
  check("statement table: nine statements, each arm's verdict by the rules",
        nrow(st) == 9 && all(vapply(ROBUST_ARMS, function(a)
          identical(st[[a]], unname(vapply(st$rule, function(r) robust2_verdict(tab, r, a), ""))), logical(1))))
  csv <- read.csv("reports/robustness_part2.csv")
  check("reports/robustness_part2.csv: every quantity, the runs and the statements",
        sum(csv$family != "data" & csv$family != "statement") == nrow(tab) && sum(csv$family == "statement") == 27)
  mac <- readLines("reports/robustness_macros.tex")
  check("reports/robustness_macros.tex: 200 keys; robustness_part2.md and the figure written",
        sum(startsWith(mac, "\\expandafter\\def")) == 200 && file.exists("reports/robustness_part2.md") &&
          file.exists("plots/print/appendix/robust_omega_gradient_pp.png"))
}

done()
