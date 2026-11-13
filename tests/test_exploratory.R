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


cat("\n## macros (A15): key scheme, formats, Wilson\n")
dg <- c("R1 exclusion % by alpha bin", "R2 take-off % by gamma band (alpha <= 0.9, connected, adapting)",
        "R7 mean final size % by gamma band (alpha <= 0.6, connected)", "R5 mean pre-outbreak degree by N",
        "R5 pre-outbreak risk-perception assortativity by omega band", "R6 wall time of the arm, hours (batch-info: started to finished)")
code <- ex_macro_code(dg)
check("key scheme: diagnostic code (with le06 / le09 for the alpha range), item from the CSV key",
      identical(code, c("r1", "r2le09", "r7sizele06", "r5deg", "r5asr", "r6hours")) &&
        identical(ex_macro_item(code, c("(0.6,0.7]", "[0.15, 0.20)", "[0.1, 0.2)", "480", "[0,0.1]", "all shards")),
                  c("a6", "g15", "g10", "n480", "o0", "all")))
check("formats: shares one decimal (the s share x 100), counts in \\num{}, negatives in math mode",
      identical(ex_macro_value(c("sshare", "r1", "r4", "r5deg", "r5asr", "r6hours"), c(0.4911, 28.16, 900, 7.4612, -0.00278, 15.44)),
                c("49.1", "28.2", "\\num{900}", "7.46", "$-0.003$", "15.4")))
w <- wilson_pct(49, 174)
check("wilson_pct(): the Wilson score interval (prop.test without continuity correction), in %",
      isTRUE(all.equal(unname(w), 100 * prop.test(49, 174, correct = FALSE)$conf.int[1:2])))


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

  cat("\n## reports/exploratory_macros.tex and exploratory_r1_table.tex (A15)\n")
  mac <- readLines("reports/exploratory_macros.tex", encoding = "UTF-8")
  def <- regmatches(mac, regexec("^\\\\expandafter\\\\def\\\\csname expl@([^\\\\]+)\\\\endcsname\\{(.*)\\}$", mac))
  def <- def[lengths(def) == 3]
  mv <- setNames(vapply(def, `[`, "", 3), vapply(def, `[`, "", 2))
  num <- function(v) as.numeric(gsub("\\\\num\\{|\\}|\\$", "", v))
  csv <- read.csv("reports/exploratory_diagnostics.csv")
  code <- ex_macro_code(csv$diagnostic)
  keys <- paste(code, EX_ARM_KEYS[csv$arm], ex_macro_item(code, csv$key), sep = "-")
  base <- sub("le[0-9]+$", "", code)
  digits <- c(sshare = 1, r1 = 1, r2 = 1, r3 = 1, r7size = 1, r7takeoff = 1, r6hours = 1, r4 = 0, r6shards = 0,
              r5deg = 2, r5clu = 3, r5asr = 3)[base]
  expect <- round(ifelse(base == "sshare", 100, 1) * csv$value, digits)
  check(sprintf("%d keys, each defined once: one per CSV row (%d), n per R1 bin (30), 18 derived", length(mv), nrow(csv)),
        !anyDuplicated(names(mv)) && length(mv) == nrow(csv) + 30 + 18 && !anyDuplicated(keys))
  check("every CSV row has its key, with the CSV value (shares and hours one decimal, counts exact, R5 two or three)",
        all(keys %in% names(mv)) && all(abs(num(mv[keys]) - expect) < 1e-9))
  check("the deposit's arms only (A27): no row of the earlier main design in the CSV, no -old- key in the macro file",
        !any(ex$table$arm == "old main design") && !any(csv$arm == "old main design") &&
          !any(grepl("-old-", names(mv), fixed = TRUE)))
  check("... the seven keys the manuscript cites, as before the split",
        identical(unname(mv[c("pairs-P", "r1-A-a9", "r1-B-a9", "r2le09-A-g10", "runs-A", "runs-B", "runs-total")]),
                  c("\\num{900}", "98.9", "95.7", "50.6", "\\num{1800}", "\\num{900}", "\\num{3600}")))
  check("... spot checks of the scheme: r1-A-a6 28.2, r5asr-B-all $-0.003$, r6hours-A-all 15.4, r4-P-pairs \\num{900}",
        identical(unname(mv[c("r1-A-a6", "r5asr-B-all", "r6hours-A-all", "r4-P-pairs")]),
                  c("28.2", "$-0.003$", "15.4", "\\num{900}")))
  r1 <- csv[code == "r1", ]
  check("r1n-<arm>-<bin>: the runs per R1 bin (the CSV's n)",
        all(num(mv[paste("r1n", EX_ARM_KEYS[r1$arm], ex_macro_item("r1", r1$key), sep = "-")]) == r1$n))
  check("derived: runs 1800 / 900 / 900, pairs 900, total 3600, build 490a1c7, 7 shards, alpha* 0.6",
        identical(num(mv[c("runs-A", "runs-B", "runs-P", "pairs-P", "runs-total", "shards", "alphastar")]),
                  c(1800, 900, 900, 900, 3600, 7, 0.6)) && mv[["build"]] == "490a1c7")
  check("derived: Wilson 95 % for EX-A (0.6, 0.7] 22.0-35.3; for (0.9, 1.0] smallest lower 89.2, largest upper 99.7",
        identical(unname(mv[c("wilson-A-a6-lo", "wilson-A-a6-hi", "wilson-a9-lo", "wilson-a9-hi")]),
                  c("22.0", "35.3", "89.2", "99.7")) &&
          num(mv[["wilson-a9-lo"]]) == min(num(mv[paste0("wilson-", c("A", "B", "P"), "-a9-lo")])) &&
          num(mv[["wilson-a9-hi"]]) == max(num(mv[paste0("wilson-", c("A", "B", "P"), "-a9-hi")])))
  tab <- readLines("reports/exploratory_r1_table.tex")
  rows <- grep("^    \\$[0-9]", tab, value = TRUE)
  cells <- do.call(rbind, lapply(strsplit(sub(" \\\\\\\\$", "", rows), " & "), function(x) as.numeric(x[-1])))
  want <- do.call(cbind, lapply(EXPLORATORY_ARMS, function(a) { d <- r1[r1$arm == a, ]; cbind(round(d$value, 1), d$n) }))
  check("R1 table: ten alpha bins, % and n for EX-A, EX-B, EX-P as in the CSV",
        nrow(cells) == 10 && ncol(cells) == 6 && all(abs(cells - want) < 1e-9))
}


cat("\n## R5 of the earlier main design (scope \"all\", A27)\n")
old_root <- DATA_ROOTS$manuscript$main[["root"]]   # its merge cache, or data/split/ to merge from
old_here <- file.exists(paste0(old_root, "simulation-summary-complete.csv")) ||
  has_data(paste0(old_root, "split"), "exploratory_r5_old (earlier main design)")
if (old_here) {
  r5 <- tryCatch(tar_read(exploratory_r5_old), error = function(e) NULL)
  if (is.null(r5)) {
    cat("exploratory_r5_old not built (SELCOR_SCOPE=all) -- skipped\n")
  } else {
    check("26 rows, all of the earlier main design: degree by N (6), clustering by alpha bin (10), assortativity by omega band (10)",
          nrow(r5) == 26 && all(r5$arm == "old main design") &&
            identical(as.vector(table(sub(" (by|,).*$", "", r5$diagnostic))[c("R5 mean pre-outbreak degree",
              "R5 mean pre-outbreak clustering", "R5 pre-outbreak risk-perception assortativity")]), c(6L, 10L, 10L)))
    check("10,000 runs per N; degree at N = 80 7.548, clustering in (0.9, 1] 0.824 (the values of the CSV before A27)",
          all(r5$n[startsWith(r5$diagnostic, "R5 mean pre-outbreak degree")] == 10000) &&
            round(r5$value[r5$key == "80"], 3) == 7.548 &&
            round(r5$value[startsWith(r5$diagnostic, "R5 mean pre-outbreak clustering") & r5$key == "(0.9,1]"], 3) == 0.824)
    old_csv <- read.csv("reports/exploratory_r5_old.csv")
    check("reports/exploratory_r5_old.csv holds these rows",
          nrow(old_csv) == 26 && identical(old_csv$key, r5$key) && isTRUE(all.equal(old_csv$value, r5$value)))
  }
}

done()
