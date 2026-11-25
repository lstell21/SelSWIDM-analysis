# H_G at the outbreak's start, the premise levels, the within-omega check and the
# term constant (A32; R/03_specification.R, R/06_ame.R, R/17_hg_vs_omega.R).
#   Rscript tests/test_hg.R
#   1. ame_bands() with the omega defaults returns what ame_omega_bands()
#      returns; the edges of the H_G bins.
#   2. levels_s() on a hand-built model: selective - random is ame_s()'s AME.
#   3. The targets: AMEs and runs per H_G bin, the premise levels, the keys.
#   4. The within-omega check: rows, CSV, table rows, macros; against Claude
#      Science's reference CSVs where they are (reports/memo/, not deposited).
#   5. The term constant: every design name and label built from TERM_INIT.
source("tests/setup.R")
d_all <- tryCatch(tar_read(ss_data_filtered) %>% as_proportion(), error = function(e) NULL)


cat("\n## ame_bands() and the H_G bins\n")
bin_of <- function(x) vapply(x, function(v) which(vapply(HG_BANDS, function(b) v >= b[1] && v < b[2], logical(1))),
                             integer(1))
check("H_G bins: below 0.05 (negative values included) the lowest, from 0.85 the top; every value in exactly one bin",
      identical(unname(bin_of(c(-0.15, 0, 0.0499, 0.05, 0.1499, 0.15, 0.6499, 0.65, 0.8499, 0.85, 0.9994, 1))),
                c(1L, 1L, 1L, 2L, 2L, 3L, 4L, 5L, 5L, 6L, 6L, 6L)))
check("... the inner cut points of OMEGA_BANDS; keys 'H_G < 0.05' ... 'H_G > 0.85', printed as the omega bands",
      identical(vapply(HG_BANDS[-1], `[`, 0, 1), vapply(OMEGA_BANDS[-1], `[`, 0, 1)) &&
        identical(HG_BAND_LABELS[c(1, 6)], c("H_G < 0.05", "H_G > 0.85")) && identical(HG_BAND_DISPLAY, OMEGA_BAND_DISPLAY) &&
        HG_VAR == "net.assortativity.risk.perception.pre.epidemic")
if (is.null(d_all)) {
  cat("ss_data_filtered not built -- skipped\n")
} else {
  set.seed(32)
  sub <- d_all[sample(nrow(d_all), 3000), ]
  check("ame_bands() with the defaults returns what ame_omega_bands() returns (3,000 runs, final size and pooled rows)",
        identical(ame_bands(sub, "toy", parts = "final"), ame_omega_bands(sub, "toy", parts = "final")))
}


cat("\n## levels_s() on a hand-built model\n")
set.seed(1)
n <- 4000
toy <- data.frame(nb.isselective = rep(0:1, n / 2), nb.omega = runif(n))
toy$y <- rbinom(n, 1, plogis(-0.5 + 0.8 * toy$nb.isselective - 1.2 * toy$nb.omega * toy$nb.isselective))
fit <- glm(y ~ nb.isselective * nb.omega, family = binomial, data = toy)
lv <- levels_s(fit, B = 500)
a <- ame_s(fit, B = 500)
pr <- function(s) 100 * mean(predict(fit, transform(toy, nb.isselective = s), type = "response"))
check("levels: mean predicted response over every run with s set to 0 (random) and to 1 (selective)",
      identical(lv$condition, c("random", "selective")) && isTRUE(all.equal(lv$level, c(pr(0), pr(1)))))
check("... selective - random is ame_s()'s AME; intervals hold the levels; runs per condition",
      isTRUE(all.equal(lv$level[2] - lv$level[1], a$ame_pp)) && all(lv$lo < lv$level & lv$level < lv$hi) &&
        identical(lv$runs, c(2000L, 2000L)))


cat("\n## the targets of the H_G bins\n")
hg <- tryCatch(tar_read(ame_pp_hg), error = function(e) NULL)
pl <- tryCatch(tar_read(premise_levels_hg), error = function(e) NULL)
if (is.null(hg) || is.null(pl) || is.null(d_all)) {
  cat("ame_pp_hg / premise_levels_hg not built -- skipped\n")
} else {
  check("ame_pp_hg: the three parts in each of the six H_G bins of the design with initial homophily (18 rows)",
        nrow(hg) == 18 && all(hg$design == "main") && setequal(hg$scope, HG_BAND_LABELS) && all(table(hg$scope) == 3) &&
          setequal(hg$part, names(AME_PARTS)) && all(is.finite(c(hg$ame_pp, hg$lo, hg$hi))))
  check(sprintf("... the final-size fits cover every analysed run once (%s)", format(nrow(d_all), big.mark = ",")),
        sum(hg$n[hg$part == "final"]) == nrow(d_all))
  runs <- table(factor(bin_of(d_all[[HG_VAR]]), 1:6), d_all$nb.isselective)
  m <- pl[pl$design == "main", ]
  check("premise_levels_hg: six bins and omega = 0, two conditions each; runs per bin and condition as in the data",
        nrow(pl) == 14 && identical(unique(pl$bin), c("omega = 0", HG_BAND_LABELS)) &&
          all(m$runs[m$condition == "random"] == runs[, "0"]) && all(m$runs[m$condition == "selective"] == runs[, "1"]))
  dif <- pl$level[pl$condition == "selective"] - pl$level[pl$condition == "random"]
  ame <- c(tar_read(ame_pp_omega0)$ame_pp[tar_read(ame_pp_omega0)$scope == "omega = 0" &
                                           tar_read(ame_pp_omega0)$part == "final"],
           vapply(HG_BAND_LABELS, function(l) hg$ame_pp[hg$scope == l & hg$part == "final"], 0))
  check("... selective - random is the bin's final-size AME (ame_pp_hg; omega = 0: ame_pp_omega0), to 1e-8",
        max(abs(dif - ame)) < 1e-8)
  check("... the intervals hold the levels; levels in percent", all(pl$lo < pl$level & pl$level < pl$hi) &&
          all(pl$level > 0 & pl$level < 100))
  k <- ame_hg_keys(hg)
  check("keys to-h1 ... to-h6, sg-h1 ... sg-h6, fs-h1 ... fs-h6, bin 1 the lowest",
        identical(k$key, c(paste0("to-h", 1:6), paste0("sg-h", 1:6), paste0("fs-h", 1:6))) &&
          identical(k$scope[k$key == "fs-h1"], HG_BAND_LABELS[1]) && identical(k$part[k$key == "sg-h6"], "conditional"))
  mac <- readLines(tar_read(ame_pp_macros))
  r1 <- k[k$key == "to-h1", ]
  check("ame_pp_macros.tex: e.g. to-h1 as \\ppe, \\ppv and \\ppci, in the format of the band keys",
        sprintf("\\expandafter\\def\\csname ppe@to-h1\\endcsname{$%s$~pp [$%s$, $%s$]}", fmt_pp(r1$ame_pp, TRUE),
                fmt_pp(r1$lo), fmt_pp(r1$hi)) %in% mac &&
          all(sprintf("\\expandafter\\def\\csname ppv@%s\\endcsname{$%s$}", k$key, fmt_pp(k$ame_pp, TRUE)) %in% mac))
  csv <- read.csv("reports/ame_pp_hg.csv", encoding = "UTF-8")
  check("reports/ame_pp_hg.csv: 14 levels and 18 AMEs, keyed", nrow(csv) == 32 &&
          setequal(csv$key, c(k$key, paste0("lv-", rep(c("r", "s"), 7), "-", rep(c("w0", paste0("h", 1:6)), each = 2)))))
  st <- tar_read(stats_values)
  check("stats_macros: lv-r-h1 ... lv-s-w0 with one decimal, from premise_levels_hg",
        all(paste0("lv-", rep(c("r", "s"), each = 7), "-", c("w0", paste0("h", 1:6))) %in% st$key) &&
          st$value[st$key == "lv-s-h6"] == sprintf("%.1f", pl$level[pl$bin == HG_BAND_LABELS[6] & pl$condition == "selective"]))
}


cat("\n## the within-omega check\n")
hp <- tryCatch(tar_read(hg_vs_omega_pooled), error = function(e) NULL)
hb <- tryCatch(tar_read(hg_vs_omega_bins), error = function(e) NULL)
if (is.null(hp) || is.null(hb)) {
  cat("hg_vs_omega_pooled / hg_vs_omega_bins not built -- skipped\n")
} else {
  check("pooled: s x omega and s x H_G for final size, take-off and size given take-off",
        nrow(hp) == 6 && identical(unique(hp$outcome), HGW_OUTCOMES) && setequal(hp$term, c("s:omega", "s:hg")))
  check(sprintf("... on every analysed run (%s), size given take-off on the runs that took off",
                format(max(hp$n), big.mark = ",")),
        all(hp$n[hp$outcome != "size given take-off"] == nrow(d_all)) &&
          all(hp$n[hp$outcome == "size given take-off"] == sum(d_all$net.dynamic.pct.rec * 100 > TAKEOFF_PCT)))
  check(sprintf("... r(omega, H_G) = %.3f, as one value", hp$r_omega_hg[1]),
        length(unique(hp$r_omega_hg)) == 1 && abs(hp$r_omega_hg[1] - cor(d_all$nb.omega, d_all[[HG_VAR]])) < 1e-12)
  check("bins: ten omega bins of width 0.1 x three outcomes; the bins' runs add up to all runs",
        nrow(hb) == 30 && length(unique(hb$omega_bin)) == 10 && sum(hb$n[hb$outcome == "final size"]) == nrow(d_all) &&
          all(hb$sd_hg > 0))
  ref <- "reports/memo/handoff-2026-10-14/handover/A32"
  if (!file.exists(file.path(ref, "a1_pooled.csv"))) {
    cat("Claude Science's reference CSVs (reports/memo/, not deposited) not here -- skipped\n")
  } else {
    rp <- merge(hp, read.csv(file.path(ref, "a1_pooled.csv"), encoding = "UTF-8"), by = c("outcome", "term"))
    rb <- merge(hb, read.csv(file.path(ref, "a1_bins.csv"), encoding = "UTF-8"), by = c("omega_bin", "outcome"))
    dmax <- max(abs(c(rp$b.x - rp$b.y, rp$se.x - rp$se.y, rb$b - rb$b_s_hg, rb$se.x - rb$se.y)))
    check(sprintf("every b and SE as in a1_pooled.csv and a1_bins.csv within 0.002 (largest difference %.1e), same runs", dmax),
          nrow(rp) == 6 && nrow(rb) == 30 && dmax < 0.002 && all(rp$n.x == rp$n.y) && all(rb$n.x == rb$n.y))
  }
  csv <- read.csv("reports/hg_vs_omega.csv", encoding = "UTF-8")
  check("reports/hg_vs_omega.csv: 6 pooled and 30 bin rows", nrow(csv) == 36 && sum(csv$scope == "pooled") == 6)
  tx <- readLines("reports/hg_vs_omega_table.tex", encoding = "UTF-8")
  rows <- grep("\\\\\\\\$", tx, value = TRUE)
  check("hg_vs_omega_table.tex: two blocks (pooled, 3 rows; bins, 10 rows), each with a head row, six columns",
        length(rows) == 3 + 10 + 4 && sum(grepl("\\midrule", tx, fixed = TRUE)) == 1 &&
          all(lengths(regmatches(rows[!grepl("multicolumn", rows)], gregexpr("&", rows[!grepl("multicolumn", rows)]))) == 5))
  st <- tar_read(stats_values)
  hk <- c(outer(c("hgw-fs", "hgw-to", "hgw-sg"), c("-shg-b", "-shg-se", "-som-b", "-som-se"), paste0))
  check("stats_macros: hgw-{fs,to,sg}-{shg,som}-{b,se}, hgw-r, hgw-neg ('10 of 10' form), hgw-sig",
        all(c(hk, "hgw-r", "hgw-neg", "hgw-sig") %in% st$key) && grepl("^[0-9]+ of 10$", st$value[st$key == "hgw-neg"]) &&
          st$value[st$key == "hgw-fs-shg-b"] == fmt_fixed(hgw_of(hp, "final size", "s:hg"), 3))
}


cat("\n## the term constant\n")
check("TERM_INIT 'initial homophily'; the designs' names built from it",
      TERM_INIT == "initial homophily" && DESIGN_NAMES[["main"]] == "with initial homophily (ω from 0 to 1)" &&
        DESIGN_NAMES[["w0"]] == "without initial homophily (ω = 0)" &&
        DESIGN_NAMES_TEX[["w0"]] == "without initial homophily ($\\omega = 0$)")
check("... panel titles, Figure 2's keys, table heads and rows, batch text and Figure 2's x title use them",
      identical(unname(DESIGN_TITLES), c("With initial homophily\n(ω from 0 to 1)", "Without initial homophily\n(ω = 0)")) &&
        identical(PP_DESIGNS, c("with initial homophily\n(ω from 0 to 1)", "without initial homophily\n(ω = 0)")) &&
        EXCLUSION_TABLE_HEADS[["w0"]] == "\\textbf{Without initial homophily ($\\boldsymbol{\\omega = 0}$)}" &&
        startsWith(PRECISION_TABLE_ROWS[["fs-pooled"]], "With initial homophily ($\\omega$ from 0 to 1), ") &&
        startsWith(PRECISION_TABLE_ROWS[["fs-w0"]], "Without initial homophily ($\\omega = 0$): ") &&
        BATCH_TEX[["w0"]] == "design without initial homophily ($\\omega = 0$)" &&
        PRINT_LABEL_MAP[["Baseline likelihood of ties similar in risk perception (ω)"]] == "Initial homophily (ω)")
code <- unlist(lapply(list.files("R", "\\.R$", full.names = TRUE), function(f) {
  x <- readLines(f, encoding = "UTF-8")
  x <- sub("#.*$", "", x)   # code only (no '#' in these strings)
  x[nzchar(trimws(x))]
}))
check("in the code under R/ no 'pre-existing homophily' is left, and 'initial homophily' is written only in TERM_INIT",
      !any(grepl("pre-existing\\s+homophily", code, ignore.case = TRUE)) &&
        identical(grep("initial homophily", code, value = TRUE), 'TERM_INIT <- "initial homophily"'))

done()
