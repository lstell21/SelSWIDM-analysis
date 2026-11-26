# Tests for the supplement tables written by the pipeline (A21, R/14_tables.R).
#   Rscript tests/test_tables.R
# 1. The number formats on fixed inputs.
# 2. Each file in reports/ against its target: rows and columns as expected and
#    every number equal to the target value at the printed precision.
source("tests/setup.R")

# rows of a written table: lines with cells and full-width \multicolumn rows,
# without comments, blank lines and rules
table_rows <- function(path) {
  x <- trimws(readLines(path, encoding = "UTF-8"))
  x[!startsWith(x, "%") & (grepl("&", x, fixed = TRUE) | startsWith(x, "\\multicolumn"))]
}
cells_of <- function(line) trimws(strsplit(sub("\\\\\\\\(\\[[0-9.]+ex\\])?$", "", line), "&", fixed = TRUE)[[1]])
num_of <- function(cell) {
  x <- gsub("\\\\num\\{|\\{,\\}|[()$}]|\\\\%", "", cell)
  suppressWarnings(as.numeric(x))
}
# printed value equals the target value rounded to the printed decimals
same <- function(cell, value) {
  dec <- nchar(sub("^[^.]*\\.?", "", gsub("[^0-9.]", "", cell)))
  isTRUE(abs(num_of(cell) - round(value, dec)) < 1e-9 + 0.5 * 10^-dec)
}
p_cell_ok <- function(cell, p) {
  cell <- gsub("[$]", "", cell)
  if (p < 0.001) return(cell == "< .001")
  isTRUE(abs(as.numeric(paste0("0", cell)) - p) <= 0.5 * 10^-nchar(sub("^\\.", "", cell)) + 1e-12)
}


cat("\n## number formats\n")
check("fmt_fixed(): fixed decimals, no negative zero",
      identical(fmt_fixed(c(-0.0001, 1.23456, -2.5), 3), c("0.000", "1.235", "-2.500")))
check("fmt_p3() and fmt_p_screen(): '< .001', three decimals; the screen format two from .1",
      identical(fmt_p3(c(0.0004, 0.017, 0.215)), c("< .001", ".017", ".215")) &&
        identical(fmt_p_screen(c(0.0004, 0.011, 0.099, 0.28, 0.004, 0.12)), c("< .001", ".011", ".099", ".28", ".004", ".12")))
check("fmt_count(): \\num{} from five digits, 7{,}440 below",
      identical(fmt_count(c(12031, 7440, 812)), c("\\num{12031}", "7{,}440", "812")))
check("reg_digits(): four decimals with N, three otherwise, one more where an SE prints as 0",
      reg_digits("nb.N", 0.0001) == 4 && reg_digits("nb.N", 0.00004) == 5 && reg_digits("nb.d", 0.023) == 3 &&
        reg_digits("nb.isselective:nb.N", 0.00008) == 4)
check("regression_sig_sentence(): none, one, three terms",
      regression_sig_sentence(data.frame(model = integer(0), label = character(0), p = numeric(0))) ==
        "All terms are significant at $p < .001$." &&
      regression_sig_sentence(data.frame(model = 1, label = "$s$", p = 0.003)) ==
        "All terms are significant at $p < .001$, except $s$ in Model~1 ($p = .003$)." &&
      regression_sig_sentence(data.frame(model = c(1, 2, 2), label = c("$s$", "$N$", "$d$"), p = c(.003, .02, .5))) ==
        "All terms are significant at $p < .001$, except $s$ in Model~1 ($p = .003$), $N$ in Model~2 ($p = .020$), and $d$ in Model~2 ($p = .500$).")


ok_built <- tryCatch({ tar_read(descriptives_main); TRUE }, error = function(e) FALSE)
if (!ok_built) {
  cat("table targets not built -- file section skipped\n")
  done()
}

cat("\n## a. descriptives_table.tex\n")
ds <- tar_read(descriptives_main); rows <- table_rows("reports/descriptives_table.tex")
grp <- rows[startsWith(rows, "\\multicolumn")]; dat <- rows[!startsWith(rows, "\\multicolumn")]
check("seven variable rows in four groups, labels and order as in DESCRIPTIVE_VARS",
      length(dat) == 7 && length(grp) == 4 && identical(vapply(dat, function(l) cells_of(l)[1], "", USE.NAMES = FALSE), ds$label))
check("every number = the target (Mean, SD, Median, IQR, Min, Max; two decimals)",
      all(vapply(seq_along(dat), function(i) {
        cl <- cells_of(dat[i])
        length(cl) == 7 && all(mapply(same, cl[2:7], unlist(ds[i, c("mean", "sd", "median", "iqr", "min", "max")])))
      }, logical(1))))
ssf <- tar_read(ss_data_filtered)
check("... over the analyzed main-design runs; r is the index case's (index.r.sigma)",
      all(ds$n == nrow(ssf)) && isTRUE(all.equal(ds$mean[ds$var == "index.r.sigma"], mean(ssf$index.r.sigma))))


cat("\n## b. regression_main_table.tex, regression_w0_table.tex\n")
check_regression <- function(path, tc3, terms, key) {
  rows <- table_rows(path)
  co1 <- tc3$table_model1$coefficients; co2 <- tc3$table_model2$coefficients
  # coefficient rows: a line followed by a line of standard errors in parentheses
  se_line <- function(l) grepl("^\\(", cells_of(l)[3])
  idx <- which(vapply(seq_along(rows), function(i)
    i < length(rows) && se_line(rows[i + 1]) && !se_line(rows[i]), logical(1)))
  labels <- vapply(rows[idx], function(l) cells_of(l)[1], "", USE.NAMES = FALSE)
  coef_terms <- c("(Intercept)", setdiff(co2$term, "(Intercept)"))
  me <- vapply(REG_MAIN_EFFECTS, `[[`, "", "term")
  lab_of <- function(t) if (t == "(Intercept)") "Intercept" else if (t %in% me) REG_MAIN_EFFECTS[[match(t, me)]]$l1 else term_label(t)
  ok_values <- all(vapply(seq_along(idx), function(j) {
    t <- coef_terms[match(labels[j], vapply(coef_terms, lab_of, ""))]
    if (is.na(t)) return(FALSE)
    b <- cells_of(rows[idx[j]]); s <- cells_of(rows[idx[j] + 1])
    k1 <- match(t, co1$term); k2 <- match(t, co2$term)
    (is.na(k1) || (same(b[2], co1$estimate[k1]) && same(s[2], co1$se[k1]))) &&
      (is.na(k1) == (b[2] == "")) && same(b[3], co2$estimate[k2]) && same(s[3], co2$se[k2]) &&
      num_of(s[3]) != 0
  }, logical(1)))
  inter <- terms[grepl(":", terms, fixed = TRUE)]
  s_int <- inter[startsWith(inter, "nb.isselective:")]
  struct <- setdiff(inter, s_int); struct <- struct[order(match(struct, names(INTERACTION_LABELS)))]
  expected_order <- c("Intercept", vapply(REG_MAIN_EFFECTS[me %in% terms], `[[`, "", "l1"),
                      vapply(c(struct, s_int), term_label, "", USE.NAMES = FALSE))
  shown <- vapply(rows[!startsWith(rows, "$F$") & !startsWith(rows, "Pseudo") & !startsWith(rows, "Observations") &
                         nzchar(vapply(rows, function(l) cells_of(l)[1], ""))], function(l) cells_of(l)[1], "", USE.NAMES = FALSE)
  shown <- shown[shown %in% expected_order]
  fr <- rows[startsWith(rows, "$F$")]; bl <- tc3$table_model2$blocks
  pr <- cells_of(rows[startsWith(rows, "Pseudo")]); ob <- rows[startsWith(rows, "Observations")]
  check(paste0(basename(path), ": rows in the order intercept, s, N, alpha, (omega), d, gamma, sigma, structural, s terms"),
        identical(shown, expected_order) && length(idx) == length(coef_terms))
  check(paste0(basename(path), ": every b and SE = the target (decimals as printed), no SE printed as 0"), ok_values)
  check(paste0(basename(path), ": F rows (alpha overall, gamma x alpha), pseudo R2, observations"),
        length(fr) == nrow(bl) && all(mapply(function(l, f, d) same(sub(".*\\{c\\}\\{([0-9.]+)\\}.*", "\\1", l), f) &&
                                                grepl(sprintf("(%d df)", d), l, fixed = TRUE), fr, bl$F, bl$df)) &&
          same(pr[2], tc3$table_model1$pseudo_r2) && same(pr[3], tc3$table_model2$pseudo_r2) &&
          grepl(sprintf("\\batch{%s} & \\batch{%s}", key, key), ob, fixed = TRUE))
}
check_regression("reports/regression_main_table.tex", tar_read(test_c3), MAIN_TERMS, "main-analyzed")
check_regression("reports/regression_w0_table.tex", tar_read(test_c3_w0), W0_TERMS, "w0-analyzed")


cat("\n## c. regression_notes.tex\n")
nt <- readLines("reports/regression_notes.tex", encoding = "UTF-8")
note_of <- function(k) sub(".*\\\\endcsname\\{(.*)\\}$", "\\1", nt[grepl(sprintf("csname regsignote@%s\\endcsname", k), nt, fixed = TRUE)])
p_all <- function(tc3) c(tc3$table_model1$coefficients$p[-1], tc3$table_model2$coefficients$p[-1], tc3$table_model2$blocks$p)
note_ok <- function(k, tc3) {
  n_ns <- sum(p_all(tc3) >= 0.001)
  s <- note_of(k)
  if (n_ns == 0) s == "All terms are significant at $p < .001$." else lengths(regmatches(s, gregexpr("in Model~", s))) == n_ns
}
gap <- tar_read(exclusion_by_alpha_band)
check("\\regsignote{main} and {w0}: one entry per term with p >= .001 in Models 1 and 2 (none: 'All terms ...')",
      note_ok("main", tar_read(test_c3)) && note_ok("w0", tar_read(test_c3_w0)))
check("\\exclgapmax = largest |selective - random| exclusion gap within a band of alpha, one decimal",
      nrow(gap) == length(ALPHA_BANDS) &&
        same(sub(".*\\{([0-9.]+)\\}$", "\\1", nt[startsWith(nt, "\\newcommand{\\exclgapmax}")]), max(abs(gap$gap_pp))))


cat("\n## d. s_by_alpha_table.tex\n")
sa <- tar_read(s_by_alpha); rows <- table_rows("reports/s_by_alpha_table.tex")
check("one row per band of alpha, labels from ALPHA_BAND_LABELS (top band 0.8-0.9)",
      length(rows) == nrow(sa) && nrow(sa) == length(ALPHA_BAND_LABELS) &&
        all(mapply(function(l, b) startsWith(l, sprintf("$%s$--$%s$", strsplit(b, "-")[[1]][1], strsplit(b, "-")[[1]][2])),
                   rows, ALPHA_BAND_LABELS)))
check("runs, excluded %, b, SE, p = the target; effect from \\ppv{fs-aK} \\ppci{fs-aK}",
      all(vapply(seq_along(rows), function(i) {
        cl <- cells_of(rows[i])
        num_of(cl[2]) == sa$n[i] && same(cl[3], sa$excluded_pct[i]) && same(cl[4], sa$estimate[i]) &&
          same(cl[5], sa$se[i]) && p_cell_ok(cl[6], sa$p[i]) &&
          cl[7] == sprintf("\\ppv{fs-a%d} \\ppci{fs-a%d}", i, i)
      }, logical(1))))


cat("\n## e. screen_s_table.tex\n")
rows <- table_rows("reports/screen_s_table.tex")
hdr <- which(startsWith(rows, "\\multicolumn"))
check_screen <- function(rows, scr) {
  ord <- c(which(scr$admitted)[order(scr$round[scr$admitted])], which(!scr$admitted)[order(scr$p[!scr$admitted])])
  length(rows) == nrow(scr) && all(vapply(seq_along(rows), function(i) {
    r <- scr[ord[i], ]; cl <- cells_of(rows[i])
    cl[1] == term_label(r$term) && same(cl[2], r$estimate_per_sd) && same(cl[3], r$se * abs(r$estimate_per_sd / r$estimate)) &&
      p_cell_ok(cl[4], r$p) && same(cl[5], r$delta_r2) && cl[6] == (if (r$admitted) paste("round", r$round) else "no")
  }, logical(1)))
}
check("two designs; main: every candidate once, admitted from their round in order, the rest from the final round by p",
      length(hdr) == 2 && check_screen(rows[(hdr[1] + 1):(hdr[2] - 1)], tar_read(screen_s_main)))
check("... omega = 0 design the same; estimate and SE per SD, p, delta pseudo R2 = the target",
      check_screen(rows[(hdr[2] + 1):length(rows)], tar_read(screen_s_w0)))


cat("\n## f. screen_structural_table.tex\n")
st <- tar_read(structural_screen_main); rows <- table_rows("reports/screen_structural_table.tex")
check("15 pairs in the screen's order with their labels",
      length(rows) == 15 && nrow(st) == 15 &&
        identical(vapply(rows, function(l) cells_of(l)[1], "", USE.NAMES = FALSE), vapply(st$term, term_label, "", USE.NAMES = FALSE)))
check("1-df pairs: estimate and SE per SD (|b per SD| / sqrt(F)); spline pairs: F and df; p, gain, admitted = the target",
      all(vapply(seq_along(rows), function(i) {
        cl <- cells_of(rows[i]); r <- st[i, ]
        vals <- if (r$df == 1) same(cl[2], r$estimate_per_sd) && same(cl[3], abs(r$estimate_per_sd) / sqrt(r$F)) && cl[4] == "" && cl[5] == ""
                else cl[2] == "" && cl[3] == "" && same(cl[4], r$F) && num_of(cl[5]) == r$df
        vals && p_cell_ok(cl[6], r$p) && same(cl[7], r$gain_r2) && cl[8] == (if (r$admitted) "yes" else "no")
      }, logical(1))))


cat("\n## A29, A32: the designs' names (from TERM_INIT) in the supplement tables\n")
tx <- lapply(setNames(nm = c("exclusion_by_alpha_table", "precision_table", "screen_s_table")),
             function(f) readLines(file.path("reports", paste0(f, ".tex")), encoding = "UTF-8"))
check("no 'Main design' / 'main design' left in the three tables (comment lines included)",
      !any(grepl("main design", unlist(tx), ignore.case = TRUE)))
check("exclusion_by_alpha_table: the two designs' columns headed with their names, omega in bold",
      any(grepl(paste0("\\multicolumn{1}{c}{\\textbf{With initial homophily ($\\boldsymbol{\\omega}$ from 0 to 1)}} & ",
                       "\\multicolumn{1}{c}{\\textbf{Without initial homophily ($\\boldsymbol{\\omega = 0}$)}}"),
                tx$exclusion_by_alpha_table, fixed = TRUE)))
check("precision_table: five rows start with the first design's name, two with the second's",
      sum(startsWith(trimws(tx$precision_table), "With initial homophily ($\\omega$ from 0 to 1), ")) == 5 &&
        sum(startsWith(trimws(tx$precision_table), "Without initial homophily ($\\omega = 0$): ")) == 2)
check("screen_s_table: the two designs' heads are their names",
      any(grepl("\\textit{With initial homophily ($\\omega$ from 0 to 1)} ($n = \\batch{main-analyzed}$)", tx$screen_s_table,
                fixed = TRUE)) &&
        any(grepl("\\textit{Without initial homophily ($\\omega = 0$)} ($n = \\batch{w0-analyzed}$)", tx$screen_s_table,
                  fixed = TRUE)))
cat("\n## A35: no paired batch and no H3 test in the supplement tables\n")
pt <- tx$precision_table
rows <- grep("\\\\\\\\$", pt, value = TRUE)
check("precision_table: no paired-batch row, no H3 anywhere (header included); its head reads 'pp'",
      !any(grepl("Paired batch|H3", pt)) && any(grepl("\\multicolumn{2}{c}{pp} \\\\", pt, fixed = TRUE)))
check(sprintf("... %d rows below the two head rows: the seven design rows and the H1 row, in PRECISION_TABLE_ROWS' order",
              length(rows) - 2),
      length(rows) == 2 + 8 && identical(names(PRECISION_TABLE_ROWS)[8], "h1-share") &&
        identical(sub(" & .*$", "", trimws(rows[-(1:2)])), unname(PRECISION_TABLE_ROWS)))
pr <- tryCatch(tar_read(precision), error = function(e) NULL)
if (!is.null(pr))
  # A37: the paired batch's rows (p3-delta, p3-w1) in scope "all" only
  check("... the precision target still computes the dropped H3 row (h3-low), the paired batch's (p3-delta, p3-w1) in scope \"all\" only",
        "h3-low" %in% pr$rows$key && all(c("p3-delta", "p3-w1") %in% pr$rows$key) == scope_all &&
          any(pr$rows$batch %in% "paired") == scope_all)
et <- tx$exclusion_by_alpha_table
ex <- tryCatch(tar_read(exclusion_by_alpha), error = function(e) NULL)
check("exclusion_by_alpha_table: four batch columns (the two designs, tie-level 1 and 2), no paired batch",
      any(grepl("\\begin{tabular}{l r r r r}", et, fixed = TRUE)) && !any(grepl("Paired", et)) &&
        identical(EXCLUSION_TABLE_BATCHES, c("main", "w0", "tie1", "tie2")))
if (!is.null(ex)) {
  body <- grep("^\\s*\\$[0-9.]+\\$--", et, value = TRUE)
  cells <- do.call(rbind, lapply(strsplit(sub(" \\\\\\\\$", "", trimws(body)), " & ", fixed = TRUE), `[`, -1))
  expect <- sapply(EXCLUSION_TABLE_BATCHES, function(b)
    sprintf("%.1f", ex$excluded_pct[ex$batch == b][match(EXCLUSION_BINS[seq_len(nrow(cells))], ex$bin[ex$batch == b])]))
  check(sprintf("... every cell (%d bins x 4) is its batch's share in exclusion_by_alpha; the paired batch computed in scope \"all\" only (A37)",
                nrow(cells)),
        identical(unname(cells), unname(expect)) && ("paired" %in% ex$batch) == scope_all)
}

tables <- c(list.files("reports", "_table\\.tex$", full.names = TRUE), "reports/regression_notes.tex")
check(sprintf("no 'pre-existing' in any of the %d table files the pipeline writes (A32)", length(tables)),
      !any(grepl("pre-existing", unlist(lapply(tables, readLines, encoding = "UTF-8")), ignore.case = TRUE)))

done()
