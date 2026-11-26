# Tests for the statistics of the text as macros (A22, R/15_stats_macros.R).
#   Rscript tests/test_stats_macros.R
# 1. The formats and the small helpers on fixed inputs.
# 2. reports/stats_macros.tex: every key equals the value of its target (read
#    here with tar_read and extracted as STATS_SPEC says), and the map agrees.
source("tests/setup.R")

cat("\n## formats and helpers\n")
check("st_p(): '< .001' or '= .xxx'", identical(st_p(c(0.0002, 0.2141, 0.044)), c("< .001", "= .214", "= .044")))
check("st_int(): thousands with {,}", identical(st_int(c(278041614, 47339, 4)), c("278{,}041{,}614", "47{,}339", "4")))
check("st_signed(): '+' on positive values, none on zero",
      identical(st_signed(c(0.46, -0.44, 0.04), 1), c("+0.5", "-0.4", "0.0")))
check("st_ppe(): the \\ppe style", st_ppe(c(1.234, 0.61, 1.86)) == "$+1.2$~pp [$0.6$, $1.9$]")
check("ALPHA_BIN_TEX(): closed first bin, right-closed others",
      ALPHA_BIN_TEX("[0,0.1]") == "$0 \\leq \\alpha \\leq 0.1$" && ALPHA_BIN_TEX("(0.8,0.9]") == "$0.8 < \\alpha \\leq 0.9$")
pk <- data.frame(gamma = c(0.1, 0.2, 0.3, 0.4), interior = c(TRUE, TRUE, FALSE, FALSE), declines = c(FALSE, FALSE, TRUE, TRUE))
check("peak_last_gamma() and decline_from_gamma()", peak_last_gamma(pk) == 0.2 && decline_from_gamma(pk) == 0.3)
check("verdict(): the interval on the predicted side of 0",
      verdict(0.1, 0.3, 1) == "holds" && verdict(-0.1, 0.3, 1) == "does not hold" && verdict(-0.3, -0.1, -1) == "holds")
check("STATS_SPEC: unique keys, every row with target, expr, format and place",
      !anyDuplicated(STATS_SPEC$key) && all(nzchar(STATS_SPEC$target)) && all(nzchar(STATS_SPEC$expr)) &&
        all(STATS_SPEC$fmt %in% c("d0", "d1", "d2", "d3", "d4", "d5", "s1", "s2", "s3", "int", "p", "ppe", "ppe2", "text")) &&
        all(nzchar(STATS_SPEC$place)))

built <- tryCatch({ tar_read(stats_values); TRUE }, error = function(e) FALSE)
if (!built) {
  cat("stats targets not built -- file section skipped\n")
  done()
}

cat("\n## reports/stats_macros.tex against the targets\n")
mac <- readLines("reports/stats_macros.tex", encoding = "UTF-8")
defs <- mac[startsWith(mac, "\\expandafter\\def\\csname stat@")]
keys <- sub("^\\\\expandafter\\\\def\\\\csname stat@([^\\\\]+)\\\\endcsname\\{.*$", "\\1", defs)
vals <- sub("^\\\\expandafter\\\\def\\\\csname stat@[^\\\\]+\\\\endcsname\\{(.*)\\}$", "\\1", defs)
# A37: the keys of the paired batch's targets in scope "all" only
spec <- if (scope_all) STATS_SPEC else STATS_SPEC[!STATS_SPEC$target %in% STATS_PAIRED_TARGETS, ]
check(sprintf("one definition per key of STATS_SPEC, in its order (%d keys; the paired batch's %d in scope \"all\" only)",
              nrow(spec), sum(STATS_SPEC$target %in% STATS_PAIRED_TARGETS)), identical(keys, spec$key))
cache <- list()
expected <- vapply(seq_len(nrow(spec)), function(i) {
  tg <- spec$target[i]
  if (is.null(cache[[tg]])) cache[[tg]] <<- tar_read_raw(tg)
  v <- eval(parse(text = spec$expr[i]), envir = list2env(list(x = cache[[tg]]), parent = globalenv()))
  st_format(v, spec$fmt[i])
}, "")
bad <- which(vals != expected)
check(sprintf("every key equals its target's value (%d keys)", length(keys)), length(bad) == 0)
if (length(bad)) cat(sprintf("  %s: file %s, target %s\n", keys[bad], vals[bad], expected[bad]), sep = "")
mp <- read.csv("reports/stats_macros_map.csv", colClasses = "character", encoding = "UTF-8")
check("stats_macros_map.csv: same keys and values; target, place and old as in STATS_SPEC",
      identical(mp$key, keys) && identical(mp$value, vals) && identical(mp$target, spec$target) &&
        identical(mp$place, spec$place) && identical(mp$old, spec$old))
if (!scope_all) {
  check("scope \"paper\" (A37): no key of the paired batch (p3-*, placebo-*) in the file or the map; no key says 'paired batch'",
        !any(grepl("^(p3|placebo)-", c(keys, mp$key))) && !any(grepl("paired", vals)))
}

cat("\n## A24: key formats, the empty alpha bin\n")
val_of <- function(k) vals[keys == k]
check("st_ppe2(): two decimals, the sign on the value",
      st_ppe2(c(-0.9412, -1.7563, -0.0451)) == "$-0.94$~pp [$-1.76$, $-0.05$]" &&
        st_ppe2(c(0.004, -0.2, 0.3)) == "$0.00$~pp [$-0.20$, $0.30$]")   # 0.00 unsigned, as fmt_pp() does
check("tos-to-w4-20 and tos-to-w5-20 with two decimals (value and interval)",
      all(grepl("^\\$[+-][0-9]+\\.[0-9]{2}\\$~pp \\[\\$-?[0-9]+\\.[0-9]{2}\\$, \\$-?[0-9]+\\.[0-9]{2}\\$\\]$",
                c(val_of("tos-to-w4-20"), val_of("tos-to-w5-20")))))
if (scope_all) {
  check("p3-dlt-w1 ... w6 carry their sign (+ or -, 0.0 unsigned)",
        all(grepl("^([+-][0-9]|0\\.0$)", vapply(paste0("p3-dlt-w", 1:6), val_of, ""))))
}
tex <- list.files("reports", pattern = "\\.tex$", full.names = TRUE)
nan <- tex[vapply(tex, function(f) any(grepl("NaN", readLines(f, encoding = "UTF-8"), fixed = TRUE)), logical(1))]
check(sprintf("no NaN in any reports/*.tex (%d files)", length(tex)), length(nan) == 0)
if (length(nan)) cat("  NaN in:", nan, "\n")
em <- readLines("reports/exclusion_macros.tex", encoding = "UTF-8")
et <- readLines("reports/exclusion_by_alpha_table.tex", encoding = "UTF-8")
check("exclusion: no key for the empty bin alpha > 0.9; Table S6 ends at 0.8-0.9",
      !any(grepl("csname excl@[a-z0-9]+-a9\\endcsname", em, fixed = FALSE)) &&
        sum(grepl("^\\s*\\$[0-9.]+\\$--\\$[0-9.]+\\$ &", et)) == 9 && any(grepl("$0.8$--$0.9$", et, fixed = TRUE)) &&
        !any(grepl("$0.9$--$1.0$", et, fixed = TRUE)))
syn <- data.frame(batch = rep(c("main", "w0"), each = 10), bin = rep(EXCLUSION_BINS, 2),
                  n = c(rep(10, 9), 0, rep(10, 8), 0, 0), excluded = 1, excluded_pct = 10, gap_pp = 0)
f <- tempfile(fileext = ".tex"); write_exclusion_table(syn, f); st <- readLines(f)
f2 <- tempfile(fileext = ".tex"); write_exclusion_macros(syn, NULL, NULL, f2); sm <- readLines(f2); unlink(c(f, f2))
check("write_exclusion_table() / _macros(): a bin empty everywhere is left out, empty in one batch shows --, no key",
      !any(grepl("$0.9$--$1.0$", st, fixed = TRUE)) && any(grepl("$0.8$--$0.9$ & 10.0 & --", st, fixed = TRUE)) &&
        !any(grepl("excl@main-a9", sm, fixed = TRUE)) && !any(grepl("excl@w0-a8", sm, fixed = TRUE)) &&
        any(grepl("excl@main-a8", sm, fixed = TRUE)))

done()
