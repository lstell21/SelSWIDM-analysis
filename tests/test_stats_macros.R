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
        all(STATS_SPEC$fmt %in% c("d0", "d1", "d2", "d3", "d4", "d5", "s1", "s2", "s3", "int", "p", "ppe", "text")) &&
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
check("one definition per key of STATS_SPEC, in its order", identical(keys, STATS_SPEC$key))
cache <- list()
expected <- vapply(seq_len(nrow(STATS_SPEC)), function(i) {
  tg <- STATS_SPEC$target[i]
  if (is.null(cache[[tg]])) cache[[tg]] <<- tar_read_raw(tg)
  v <- eval(parse(text = STATS_SPEC$expr[i]), envir = list2env(list(x = cache[[tg]]), parent = globalenv()))
  st_format(v, STATS_SPEC$fmt[i])
}, "")
bad <- which(vals != expected)
check(sprintf("every key equals its target's value (%d keys)", length(keys)), length(bad) == 0)
if (length(bad)) cat(sprintf("  %s: file %s, target %s\n", keys[bad], vals[bad], expected[bad]), sep = "")
mp <- read.csv("reports/stats_macros_map.csv", colClasses = "character", encoding = "UTF-8")
check("stats_macros_map.csv: same keys and values; target, place and old as in STATS_SPEC",
      identical(mp$key, keys) && identical(mp$value, vals) && identical(mp$target, STATS_SPEC$target) &&
        identical(mp$place, STATS_SPEC$place) && identical(mp$old, STATS_SPEC$old))

done()
