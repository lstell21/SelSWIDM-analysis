# Exploratory diagnostics R1-R7 (task A12L, 2 Nov 2026).
#
# Rules: selcor-handoff/exploratory_criteria.md (Claude Science, written 30 Oct
# before any exploratory run, approved by Leonard 30 Oct 19:41; R3 report only
# since 30 Oct; R1 amended 1 Nov 19:01: alpha ~ U[0, 0.9] for all final
# batches). Three arms, each run-batch.sh's --out unpacked under
# data/exploratory/<arm>/ (split/<shard>/..., batch-info.txt):
#   EX-A main design, EX-B omega = 0, EX-P paired (ep-structure both,
#   gamma ~ U[0.1, 0.2]).
# Design diagnostics only. Every statistic is pooled over s; not allowed: any
# statistic split by s, any outcome split by omega, any regression with an
# outcome. s is read only for ex_check_s() (about half 0 and half 1 per arm).
# Definitions as in the pipeline: excluded as disconnected when
# net.pathlength.pre.epidemic.av >= 100; take-off when more than TAKEOFF_PCT
# (10 %) of the agents were infected.

EXPLORATORY_ROOT <- "./data/exploratory/"
EXPLORATORY_ARMS <- c("EX-A", "EX-B", "EX-P")
EX_R1_MAX_PCT    <- 25    # R1: highest bin with at most 25 % excluded in every arm
EX_R2_MIN_PCT    <- 5     # R2: gamma_min = first band with at least 5 % take-off
EX_R1_AMENDED    <- 0.9   # Leonard, 1 Nov: alpha ~ U[0, 0.9] instead of R1 as written
EX_COLS <- c("nb.alpha", "nb.omega", "nb.gamma", "nb.selective", "net.pathlength.pre.epidemic.av",
             "net.degree.pre.epidemic.av", "net.clustering.pre.epidemic.av",
             "net.assortativity.risk.perception.pre.epidemic", "net.stable.pre",
             "net.dynamic.pct.rec", "paired.start.identical", "nb.N")


# data ----

# Files the exploratory targets depend on (path, size, time), checked on every
# tar_make() like design_manifest(); NULL entries while an arm is not unpacked.
exploratory_manifest <- function(root = EXPLORATORY_ROOT) {
  files <- list.files(root, recursive = TRUE, full.names = TRUE,
                      pattern = "^(simulation-summary\\.csv|config\\.properties|batch-info\\.txt)$")
  info <- file.info(files)
  data.frame(path = files, size = info$size, mtime = format(info$mtime, "%Y-%m-%d %H:%M:%OS3"),
             row.names = NULL, stringsAsFactors = FALSE)
}

# One arm with the pipeline's reader (nb.N from each shard's config.properties),
# only the columns the diagnostics use. `excluded` and `takeoff` as defined above.
read_exploratory <- function(arm, manifest, root = EXPLORATORY_ROOT) {
  split <- paste0(root, arm, "/split")
  if (!any(startsWith(manifest$path, split))) return(NULL)
  d <- read_and_merge_csvs("simulation-summary.csv", split)
  d <- d[, intersect(EX_COLS, names(d))]
  d$excluded <- d$net.pathlength.pre.epidemic.av >= 100
  d$takeoff  <- d$net.dynamic.pct.rec > TAKEOFF_PCT
  d$alpha_bin <- cut(d$nb.alpha, EXCLUSION_ALPHA_BREAKS, include.lowest = TRUE)
  d
}


# diagnostics ----
# Each returns rows of one long table: diagnostic, arm, key, value, n (the
# runs the value rests on, where it is a share or a mean).

ex_row <- function(diagnostic, arm, key, value, n = NA_real_) {
  data.frame(diagnostic = diagnostic, arm = arm, key = as.character(key), value = value, n = n)
}

# Check only: share of runs with s = 1 (selective) per arm.
ex_check_s <- function(arms) {
  do.call(rbind, lapply(names(arms), function(a) {
    s <- tolower(as.character(arms[[a]]$nb.selective)) %in% c("true", "selective")
    ex_row("check: share of runs with s = 1", a, "share", mean(s), length(s))
  }))
}

# R1: exclusion share (%) by alpha bin of width 0.1 (closed on the right,
# include.lowest), pooled over N and s, for each arm; alpha* = upper edge of
# the highest bin such that this bin and all bins below it have at most 25 %
# excluded in every arm.
ex_r1 <- function(arms) {
  tab <- do.call(rbind, lapply(names(arms), function(a) {
    d <- arms[[a]]
    do.call(rbind, lapply(levels(d$alpha_bin), function(b) {
      k <- d$alpha_bin == b
      ex_row("R1 exclusion % by alpha bin", a, b, 100 * mean(d$excluded[k]), sum(k))
    }))
  }))
  ok <- tapply(tab$value <= EX_R1_MAX_PCT, factor(tab$key, levels = unique(tab$key)), all)
  upper <- EXCLUSION_ALPHA_BREAKS[-1]
  last_ok <- if (ok[1]) max(which(cumprod(ok) == 1)) else 0
  alpha_star <- if (last_ok == 0) 0 else upper[last_ok]
  list(table = tab, alpha_star = alpha_star,
       outcome = if (alpha_star >= 0.9) "alpha stays U[0, 1]" else if (alpha_star >= 0.6)
         sprintf("all final batches use alpha ~ U[0, %.1f]", alpha_star) else "stop and discuss")
}

# R2: take-off share (%) by gamma band of width 0.05 (closed on the left), on
# the connected runs with alpha <= alpha_max, pooled over N and s: EX-A for the
# main design and the omega = 0 batch, the adapting arm of EX-P for the paired
# batch. gamma_min stays 0.1 if [0.10, 0.15) has at least 5 %, otherwise it is
# the lower edge of the first band that has.
ex_r2 <- function(arms, alpha_max) {
  one <- function(a, gmax, label) {
    d <- arms[[a]]
    d <- d[!d$excluded & d$nb.alpha <= alpha_max, ]
    lo <- round(seq(0.10, gmax - 0.05, 0.05), 2)
    tab <- do.call(rbind, lapply(lo, function(g) {
      k <- d$nb.gamma >= g & d$nb.gamma < g + 0.05
      ex_row(sprintf("R2 take-off %% by gamma band (alpha <= %.1f, connected%s)", alpha_max, label), a,
             sprintf("[%.2f, %.2f)", g, g + 0.05), 100 * mean(d$takeoff[k]), sum(k))
    }))
    first <- which(tab$value >= EX_R2_MIN_PCT)[1]
    list(table = tab, gamma_min = if (is.na(first)) NA_real_ else lo[first])
  }
  list(main = one("EX-A", 0.40, ""), paired = one("EX-P", 0.20, ", adapting"))
}

# R3 (report only): % of runs whose pre-outbreak dynamics were not stable when
# the burn-in cap was reached (net.stable.pre false), by N and arm.
ex_r3 <- function(arms) {
  do.call(rbind, lapply(names(arms), function(a) {
    d <- arms[[a]]
    if (!"net.stable.pre" %in% names(d)) return(ex_row("R3 burn-in: stability not recorded", a, "all", NA))
    st <- tolower(as.character(d$net.stable.pre)) == "true"
    do.call(rbind, lapply(sort(unique(d$nb.N)), function(N) {
      k <- d$nb.N == N
      ex_row("R3 % runs not stable at burn-in cap (report only)", a, N, 100 * mean(!st[k]), sum(k))
    }))
  }))
}

# R4: in EX-P both arms start from the identical network in every pair.
ex_r4 <- function(arms) {
  d <- arms[["EX-P"]]
  ok <- tolower(as.character(d$paired.start.identical)) == "true"
  ex_row("R4 paired start identical", "EX-P", "pairs", sum(ok), length(ok))
}

# R5 (report only): pre-outbreak structure, all runs: mean degree by N, mean
# clustering by alpha bin, risk-perception assortativity by omega band of 0.1
# (EX-B: omega = 0, one value); `old` = the manuscript's main design, the same
# statistics where the pipeline has them.
ex_r5 <- function(arms, old = NULL) {
  arms <- c(arms, if (!is.null(old)) list("old main design" = old))
  by <- function(d, g, x) tapply(d[[x]], g, mean, na.rm = TRUE)
  do.call(rbind, lapply(names(arms), function(a) {
    d <- arms[[a]]
    if (is.null(d$alpha_bin)) d$alpha_bin <- cut(d$nb.alpha, EXCLUSION_ALPHA_BREAKS, include.lowest = TRUE)
    deg <- by(d, d$nb.N, "net.degree.pre.epidemic.av")
    clu <- by(d, d$alpha_bin, "net.clustering.pre.epidemic.av")
    out <- rbind(ex_row("R5 mean pre-outbreak degree by N", a, names(deg), unname(deg), as.vector(table(d$nb.N))),
                 ex_row("R5 mean pre-outbreak clustering by alpha bin", a, names(clu), unname(clu),
                        as.vector(table(d$alpha_bin))))
    asr <- d$net.assortativity.risk.perception.pre.epidemic
    if (length(unique(d$nb.omega)) == 1) {
      out <- rbind(out, ex_row("R5 pre-outbreak risk-perception assortativity, omega = 0", a, "all",
                               mean(asr[is.finite(asr)]), sum(is.finite(asr))))
    } else {
      ob <- cut(d$nb.omega, EXCLUSION_ALPHA_BREAKS, include.lowest = TRUE)
      ok <- is.finite(asr)
      m <- tapply(asr[ok], ob[ok], mean)
      out <- rbind(out, ex_row("R5 pre-outbreak risk-perception assortativity by omega band", a, names(m),
                               unname(m), as.vector(table(ob[ok]))))
    }
    out
  }))
}

# R6 (report only): wall times, from the batch-info files where recorded.
# run-batch.sh writes the start and the end of the whole arm (all shards in
# parallel), not per run or per N: the arm's wall time and runs per hour of
# wall time are what the files give.
ex_r6 <- function(arms, root = EXPLORATORY_ROOT) {
  do.call(rbind, lapply(names(arms), function(a) {
    f <- paste0(root, a, "/batch-info.txt")
    if (!file.exists(f)) return(ex_row("R6 wall time not recorded", a, "batch-info.txt", NA))
    info <- readLines(f)
    field <- function(k) trimws(sub("^[^:]+: ", "", grep(paste0("^", k, " *:"), info, value = TRUE)[1]))
    t <- as.POSIXct(c(field("started"), field("finished")), format = "%Y-%m-%dT%H:%M:%S", tz = "UTC")
    if (anyNA(t)) return(ex_row("R6 wall time not recorded", a, "batch-info.txt", NA))
    h <- as.numeric(difftime(t[2], t[1], units = "hours"))
    rbind(ex_row("R6 wall time of the arm, hours (batch-info: started to finished)", a, "all shards", h,
                 nrow(arms[[a]])),
          ex_row("R6 shards (batch-info)", a, "shards", as.numeric(field("shards"))))
  }))
}

# R7 (report only): mean final size (%) and take-off share (%) by gamma band of
# width 0.1, pooled over s and omega, on the connected runs with alpha <=
# alpha_max (EX-A).
ex_r7 <- function(arms, alpha_max) {
  d <- arms[["EX-A"]]
  d <- d[!d$excluded & d$nb.alpha <= alpha_max, ]
  do.call(rbind, lapply(c(0.1, 0.2, 0.3), function(g) {
    k <- d$nb.gamma >= g & d$nb.gamma < g + 0.1
    key <- sprintf("[%.1f, %.1f)", g, g + 0.1)
    lab <- sprintf("(alpha <= %.1f, connected)", alpha_max)
    rbind(ex_row(paste("R7 mean final size % by gamma band", lab), "EX-A", key, mean(d$net.dynamic.pct.rec[k]), sum(k)),
          ex_row(paste("R7 take-off % by gamma band", lab), "EX-A", key, 100 * mean(d$takeoff[k]), sum(k)))
  }))
}


# all diagnostics and the rules ----

# `arms`: named list of read_exploratory() results (EX-A, EX-B, EX-P);
# `old`: the manuscript's main design, complete data (R5's comparison). The
# pipeline passes none since A27: its R5 rows are target exploratory_r5_old
# (ex_r5(list(), old)), scope "all", as that design is not in the data deposit.
# R2 and R7 on the alpha range R1 keeps as written and on the amended one.
exploratory_diagnostics <- function(arms, old = NULL) {
  if (any(vapply(arms[EXPLORATORY_ARMS], is.null, logical(1)))) return(NULL)
  r1 <- ex_r1(arms)
  ranges <- unique(c(written = r1$alpha_star, amended = EX_R1_AMENDED))
  r2 <- lapply(ranges, function(a) ex_r2(arms, a))
  r4 <- ex_r4(arms)
  table <- rbind(ex_check_s(arms), r1$table,
                 do.call(rbind, lapply(r2, function(x) rbind(x$main$table, x$paired$table))),
                 ex_r3(arms), r4, ex_r5(arms, old), ex_r6(arms),
                 do.call(rbind, lapply(ranges, function(a) ex_r7(arms, a))))
  rownames(table) <- NULL
  gmin <- function(i, which) r2[[i]][[which]]$gamma_min
  outcomes <- data.frame(
    rule = c("R1 (as written)", "R1 (amended 1 Nov)", rep("R2", 2 * length(ranges)), "R3", "R4"),
    outcome = c(
      sprintf("alpha* = %.1f: %s", r1$alpha_star, r1$outcome),
      sprintf("Leonard, 1 Nov: R1's 25 %% rule not applied; all final batches use alpha ~ U[0, %.1f]", EX_R1_AMENDED),
      unlist(lapply(seq_along(ranges), function(i) c(
        sprintf("main design and omega = 0 (EX-A, alpha <= %.1f): gamma_min %s", ranges[i],
                if (isTRUE(gmin(i, "main") == 0.1)) "stays 0.1" else sprintf("becomes %.2f", gmin(i, "main"))),
        sprintf("paired batch (EX-P adapting, alpha <= %.1f): gamma_min %s", ranges[i],
                if (isTRUE(gmin(i, "paired") == 0.1)) "stays 0.1" else sprintf("becomes %.2f", gmin(i, "paired")))))),
      "report only: zeta stays 10 (decided 30 Oct)",
      if (r4$value == r4$n) sprintf("passed: identical start in %d of %d pairs", r4$value, r4$n) else
        sprintf("FAILED: identical start in %d of %d pairs -- a code error, stop", r4$value, r4$n)))
  list(table = table, outcomes = outcomes, alpha_star = r1$alpha_star)
}

write_exploratory_csv <- function(ex, path = "reports/exploratory_diagnostics.csv") {
  if (is.null(ex)) return(NULL)
  write.csv(ex$table, path, row.names = FALSE)
  path
}

# One table per diagnostic, then each rule's outcome in one line.
write_exploratory_md <- function(ex, path = "reports/exploratory_diagnostics.md") {
  if (is.null(ex)) return(NULL)
  fmt <- function(x) ifelse(is.na(x), "", ifelse(abs(x - round(x)) < 1e-9 & abs(x) >= 1, as.character(round(x)),
                                                  sprintf("%.3g", x)))
  tabs <- lapply(split(ex$table, factor(ex$table$diagnostic, levels = unique(ex$table$diagnostic))), function(d) {
    c(paste("##", d$diagnostic[1]), "", "| arm | key | value | n |", "|---|---|---|---|",
      sprintf("| %s | %s | %s | %s |", d$arm, d$key, fmt(d$value), fmt(d$n)), "")
  })
  lines <- c("# Exploratory diagnostics (rules fixed 30 Oct 2026)", "",
             paste("Generated by target exploratory_md of SelSWIDM-analysis (R/09_exploratory.R). Do not edit: rerun the",
                   "pipeline. Written", format(Sys.Date()), "from data/exploratory/ (EX-A, EX-B, EX-P)."),
             "Rules: selcor-handoff/exploratory_criteria.md. Every statistic is pooled over s; s is read only for the",
             "check of its share. Exclusion: net.pathlength.pre.epidemic.av >= 100; take-off: more than 10 % infected.",
             "", unlist(tabs), "## Rule outcomes", "",
             sprintf("- **%s:** %s", ex$outcomes$rule, ex$outcomes$outcome))
  writeLines(lines, path, useBytes = TRUE)
  path
}


# macros and the R1 table for the supplement (A15, 2 Nov) ----

# Build commit, shards and reps per N of each arm, from its batch-info.txt.
exploratory_batch_info <- function(manifest, root = EXPLORATORY_ROOT) {
  do.call(rbind, lapply(EXPLORATORY_ARMS, function(a) {
    f <- paste0(root, a, "/batch-info.txt")
    if (!any(manifest$path == f)) return(NULL)
    info <- readLines(f)
    field <- function(k) trimws(sub("^[^:]+: ", "", grep(paste0("^", k, " *:"), info, value = TRUE)[1]))
    data.frame(arm = a, commit = field("git commit"), shards = as.integer(field("shards")),
               reps = as.integer(field("reps per N")))
  }))
}

# Key of each row of ex$table: <diagnostic>-<arm>-<item>.
#   diagnostic: the code in EX_MACRO_CODES, with le06 / le09 appended where the
#     row is restricted to alpha <= 0.6 / 0.9 (R2, R7);
#   arm: A, B, P (EX-A, EX-B, EX-P), old (the manuscript's main design, R5 only);
#   item: alpha bins a0 = [0, 0.1], a1 = (0.1, 0.2], ..., a9 = (0.9, 1] (R1,
#     R5 clustering); omega bands o0 ... o9, the same edges (R5 assortativity);
#     gamma bands g<lower edge x 100>, e.g. g10 = [0.10, 0.15) in R2 and
#     [0.1, 0.2) in R7; N as n80 ... n480 (R3, R5 degree); otherwise the CSV key
#     (share, pairs, all, shards; "all shards" becomes all).
EX_MACRO_CODES <- c("^check: share of runs with s = 1" = "sshare", "^R1 " = "r1", "^R2 " = "r2", "^R3 " = "r3",
                    "^R4 " = "r4", "^R5 mean pre-outbreak degree" = "r5deg",
                    "^R5 mean pre-outbreak clustering" = "r5clu",
                    "^R5 pre-outbreak risk-perception assortativity" = "r5asr", "^R6 wall time" = "r6hours",
                    "^R6 shards" = "r6shards", "^R7 mean final size" = "r7size", "^R7 take-off" = "r7takeoff")
EX_ARM_KEYS <- c("EX-A" = "A", "EX-B" = "B", "EX-P" = "P", "old main design" = "old")

ex_macro_code <- function(diagnostic) {
  code <- vapply(diagnostic, function(d) {
    hit <- names(EX_MACRO_CODES)[vapply(names(EX_MACRO_CODES), grepl, logical(1), x = d)]
    if (length(hit) != 1) stop("exploratory macros: no code for diagnostic '", d, "'", call. = FALSE)
    EX_MACRO_CODES[[hit]]
  }, "", USE.NAMES = FALSE)
  m <- regexpr("alpha <= [0-9.]+", diagnostic)
  le <- rep("", length(diagnostic))
  le[m > 0] <- sprintf("le%02d", round(10 * as.numeric(sub("alpha <= ", "", regmatches(diagnostic, m)))))
  paste0(code, le)
}

ex_macro_item <- function(code, key) {
  lower <- suppressWarnings(as.numeric(sub("^[[(]([0-9.]+), ?[0-9.]+[])]$", "\\1", key)))
  base <- sub("le[0-9]+$", "", code)
  ifelse(base %in% c("r1", "r5clu") & !is.na(lower), paste0("a", round(10 * lower)),
  ifelse(base == "r5asr" & !is.na(lower), paste0("o", round(10 * lower)),
  ifelse(base %in% c("r2", "r7size", "r7takeoff") & !is.na(lower), paste0("g", round(100 * lower)),
  ifelse(base %in% c("r3", "r5deg"), paste0("n", key),
  ifelse(key == "all shards", "all", gsub(" ", "", key))))))
}

# Shares in % with one decimal (the s share is a proportion, x 100), counts in
# \num{}, hours with one decimal, mean degree two decimals, clustering and
# assortativity three; a negative number in math mode ($-0.003$).
ex_num <- function(x, digits) {
  s <- sprintf(paste0("%.", digits, "f"), x)
  ifelse(startsWith(s, "-"), paste0("$", s, "$"), s)
}
ex_count <- function(x) sprintf("\\num{%d}", as.integer(round(x)))

ex_macro_value <- function(code, value) {
  base <- sub("le[0-9]+$", "", code)
  out <- character(length(value))
  for (i in seq_along(value)) {
    out[i] <- switch(base[i],
      sshare = ex_num(100 * value[i], 1),
      r1 = , r2 = , r3 = , r7size = , r7takeoff = , r6hours = ex_num(value[i], 1),
      r4 = , r6shards = ex_count(value[i]),
      r5deg = ex_num(value[i], 2),
      r5clu = , r5asr = ex_num(value[i], 3),
      stop("exploratory macros: no format for ", base[i], call. = FALSE))
  }
  out
}

# Wilson 95 % interval of x successes in n, in %.
wilson_pct <- function(x, n, z = qnorm(0.975)) {
  p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  100 * c(lo = centre - half, hi = centre + half)
}

# All keys with their values (named character vector), in the order of ex$table,
# then the n of each R1 bin, then the derived keys.
exploratory_macro_values <- function(ex, batch) {
  t <- ex$table
  code <- ex_macro_code(t$diagnostic)
  keys <- paste(code, EX_ARM_KEYS[t$arm], ex_macro_item(code, t$key), sep = "-")
  if (anyDuplicated(keys)) stop("exploratory macros: duplicate keys ", paste(keys[duplicated(keys)], collapse = ", "),
                                call. = FALSE)
  vals <- setNames(ex_macro_value(code, t$value), keys)
  r1 <- t[code == "r1", ]
  r1_items <- ex_macro_item("r1", r1$key)
  vals <- c(vals, setNames(ex_count(r1$n), paste("r1n", EX_ARM_KEYS[r1$arm], r1_items, sep = "-")))
  # derived
  runs <- t[code == "sshare", ]
  pairs <- t[code == "r4", ]
  vals <- c(vals,
            setNames(ex_count(runs$n), paste0("runs-", EX_ARM_KEYS[runs$arm])),
            "pairs-P" = ex_count(pairs$n),
            "runs-total" = ex_count(sum(runs$n)),
            "build" = paste(unique(substr(batch$commit, 1, 7)), collapse = ", "),
            "shards" = paste(ex_count(unique(batch$shards)), collapse = ", "),
            "alphastar" = ex_num(ex$alpha_star, 1))
  wil <- function(arm, item) {
    r <- r1[EX_ARM_KEYS[r1$arm] == arm & r1_items == item, ]
    wilson_pct(round(r$value * r$n / 100), r$n)
  }
  ci <- list("A-a6" = wil("A", "a6"), "A-a9" = wil("A", "a9"), "B-a9" = wil("B", "a9"), "P-a9" = wil("P", "a9"))
  vals <- c(vals,
            unlist(lapply(names(ci), function(k) setNames(ex_num(ci[[k]], 1), paste0("wilson-", k, "-", c("lo", "hi"))))),
            "wilson-a9-lo" = ex_num(min(sapply(ci[-1], `[`, "lo")), 1),
            "wilson-a9-hi" = ex_num(max(sapply(ci[-1], `[`, "hi")), 1))
  vals
}

# reports/exploratory_macros.tex in the style of exclusion_macros.tex: \expl{key}
# prints the value; an unknown key prints ??key?? and warns.
write_exploratory_macros <- function(ex, batch, path = "reports/exploratory_macros.tex") {
  if (is.null(ex)) return(NULL)
  vals <- exploratory_macro_values(ex, batch)
  lines <- c(
    "% Generated by target exploratory_macros of SelSWIDM-analysis (R/09_exploratory.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". Exploratory batch (arms EX-A main design, EX-B omega = 0, EX-P paired),",
           " the values of reports/exploratory_diagnostics.csv."),
    "% Keys <diagnostic>-<arm>-<item>, one per row of the CSV. diagnostic: sshare (share of runs with s = 1), r1, r2le06,",
    "% r2le09 (R2 on alpha <= 0.6 / 0.9), r3, r4, r5deg, r5clu, r5asr (R5 degree, clustering, assortativity), r6hours,",
    "% r6shards, r7sizele06, r7sizele09, r7takeoffle06, r7takeoffle09. arm: A, B, P (EX-A, EX-B, EX-P; R5 of the earlier",
    "% main design: exploratory_r5_old.csv, scope all). item: alpha bins a0 = [0, 0.1], a1 = (0.1, 0.2], ..., a9 = (0.9, 1]; omega",
    "% bands o0 ... o9 (same edges); gamma bands g<lower edge x 100> (g10 = [0.10, 0.15) in R2, [0.1, 0.2) in R7);",
    "% n80 ... n480 (N); share, pairs, all, shards.",
    "% Keys r1n-<arm>-<bin>: runs per R1 bin. Derived: runs-A, runs-B, runs-P, pairs-P (EX-P: one run per pair),",
    "% runs-total; build (commit), shards (batch-info.txt); alphastar (R1 as written); wilson-<arm>-<bin>-lo/-hi",
    "% (Wilson 95 % interval of the exclusion share, %), wilson-a9-lo / -hi (smallest lower, largest upper bound of a9).",
    "% Shares in % (one decimal, no % sign), counts in \\num{}, hours one decimal, mean degree two decimals,",
    "% clustering and assortativity three; negative numbers in math mode.",
    "% \\expl{key}: the value. An unknown key prints ??key?? and warns.",
    paste0("\\providecommand{\\expl}[1]{\\ifcsname expl@#1\\endcsname\\csname expl@#1\\endcsname",
           "\\else\\textbf{??#1??}\\PackageWarning{exploratory_macros}{Unknown exploratory key `#1'}\\fi}"),
    "",
    sprintf("\\expandafter\\def\\csname expl@%s\\endcsname{%s}", names(vals), vals))
  writeLines(lines, path, useBytes = TRUE)
  path
}

# reports/exploratory_r1_table.tex: R1, exclusion % and runs n per alpha bin
# and arm (n per cell), a booktabs tabular as exclusion_by_alpha_table.tex.
EX_TABLE_HEADS <- c("EX-A" = "\\textbf{EX-A}", "EX-B" = "\\textbf{EX-B}", "EX-P" = "\\textbf{EX-P}")

write_exploratory_r1_table <- function(ex, batch, path = "reports/exploratory_r1_table.tex") {
  if (is.null(ex)) return(NULL)
  t <- ex$table[ex_macro_code(ex$table$diagnostic) == "r1", ]
  rows <- vapply(seq_along(EXCLUSION_BINS), function(i) {
    cells <- vapply(EXPLORATORY_ARMS, function(a) {
      r <- t[t$arm == a, ][i, ]
      sprintf("%.1f & %d", r$value, as.integer(r$n))
    }, "")
    paste0(sprintf("$%.1f$--$%.1f$", EXCLUSION_ALPHA_BREAKS[i], EXCLUSION_ALPHA_BREAKS[i + 1]), " & ",
           paste(cells, collapse = " & "), " \\\\")
  }, "")
  lines <- c(
    "% Generated by target exploratory_r1_table of SelSWIDM-analysis (R/09_exploratory.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". Exploratory batch (build ", paste(unique(substr(batch$commit, 1, 7)),
           collapse = ", "), "), R1: share of networks excluded as disconnected, in %, one decimal, and n, the runs"),
    "% in the bin (n per cell), by alpha bin (first bin [0, 0.1], then (a, a + 0.1]).",
    "% EX-A: main design; EX-B: omega = 0; EX-P: paired (one run per pair). Needs booktabs.",
    "\\begin{tabular}{l rr rr rr}",
    "    \\toprule",
    paste0("    & ", paste(sprintf("\\multicolumn{2}{c}{%s}", EX_TABLE_HEADS[EXPLORATORY_ARMS]), collapse = " & "), " \\\\"),
    "    \\cmidrule(lr){2-3} \\cmidrule(lr){4-5} \\cmidrule(lr){6-7}",
    paste0("    \\textbf{Band of $\\alpha$} & ",
           paste(rep("\\multicolumn{1}{c}{\\%} & \\multicolumn{1}{c}{$n$}", length(EXPLORATORY_ARMS)), collapse = " & "),
           " \\\\"),
    "    \\midrule",
    paste0("    ", rows),
    "    \\bottomrule",
    "\\end{tabular}")
  writeLines(lines, path, useBytes = TRUE)
  path
}
