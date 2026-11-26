# Data checks, the burn-in descriptive and the precision of every reported
# interval (task A19, 5 Nov 2026: plan items 7 and 10 of the analysis plan for
# the final batches, sections A11 and "Batch sizes").
#
# data_checks: the checks of A11, run before any result is read; the target
#   stops the pipeline when one fails ("not run" where the data cannot speak):
#   1 run counts per batch and N against batch-info.txt;
#   2 drawn parameters uniform over their configured ranges (one-sample KS,
#     Holm over all batches and parameters);
#   3 s balanced (exact binomial against 0.5, Holm over the batches) and the
#     exclusion gap selective - random within the omega bands of the main
#     design (Newcombe 95 % interval must include 0; plan A1 (e));
#   4 paired batch: identical start networks, frozen networks unchanged (only
#     where the paired batch is passed: scope "all", A37);
#   5 tie-level batches: log completeness (check 2), agreement with the main
#     design (check 3, Holm);
#   6 no infection in a burn-in round, and every outbreak starts in the round
#     after the burn-in (zeta + 1; plan finding 20).
# burn_in_change: the mean change in degree, clustering and assortativity from
#   round 25 to round 30 of the burn-in, by N and alpha bin, pooled over s
#   (plan A11, C8; descriptive, no decision depends on it).
# precision: the half-width of every reported interval, by batch and band
#   (plan D6), with \halfw{key} macros and a supplement table.

DATA_CHECK_DESIGNS <- c(main = "main", w0 = "w0", paired = "p3", tie1 = "m1", tie2 = "m2")
UNIFORM_PARAMS     <- c("alpha", "omega", "gamma", "sigma", "d")
BURN_IN_CHECK_ROUNDS <- c(25, 30)


# data checks ----

check_row <- function(check, batch, status, detail) {
  data.frame(check = check, batch = batch, status = status, detail = detail)
}

# nb.* settings of a design, from the first config.properties under its split/
design_config <- function(design) {
  f <- list.files(DESIGNS[[design]]$split, pattern = "^config\\.properties$", recursive = TRUE, full.names = TRUE)
  if (length(f) == 0) return(NULL)
  l <- trimws(grep("^nb\\.", readLines(f[1]), value = TRUE))
  setNames(trimws(sub("^[^=]+=", "", l)), sub("=.*$", "", l))
}

# 1: runs per N against the batch-info files of the design (sum of "reps per
# N" over the files whose ngrid lists N). Slurm logs are not read here.
dc_run_counts <- function(batches) {
  do.call(rbind, lapply(names(batches), function(b) {
    d <- batches[[b]]
    files <- batch_info_files(DATA_CHECK_DESIGNS[[b]])
    obs <- table(d$nb.N)
    if (length(files) == 0) {
      return(check_row("1 run counts", b, "not run",
                       sprintf("no batch-info.txt for this batch (runs per N: %s)", paste(unique(as.vector(obs)), collapse = ", "))))
    }
    info <- lapply(files, read_batch_info)
    expected <- vapply(names(obs), function(N) sum(vapply(info, function(x) {
      if (!all(c("ngrid", "reps per N") %in% names(x))) return(NA_real_)
      grid <- trimws(strsplit(x[["ngrid"]], ",")[[1]])
      if (N %in% grid) as.numeric(x[["reps per N"]]) else 0
    }, numeric(1))), numeric(1))
    ok <- isTRUE(all(as.vector(obs) == expected))
    check_row("1 run counts", b, if (ok) "pass" else "FAIL",
              sprintf("runs per N %s; batch-info %s (%d file%s)", paste(as.vector(obs), collapse = "/"),
                      paste(expected, collapse = "/"), length(files), if (length(files) > 1) "s" else ""))
  }))
}

# 2: KS against U[min, max] of every parameter the config draws at random
dc_uniform <- function(batches) {
  tab <- do.call(rbind, lapply(names(batches), function(b) {
    s <- design_config(DATA_CHECK_DESIGNS[[b]])
    do.call(rbind, lapply(UNIFORM_PARAMS, function(p) {
      col <- paste0("nb.", p)
      if (is.null(s) || !isTRUE(unname(s[paste0(col, ".random")]) == "true") || !col %in% names(batches[[b]])) return(NULL)
      lo <- as.numeric(s[[paste0(col, ".random.min")]]); hi <- as.numeric(s[[paste0(col, ".random.max")]])
      t <- suppressWarnings(ks.test(batches[[b]][[col]], "punif", lo, hi))
      data.frame(batch = b, param = p, lo = lo, hi = hi, n = nrow(batches[[b]]), D = unname(t$statistic), p = t$p.value)
    }))
  }))
  tab$p_holm <- p.adjust(tab$p, "holm")
  rows <- do.call(rbind, lapply(names(batches), function(b) {
    x <- tab[tab$batch == b, ]
    check_row("2 uniform draws", b, if (all(x$p_holm >= 0.05)) "pass" else "FAIL",
              paste(sprintf("%s U[%g, %g] p %.3f (Holm %.3f)", x$param, x$lo, x$hi, x$p, x$p_holm), collapse = "; "))
  }))
  list(rows = rows, table = tab)
}

# 3: s share against 0.5 per batch (Holm), and the exclusion gap within the
# omega bands of the main design
dc_s_balance <- function(batches) {
  sb <- do.call(rbind, lapply(names(batches), function(b) {
    s <- tolower(as.character(batches[[b]]$nb.selective)) %in% c("true", "selective")
    data.frame(batch = b, share = mean(s), n = length(s), p = binom.test(sum(s), length(s))$p.value)
  }))
  sb$p_holm <- p.adjust(sb$p, "holm")
  rows <- do.call(rbind, lapply(seq_len(nrow(sb)), function(i)
    check_row("3 s balance", sb$batch[i], if (sb$p_holm[i] >= 0.05) "pass" else "FAIL",
              sprintf("s = 1 in %.1f %% of %d runs, p %.3f (Holm %.3f)", 100 * sb$share[i], sb$n[i], sb$p[i], sb$p_holm[i]))))
  d <- batches$main
  d$excluded <- d$net.pathlength.pre.epidemic.av >= 100
  sel <- tolower(as.character(d$nb.selective)) %in% c("true", "selective")
  gap <- do.call(rbind, lapply(seq_along(OMEGA_BANDS), function(i) {
    k <- d$nb.omega >= OMEGA_BANDS[[i]][1] & d$nb.omega < OMEGA_BANDS[[i]][2]
    nd <- newcombe_diff_pp(sum(d$excluded[k & sel]), sum(k & sel), sum(d$excluded[k & !sel]), sum(k & !sel))
    data.frame(band = OMEGA_BAND_LABELS[i], gap_pp = nd[["estimate"]], lo = nd[["lo"]], hi = nd[["hi"]])
  }))
  ok <- all(gap$lo <= 0 & gap$hi >= 0)
  rbind(rows, check_row("3 exclusion gap by s within omega bands", "main", if (ok) "pass" else "FAIL",
                        paste(sprintf("%s %+.2f [%.2f, %.2f] pp", gap$band, gap$gap_pp, gap$lo, gap$hi), collapse = "; ")))
}

# 4: check_paired_start() and check_static_frozen() stop on failure themselves;
# here they are recorded (NULL: the data cannot speak)
dc_paired <- function(start, frozen) {
  rbind(check_row("4 paired: identical start networks", "paired", if (is.null(start)) "not run" else "pass",
                  if (is.null(start)) "no paired.start.identical column (batch before the start-network fix)" else
                    sprintf("%d of %d pairs identical", start$identical, start$pairs)),
        check_row("4 paired: frozen network unchanged", "paired", if (is.null(frozen)) "not run" else "pass",
                  if (is.null(frozen)) "no round summaries" else
                    sprintf("%d runs; largest change in degree, clustering, assortativity %g, %g, %g", frozen$n_sims,
                            frozen$max_range_degree, frozen$max_range_clustering, frozen$max_range_assortativity)))
}

# 5: tie-level batches
dc_tie <- function(check2, check3) {
  rows <- do.call(rbind, lapply(names(check2), function(b) {
    x <- check2[[b]]
    if (is.null(x)) return(check_row("5 tie-level: logs complete", b, "not run", "no data"))
    check_row("5 tie-level: logs complete", b, if (x$all_ok) "pass" else "FAIL", sprintf("%d of %d runs", x$n_ok, x$n_runs))
  }))
  if (is.null(check3)) return(rbind(rows, check_row("5 tie-level: agreement with the main design", "tie1, tie2", "not run", "no data")))
  p <- c(check3$p_mean_holm, check3$p_takeoff_holm)
  rbind(rows, check_row("5 tie-level: agreement with the main design", "tie1, tie2", if (all(p >= 0.05)) "pass" else "FAIL",
                        sprintf("smallest Holm p %.3f (%d tests)", min(p), length(p))))
}

# 6: per run, no infected or recovered agent in a burn-in round, and the first
# active-epidemic round is the round after the burn-in; tie-level batches:
# transmissions after the burn-in (read_mechanism() stops otherwise)
dc_burn_in <- function(rs_list, mech) {
  rows <- do.call(rbind, lapply(names(rs_list), function(b) {
    rs <- rs_list[[b]]
    if (is.null(rs)) return(check_row("6 burn-in", b, "not run", "no round summaries"))
    pre <- rs$sim.stage == "pre-epidemic"
    infected <- sum(pre & (rs$net.pct.inf > 0 | rs$net.pct.rec > 0))
    zeta <- tapply(pre, rs$sim.cnt, sum)
    first <- tapply(rs$sim.round[rs$sim.stage == "active-epidemic"], rs$sim.cnt[rs$sim.stage == "active-epidemic"], min)
    ok <- infected == 0 && all(first == zeta[names(first)] + 1)
    check_row("6 burn-in", b, if (ok) "pass" else "FAIL",
              sprintf("burn-in %s rounds; first outbreak round %s in %d runs; %d burn-in rounds with infection",
                      paste(sort(unique(zeta)), collapse = "/"), paste(sort(unique(first)), collapse = "/"),
                      length(first), infected))
  }))
  rbind(rows, do.call(rbind, lapply(names(mech), function(b) {
    m <- mech[[b]]
    if (is.null(m)) return(check_row("6 burn-in", b, "not run", "no data"))
    check_row("6 burn-in", b, if (all(m$tx$sim.round > m$zeta)) "pass" else "FAIL",
              sprintf("burn-in %g (nb.zeta); first transmission in round %d", m$zeta, min(m$tx$sim.round)))
  })))
}

# All checks; stops the pipeline if one fails. `batches`: complete run tables
# (main, w0, paired) and the tie-level runs (tie1, tie2). Check 4 only with a
# paired batch (scope "all"; A37).
data_checks <- function(batches, rs_list, mech, paired_start = NULL, frozen = NULL, check2, check3) {
  batches <- Filter(Negate(is.null), batches)
  uni <- dc_uniform(batches)
  out <- rbind(dc_run_counts(batches), uni$rows, dc_s_balance(batches),
               if ("paired" %in% names(batches)) dc_paired(paired_start, frozen),
               dc_tie(check2, check3), dc_burn_in(rs_list, mech))
  rownames(out) <- NULL
  bad <- out[out$status == "FAIL", ]
  if (nrow(bad) > 0) {
    stop("data checks failed (plan A11; read no result before these are explained):\n",
         paste(sprintf("  %s, %s: %s", bad$check, bad$batch, bad$detail), collapse = "\n"), call. = FALSE)
  }
  out
}

write_data_checks <- function(tab, path = "reports/data_checks.csv") {
  write.csv(tab, path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}


# burn-in descriptive ----

# Per run, the value at round 30 minus the value at round 25 (both burn-in
# rounds), then the mean and its 95 % t interval by N and alpha bin (0.1 wide,
# closed on the right), pooled over s. Batches whose burn-in is shorter than
# 30 rounds give one row saying so.
burn_in_change <- function(rs_list, rounds = BURN_IN_CHECK_ROUNDS) {
  vars <- c(degree = "net.degree.av", clustering = "net.clustering.av", assortativity = "net.assortativity.risk.perception")
  do.call(rbind, lapply(names(rs_list), function(b) {
    rs <- rs_list[[b]]
    if (is.null(rs)) return(NULL)
    zeta <- tapply(rs$sim.stage == "pre-epidemic", rs$sim.cnt, sum)
    if (min(zeta) < max(rounds)) {
      return(data.frame(batch = b, N = NA, alpha_bin = NA, quantity = NA, runs = NA, mean_change = NA, lo = NA, hi = NA,
                        note = sprintf("not computable: burn-in of %s rounds, rounds %d-%d needed", paste(unique(zeta), collapse = "/"),
                                       rounds[1], rounds[2])))
    }
    x <- rs[rs$sim.stage == "pre-epidemic" & rs$sim.round %in% rounds, c("sim.cnt", "sim.round", "nb.N", "nb.alpha", vars)]
    a <- x[x$sim.round == rounds[1], ]; z <- x[x$sim.round == rounds[2], ][match(a$sim.cnt, x$sim.cnt[x$sim.round == rounds[2]]), ]
    bin <- cut(a$nb.alpha, EXCLUSION_ALPHA_BREAKS, include.lowest = TRUE)
    do.call(rbind, lapply(names(vars), function(q) {
      ch <- z[[vars[[q]]]] - a[[vars[[q]]]]
      do.call(rbind, lapply(split(seq_along(ch), list(a$nb.N, bin), drop = TRUE), function(k) {
        v <- ch[k][is.finite(ch[k])]
        ci <- if (length(v) > 1 && sd(v) > 0) t.test(v)$conf.int else c(NA, NA)
        data.frame(batch = b, N = a$nb.N[k[1]], alpha_bin = as.character(bin[k[1]]), quantity = q, runs = length(v),
                   mean_change = mean(v), lo = ci[1], hi = ci[2], note = "")
      }))
    }))
  }))
}

write_burn_in_change <- function(tab, path = "reports/burn_in_change.csv") {
  write.csv(tab, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  path
}


# precision ----

# Batch of each AME inventory row, by the target its coefficient comes from
PRECISION_BATCH <- c(gradient_main = "main", twopart_main = "main", test_c3 = "main", s_by_alpha = "main",
                     test_c3_main_reduced = "main", gradient_endpoint_w0 = "w0", test_c3_w0 = "w0", twopart_w0 = "w0",
                     placebo_p3 = "paired", omega_gradient_p3 = "paired")
# rows of the supplement table: the estimates the plan's batch-size argument uses
PRECISION_TABLE_ROWS <- c(   # LaTeX, as written into precision_table.tex; design names from DESIGN_NAMES_TEX (A32)
  "fs-pooled"     = paste0(cap1(DESIGN_NAMES_TEX[["main"]]), ", whole batch: effect on final size"),
  "fs-w1"         = paste0(cap1(DESIGN_NAMES_TEX[["main"]]), ", narrowest $\\omega$ band ($\\omega < 0.05$): final size"),
  "to-w1"         = paste0(cap1(DESIGN_NAMES_TEX[["main"]]), ", narrowest $\\omega$ band: take-off probability"),
  "fs-w4"         = paste0(cap1(DESIGN_NAMES_TEX[["main"]]), ", largest $\\omega$ band (0.35--0.65): final size"),
  "m2-main-om0"   = paste0(cap1(DESIGN_NAMES_TEX[["main"]]), ", Model~2 effect at $\\omega = 0$"),
  "fs-w0"         = paste0(cap1(DESIGN_NAMES_TEX[["w0"]]), ": final size"),
  "to-w0"         = paste0(cap1(DESIGN_NAMES_TEX[["w0"]]), ": take-off probability"),
  # A35: the paired batch (p3-delta, p3-w1) and the H3 test (h3-low) are no longer in the supplement (M115);
  # the precision target still computes them (precision.csv, precision_macros.tex)
  "h1-share"      = "Second tie-level batch (H1): share of early transmissions over new ties")
PRECISION_POWER_Z <- qnorm(0.975) + qnorm(0.8)   # 2.80: smallest effect detected with 80 % power at 5 %

precision_row <- function(key, batch, scope, quantity, unit, estimate, lo, hi, n, whole_batch, narrowest_band) {
  data.frame(key = key, batch = batch, scope = scope, quantity = quantity, unit = unit, estimate = estimate, lo = lo,
             hi = hi, half_width = (hi - lo) / 2, n = n, whole_batch = whole_batch, narrowest_band = narrowest_band)
}

# Half-width of every reported interval: the AMEs of the manuscript's
# statements (ame_pp_table), the paired batch's Welch interval, the omega = 0
# batch's unadjusted take-off difference (plan A5 (e)), Cohen's d of C1, H1
# (selective - random share of early transmissions over new ties, all runs)
# and H3 (criterion b). whole_batch: an effect of s averaged over all runs of a
# batch (pp); narrowest_band: the omega band < 0.05. se = half-width / 1.96;
# mde80 = 2.80 se.
precision_table <- function(ame_tab, paired, to_w0, c1, c1_w0, h1, h3) {
  a <- ame_tab[!duplicated(ame_tab$key), ]
  band <- vapply(seq_len(nrow(a)), function(i) {
    k <- a$key[i]
    if (grepl("-w[1-6]$", k)) return(OMEGA_BAND_LABELS[as.integer(sub(".*-w", "", k))])
    if (grepl("-a[1-5]$", k)) return(paste("alpha", ALPHA_BAND_LABELS[as.integer(sub(".*-a", "", k))]))
    a$conditioning[i]
  }, character(1))
  whole <- a$conditioning %in% c("averaged over all runs", "band AMEs weighted by their share of runs")
  rows <- list(precision_row(a$key, unname(PRECISION_BATCH[a$model_target]), band, paste0(a$statement, " (", a$outcome, ")"),
                             "pp", a$ame_pp, a$lo, a$hi, a$n, whole, grepl("-w1$", a$key)))
  if (!is.null(paired) && !is.null(paired$welch)) {
    w <- paired$welch
    rows <- c(rows, list(precision_row("p3-delta", "paired", "whole batch", "difference in mean Delta, selective - random (Welch)",
                                       "pp", w$delta_mean_diff, w$ci_lo, w$ci_hi, w$n_selective + w$n_random, TRUE, FALSE)))
  }
  if (!is.null(to_w0)) {
    rows <- c(rows, list(precision_row("to-w0-unadj", "w0", "whole batch",
                                       "take-off share, selective - random (unadjusted, Wald)", "pp", to_w0$diff_pp,
                                       to_w0$diff_lo_pp, to_w0$diff_hi_pp, sum(to_w0$table), TRUE, FALSE)))
  }
  cd <- list(main = c1, w0 = c1_w0)
  rows <- c(rows, lapply(names(Filter(Negate(is.null), cd)), function(b) {
    x <- cd[[b]]
    precision_row(paste0("c1-d-", b), b, "whole batch", "C1: Cohen's d of homophily at the end of the outbreak (Fisher z)",
                  "d", x$`effect size (cohen_d)`, x$cohen_d_ci[["lo"]], x$cohen_d_ci[["hi"]], NA_real_, FALSE, FALSE)
  }))
  if (!is.null(h1)) {
    r <- h1$results[h1$results$subset == "all" & h1$results$nb.selective == "selective - random" &
                      h1$results$statistic == "share_formed", ]
    rows <- c(rows, list(precision_row("h1-share", "tie2", "whole batch",
                                       "H1: share of early transmissions over new ties, selective - random", "pp",
                                       100 * r$estimate, 100 * r$lo, 100 * r$hi, h1$runs_connected, FALSE, FALSE)))
  }
  if (!is.null(h3)) {
    for (k in c("low", "high")) {
      x <- h3$criteria[[paste0("b_diff_vs_", k)]]
      rows <- c(rows, list(precision_row(paste0("h3-", k), "tie1", "alpha bins",
                                         paste0("H3: new-tie infections per run, peak bin - ", if (k == "low") H3_LOW_BIN else H3_HIGH_BIN),
                                         "infections per run", x[["diff"]], x[["lo"]], x[["hi"]], NA_real_, FALSE, FALSE)))
    }
  }
  out <- do.call(rbind, rows)
  out$se <- out$half_width / qnorm(0.975)
  out$mde80 <- PRECISION_POWER_Z * out$se
  rownames(out) <- NULL
  pp <- out$unit == "pp"
  list(rows = out,
       batch_max = out[pp & out$whole_batch, ][which.max(out$half_width[pp & out$whole_batch]), ],
       band_max  = out[pp & out$narrowest_band, ][which.max(out$half_width[pp & out$narrowest_band]), ])
}

write_precision_csv <- function(pr, path = "reports/precision.csv") {
  write.csv(pr$rows, path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}

precision_fmt <- function(x, unit) {
  ifelse(unit == "pp", sprintf("%.2f", x), ifelse(unit == "d", sprintf("%.3f", x), sprintf("%.1f", x)))
}

# reports/precision_macros.tex: \halfw{key} (not \prec, which LaTeX defines),
# the half-width of each interval; batch-max and band-max for the sentence of
# Section 4.3 (plan, E11).
write_precision_macros <- function(pr, path = "reports/precision_macros.tex") {
  r <- pr$rows
  vals <- c("batch-max" = precision_fmt(pr$batch_max$half_width, "pp"),
            "band-max" = precision_fmt(pr$band_max$half_width, "pp"),
            setNames(precision_fmt(r$half_width, r$unit), r$key))
  lines <- c(
    "% Generated by target precision_macros of SelSWIDM-analysis (R/13_checks_precision.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". Half-width of the 95 % interval of every reported estimate (reports/precision.csv)."),
    paste0("% Keys: the AME keys of reports/ame_pp.csv (pp, two decimals);",   # p3-delta: scope "all" only (A37)
           if ("p3-delta" %in% r$key) " p3-delta (paired batch, difference in mean Delta);"),
    "% to-w0-unadj (omega = 0 batch, unadjusted take-off difference); c1-d-main, c1-d-w0 (Cohen's d,",
    "% three decimals); h1-share (pp); h3-low, h3-high (infections per run, one decimal).",
    sprintf("%% batch-max: largest half-width of an effect of s on a whole batch, in pp (%s); band-max: largest in the",
            pr$batch_max$key),
    sprintf("%% narrowest omega band, < 0.05, in pp (%s).", pr$band_max$key),
    "% \\halfw{key}: the value. An unknown key prints ??key?? and warns.",
    paste0("\\providecommand{\\halfw}[1]{\\ifcsname halfw@#1\\endcsname\\csname halfw@#1\\endcsname",
           "\\else\\textbf{??#1??}\\PackageWarning{precision_macros}{Unknown precision key `#1'}\\fi}"),
    "",
    sprintf("\\expandafter\\def\\csname halfw@%s\\endcsname{%s}", names(vals), vals))
  writeLines(lines, path, useBytes = TRUE)
  path
}

# reports/precision_table.tex: booktabs tabular for the supplement (\input
# inside a table environment): the estimates of the batch-size argument with
# n, the half-width of the 95 % interval and the smallest effect a batch of
# this size detects with 80 % power at the 5 % level (2.80 standard errors).
write_precision_table <- function(pr, path = "reports/precision_table.tex") {
  r <- pr$rows[match(names(PRECISION_TABLE_ROWS), pr$rows$key), ]
  r <- r[!is.na(r$key), ]
  label <- PRECISION_TABLE_ROWS[r$key]
  # wraps within the manuscript's text width (137.1 mm); the units in the header
  lines <- c(
    "% Generated by target precision_table of SelSWIDM-analysis (R/13_checks_precision.R). Do not edit: rerun the pipeline.",
    "% Columns: n, half-width of the 95 % interval, smallest effect detected with 80 % power at the 5 % level",
    "% (2.80 standard errors); in pp.",
    "\\begin{tabular}{p{6.4cm} r r r}",
    "    \\toprule",
    "    & & \\multicolumn{2}{c}{pp} \\\\",
    "    \\cmidrule(l){3-4}",
    "    Estimate & $n$ & $\\pm$\\,95\\,\\% CI & 80\\,\\% power \\\\",
    "    \\midrule",
    sprintf("    %s & %s & %s & %s \\\\", label, ifelse(is.na(r$n), "", sprintf("\\num{%d}", as.integer(r$n))),
            precision_fmt(r$half_width, r$unit), precision_fmt(r$mde80, r$unit)),
    "    \\bottomrule",
    "\\end{tabular}")
  writeLines(lines, path, useBytes = TRUE)
  path
}
