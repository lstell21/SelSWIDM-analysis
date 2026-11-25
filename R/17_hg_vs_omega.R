# Within-omega check of homophily (A32, 25 Nov 2026; A1 of Claude Science's
# a_results_2026-11-25.md, ported from its a1_hg_vs_omega.py).
#
# In the design with initial homophily, omega sets both the homophily the network
# forms before the outbreak (H_G at the outbreak's start) and the gap in
# behaviour between the conditions (1 - omega). H_G still varies at fixed omega,
# so a pooled model with both interactions (s x omega, s x H_G) and models
# within omega bins of width 0.1 (H_G and omega centred within each bin) separate
# the two roles. As the reference: the analysed runs of the main design (path
# length < 100); quasi-binomial for final size and for size given take-off,
# logit for take-off (> 10 %); controls N, d, gamma, sigma, alpha + alpha^2,
# gamma x d, gamma x alpha, every predictor centred on all runs.

HGW_CONTROLS <- "N + d + gamma + sigma + alpha + I(alpha^2) + gamma:d + gamma:alpha"
HGW_OUTCOMES <- c("final size", "take-off", "size given take-off")
HGW_BIN_WIDTH <- 0.1
HGW_MIN_RUNS <- 2000

# The analysed runs with the reference's short names; predictors centred on all
# runs, the raw values kept as <name>_raw.
hgw_data <- function(data) {
  d <- data.frame(N = data$nb.N, s = as.integer(data$nb.isselective), omega = data$nb.omega, alpha = data$nb.alpha,
                  gamma = data$nb.gamma, sigma = data$nb.sigma, d = data$nb.d, hg = data[[HG_VAR]],
                  size = data$net.dynamic.pct.rec)
  d$y <- d$size / 100
  d$takeoff <- as.integer(d$size > TAKEOFF_PCT)
  for (v in c("N", "d", "gamma", "sigma", "alpha", "omega", "hg")) {
    d[[paste0(v, "_raw")]] <- d[[v]]
    d[[v]] <- d[[v]] - mean(d[[v]])
  }
  d
}

# One outcome's model: `rhs` holds the terms with s, the controls are added.
hgw_fit <- function(outcome, rhs, data) {
  sub <- if (outcome == "size given take-off") data[data$takeoff == 1, ] else data
  f <- as.formula(paste(if (outcome == "take-off") "takeoff" else "y", "~", rhs, "+", HGW_CONTROLS))
  glm(f, family = if (outcome == "take-off") binomial else quasibinomial, data = sub)
}

hgw_coef <- function(fit, term) {
  co <- summary(fit)$coefficients
  data.frame(b = co[term, 1], se = co[term, 2], p = co[term, 4], n = nrow(fit$model))
}

# Pooled: s x omega and s x H_G in one model per outcome; r = correlation of
# omega and H_G over the runs.
hgw_pooled <- function(data) {
  d <- hgw_data(data)
  out <- do.call(rbind, lapply(HGW_OUTCOMES, function(o) {
    fit <- hgw_fit(o, "s * (omega + hg)", d)
    rbind(cbind(outcome = o, term = "s:omega", hgw_coef(fit, "s:omega")),
          cbind(outcome = o, term = "s:hg", hgw_coef(fit, "s:hg")))
  }))
  out$r_omega_hg <- cor(d$omega_raw, d$hg_raw)
  out
}

# Within omega bins [lo, hi) of width 0.1 (the last includes omega = 1): s x H_G
# with H_G and omega centred within the bin; sd_hg = SD of H_G in the bin.
hgw_bins <- function(data, width = HGW_BIN_WIDTH) {
  d <- hgw_data(data)
  edges <- round(seq(0, 1, by = width), 3)
  do.call(rbind, lapply(seq_len(length(edges) - 1), function(k) {
    lo <- edges[k]
    hi <- edges[k + 1]
    b <- d[d$omega_raw >= lo & d$omega_raw < hi + (if (hi >= 1) 1e-9 else 0), ]
    if (nrow(b) < HGW_MIN_RUNS) return(NULL)
    b$hg <- b$hg_raw - mean(b$hg_raw)
    b$om_in <- b$omega_raw - mean(b$omega_raw)
    do.call(rbind, lapply(HGW_OUTCOMES, function(o)
      cbind(omega_bin = sprintf("%.1f–%.1f", lo, hi), outcome = o,
            hgw_coef(hgw_fit(o, "s * (hg + om_in)", b), "s:hg"), sd_hg = sd(b$hg_raw))))
  }))
}

# reports/hg_vs_omega.csv: the pooled interactions, then the bins.
write_hgw_csv <- function(pooled, bins, path = "reports/hg_vs_omega.csv") {
  out <- rbind(data.frame(scope = "pooled", outcome = pooled$outcome, term = pooled$term, b = pooled$b, se = pooled$se,
                          p = pooled$p, sd_hg = NA, n = pooled$n),
               data.frame(scope = paste("omega", bins$omega_bin), outcome = bins$outcome, term = "s:hg", b = bins$b,
                          se = bins$se, p = bins$p, sd_hg = bins$sd_hg, n = bins$n))
  out[c("b", "se", "sd_hg")] <- lapply(out[c("b", "se", "sd_hg")], round, 4)
  out$p <- signif(out$p, 4)
  write.csv(out, path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}

# Rows of tab:hg-vs-omega (supplement; the manuscript keeps header, caption and
# notes): six columns. First the pooled model (outcome, s x omega and SE,
# s x H_G and SE, runs), then the bins of omega (bin, SD of H_G, s x H_G and SE
# for final size and for take-off). Each block opens with its own head row.
HGW_OUTCOME_TEX <- c("final size" = "Final size", "take-off" = "Take-off probability",
                     "size given take-off" = "Final size given take-off")
write_hgw_table <- function(pooled, bins, path = "reports/hg_vs_omega_table.tex") {
  pr <- function(o, t, w) pooled[[w]][pooled$outcome == o & pooled$term == t]
  pooled_rows <- vapply(HGW_OUTCOMES, function(o)
    sprintf("%s & %s & %s & %s & %s & %s \\\\", HGW_OUTCOME_TEX[[o]], fmt_fixed(pr(o, "s:omega", "b"), 3),
            fmt_fixed(pr(o, "s:omega", "se"), 3), fmt_fixed(pr(o, "s:hg", "b"), 3), fmt_fixed(pr(o, "s:hg", "se"), 3),
            fmt_count(pr(o, "s:hg", "n"))), "")
  bin_ids <- unique(bins$omega_bin)
  br <- function(bin, o, w) bins[[w]][bins$omega_bin == bin & bins$outcome == o]
  bin_rows <- vapply(bin_ids, function(bin) {
    ends <- strsplit(bin, "–", fixed = TRUE)[[1]]
    sprintf("$%s$--$%s$ & %s & %s & %s & %s & %s \\\\", ends[1], ends[2], fmt_fixed(br(bin, "final size", "sd_hg"), 3),
            fmt_fixed(br(bin, "final size", "b"), 3), fmt_fixed(br(bin, "final size", "se"), 3),
            fmt_fixed(br(bin, "take-off", "b"), 3), fmt_fixed(br(bin, "take-off", "se"), 3))
  }, "")
  write_table_lines(c(
    table_lines_header("hg_vs_omega_table",
                       "Rows of tab:hg-vs-omega (six columns): the pooled model, then the omega bins (log-odds)."),
    paste0("    ", c(
      "\\multicolumn{6}{l}{\\textit{Pooled model with both interactions}} \\\\",
      " & $s \\times \\omega$ & SE & $s \\times H_G$ & SE & Runs \\\\",
      unname(pooled_rows),
      "\\midrule",
      "\\multicolumn{6}{l}{\\textit{Within bins of $\\omega$: $s \\times H_G$, with $H_G$ and $\\omega$ centred in each bin}} \\\\",
      "$\\omega$ & SD of $H_G$ & Final size & SE & Take-off & SE \\\\",
      unname(bin_rows)))), path)
}

# stats_macros.tex helpers (STATS_SPEC): one coefficient; the bins with a
# negative s x H_G for final size ("10 of 10") and, of these, how many have p < .05.
hgw_of <- function(pooled, outcome, term, what = "b") pooled[[what]][pooled$outcome == outcome & pooled$term == term]
hgw_neg <- function(bins) {
  fs <- bins[bins$outcome == "final size", ]
  sprintf("%d of %d", sum(fs$b < 0), nrow(fs))
}
hgw_sig <- function(bins) {
  fs <- bins[bins$outcome == "final size", ]
  sum(fs$b < 0 & fs$p < 0.05)
}
lv_of <- function(levels, bin, condition) levels$level[levels$bin == bin & levels$condition == condition]
