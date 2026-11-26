# Statistics in the text as pipeline macros (A22, 10 Nov 2026).
#
# The result statistics that the manuscript typed by hand in its text
# (60_results.tex, 50_analysis.tex and the text of APP_B_additional-results.tex;
# the five supplement tables are written by R/14_tables.R) come from here:
# reports/stats_macros.tex defines \stat{key}, one key per statistic, and
# reports/stats_macros_map.csv records key, value, target, manuscript place and
# the value typed there before. Values are read from the targets that hold them
# (STATS_SPEC: target and extraction); the few statistics that no target held
# get a small target below. Nothing here refits a model of an existing target.
#
# Key scheme: <place>-<quantity>[-<part>], e.g. c1-main-sel-m (C1, main design,
# selective, mean), m2-main-sxw-b (Model 2, main design, s x omega, b),
# to-w0-diff-lo (take-off, omega = 0, difference, lower 95 % bound).
# Formats: numbers for math mode ("-" is the minus), fixed decimals as typed,
# thousands with {,}; p keys carry their relation ("< .001" or "= .214", three
# decimals), so the text writes $p \stat{key}$; *-ppe keys are in the style of
# \ppe ("$+1.2$~pp [$0.6$, $1.8$]", text mode); text keys are words.


# small targets: statistics no target held before ----

# Model 2's predicted outbreak size over alpha at a grid of gamma, all other
# predictors at their means, as in Figure 3 (ggpredict(), every observed alpha).
# Per gamma: alpha of the maximum, and whether the curve peaks inside the range
# (interior) or declines from the smallest alpha on (declines).
alpha_peaks <- function(model, gammas = seq(0.1, 0.4, 0.025)) {
  pd <- as.data.frame(ggpredict(model, terms = c("nb.alpha [all]",
                                                 paste0("nb.gamma [", paste(gammas, collapse = ","), "]"))))
  out <- do.call(rbind, lapply(split(pd, pd$group), function(g) {
    g <- g[order(g$x), ]
    i <- which.max(g$predicted)
    data.frame(gamma = as.numeric(as.character(g$group[1])), alpha_peak = g$x[i], size_peak = g$predicted[i],
               interior = i > 1 && i < nrow(g), declines = i == 1)
  }))
  rownames(out) <- NULL
  out[order(out$gamma), ]
}

# The largest gamma with an interior peak, and the smallest gamma from which the
# curve declines from the smallest alpha on at every larger gamma of the grid.
peak_last_gamma <- function(peaks) max(peaks$gamma[peaks$interior])
decline_from_gamma <- function(peaks) {
  ok <- rev(cumprod(rev(peaks$declines))) == 1
  if (!any(ok)) NA_real_ else min(peaks$gamma[ok])
}

# Pseudo R2 of Model 2 with alpha linear and no interactions with s
# (S_ALPHA_LINEAR_TERMS), of Model 2 without its s interactions, and of Model 2.
r2_variants <- function(data, model2_r2) {
  dc <- center_predictors(data)
  dev0 <- deviance(fit_null(dc))
  r2 <- function(terms) 1 - deviance(fit_quasi(terms, dc)) / dev0
  no_s <- MAIN_TERMS[!startsWith(MAIN_TERMS, "nb.isselective:")]
  data.frame(linear_alpha_no_s = r2(S_ALPHA_LINEAR_TERMS), model2_no_s = r2(no_s), model2 = model2_r2,
             s_gain = model2_r2 - r2(no_s))
}

# Pre-outbreak homophily (assortativity of risk perception at onset), mean with
# its 95 % t interval, pooled and by condition.
pre_homophily_summary <- function(data) {
  one <- function(x, subset) {
    x <- x[is.finite(x)]
    se <- sd(x) / sqrt(length(x))
    data.frame(subset = subset, mean = mean(x), lo = mean(x) - qt(0.975, length(x) - 1) * se,
               hi = mean(x) + qt(0.975, length(x) - 1) * se, n = length(x))
  }
  x <- data$net.assortativity.risk.perception.pre.epidemic
  rbind(one(x, "all"), one(x[data$nb.isselective == 0], "random"), one(x[data$nb.isselective == 1], "selective"))
}

# Pre-outbreak homophily, both conditions pooled, mean by network size (A23).
pre_homophily_by_n <- function(data) {
  x <- data$net.assortativity.risk.perception.pre.epidemic
  ok <- is.finite(x)
  out <- aggregate(list(mean = x[ok]), list(N = data$nb.N[ok]), mean)
  out$n <- as.vector(table(data$nb.N[ok])[as.character(out$N)])
  out
}

# Selective - random difference in pre-outbreak homophily, Welch interval.
pre_homophily_difference <- function(data) {
  x <- data$net.assortativity.risk.perception.pre.epidemic
  ok <- is.finite(x)
  tt <- t.test(x[ok & data$nb.isselective == 1], x[ok & data$nb.isselective == 0], var.equal = FALSE)
  data.frame(diff = unname(tt$estimate[1] - tt$estimate[2]), lo = tt$conf.int[1], hi = tt$conf.int[2], p = tt$p.value)
}

# Final size (%) pooled over conditions, by design: mean and median.
final_size_by_design <- function(main, w0) {
  rbind(data.frame(design = "main", mean = mean(main$net.dynamic.pct.rec), median = median(main$net.dynamic.pct.rec),
                   n = nrow(main)),
        data.frame(design = "omega0", mean = mean(w0$net.dynamic.pct.rec), median = median(w0$net.dynamic.pct.rec),
                   n = nrow(w0)))
}

# Effect of s in pp in Model 2 at the lowest and the highest d of the design
# (0 and 1), averaged over all runs, as the other ame_s() statements.
ame_d_ends <- function(test_c3, test_c3_w0) {
  m2 <- test_c3$models$model7; w2 <- test_c3_w0$models$model2
  ame_rows(
    ame_row("main", "Model 2, d = 0", "final", "d = 0; averaged over all runs", ame_s(m2, set = list(nb.d = 0))),
    ame_row("main", "Model 2, d = 1", "final", "d = 1; averaged over all runs", ame_s(m2, set = list(nb.d = 1))),
    ame_row("omega0", "Model 2, d = 0", "final", "d = 0; averaged over all runs", ame_s(w2, set = list(nb.d = 0))),
    ame_row("omega0", "Model 2, d = 1", "final", "d = 1; averaged over all runs", ame_s(w2, set = list(nb.d = 1))))
}

# Ties dissolved and formed per agent during the outbreak (as tie_turnover()),
# by condition, and the selective - random difference with its Welch interval.
turnover_difference <- function(data, design) {
  d <- data %>% mutate(dissolved = net.dynamic.ties.broken.active.epidemic / nb.N,
                       formed = net.dynamic.ties.out.accepted.epidemic / nb.N)
  do.call(rbind, lapply(c("dissolved", "formed"), function(v) {
    sel <- d[[v]][d$nb.isselective == 1]; rand <- d[[v]][d$nb.isselective == 0]
    tt <- t.test(sel, rand, var.equal = FALSE)
    data.frame(design = design, quantity = v, selective = mean(sel), random = mean(rand),
               diff = mean(sel) - mean(rand), lo = tt$conf.int[1], hi = tt$conf.int[2], p = tt$p.value)
  }))
}

# The largest change from round 25 to round 30 per quantity (burn_in_change()),
# over all batches and in the main design, with its cell.
burn_in_max <- function(burn) {
  b <- burn[!is.na(burn$mean_change), ]
  pick <- function(d) d[which.max(abs(d$mean_change)), ]
  do.call(rbind, lapply(unique(b$quantity), function(q) {
    rbind(cbind(scope = "all", pick(b[b$quantity == q, ])),
          cbind(scope = "main", pick(b[b$quantity == q & b$batch == "main", ])))
  }))
}


# formats ----

st_fixed <- function(x, d) fmt_fixed(x, d)
st_signed <- function(x, d) { s <- fmt_fixed(x, d); ifelse(startsWith(s, "-") | as.numeric(s) == 0, s, paste0("+", s)) }
st_int <- function(x) formatC(round(x), format = "d", big.mark = "{,}")
st_p <- function(p) ifelse(p < 0.001, "< .001", paste0("= ", sub("^0", "", formatC(p, format = "f", digits = 3))))
st_ppe <- function(v) sprintf("$%s$~pp [$%s$, $%s$]", fmt_pp(v[1], sign = TRUE), fmt_pp(v[2]), fmt_pp(v[3]))
# the same with two decimals, where one decimal would put a bound on 0 (A24: -0.045 printed as 0.0)
st_ppe2 <- function(v) sprintf("$%s$~pp [$%s$, $%s$]", st_signed(v[1], 2), st_fixed(v[2], 2), st_fixed(v[3], 2))

ALPHA_BIN_TEX <- function(bin) {
  lo <- sub("^[\\[(]([0-9.]+),.*$", "\\1", bin); hi <- sub("^.*,([0-9.]+)\\]$", "\\1", bin)
  if (startsWith(bin, "[")) sprintf("$%s \\leq \\alpha \\leq %s$", lo, hi) else sprintf("$%s < \\alpha \\leq %s$", lo, hi)
}
BATCH_TEX <- c(main = paste("design", DESIGN_NAMES_TEX[["main"]]), w0 = paste("design", DESIGN_NAMES_TEX[["w0"]]),
               paired = "paired batch")   # design names from TERM_INIT (A32)

st_format <- function(value, fmt) {
  switch(fmt,
         d0 = st_fixed(value, 0), d1 = st_fixed(value, 1), d2 = st_fixed(value, 2), d3 = st_fixed(value, 3),
         d4 = st_fixed(value, 4), d5 = st_fixed(value, 5),
         s1 = st_signed(value, 1), s2 = st_signed(value, 2), s3 = st_signed(value, 3),
         int = st_int(value), p = st_p(value), ppe = st_ppe(value), ppe2 = st_ppe2(value), text = as.character(value),
         stop("st_format: unknown format ", fmt, call. = FALSE))
}


# helpers for the extractions ----

cf <- function(tm, term, what = "estimate") {
  v <- tm$coefficients[[what]][tm$coefficients$term == term]
  if (length(v) != 1) stop("no coefficient ", term, call. = FALSE)
  v
}
band_of <- function(bands, label, what) bands[[what]][bands$band == label]
h1_of <- function(h1, subset, cond, stat, what = "estimate") {
  r <- h1$results
  r[[what]][r$subset == subset & r$nb.selective == cond & r$statistic == stat]
}
h1_tmn <- function(h1, stat, what = "estimate") h1$takeoff_minus_no_takeoff[[what]][h1$takeoff_minus_no_takeoff$statistic == stat]
desc_of <- function(ds, var, what) ds[[what]][ds$var == var]
tos_of <- function(t, pct) t$ame_pp[t$design == "omega0" & t$part == "conditional" & t$takeoff_pct == pct]
bins_p3 <- function(ab, gamma_band, bin, arm) ab$difference[[arm]][ab$difference$gamma_band == gamma_band & ab$difference$ab == bin]
frozen_pooled <- function(bc, what) sum(bc[[what]] * bc$n) / sum(bc$n)
check3_max <- function(c3) c3[which.max(abs(c3$mean_diff)), ]
# verdict of a prediction: the 95 % interval of the difference lies on the predicted side of 0
verdict <- function(lo, hi, sign) if ((sign > 0 && lo > 0) || (sign < 0 && hi < 0)) "holds" else "does not hold"
burn_of <- function(bm, scope, q, what) bm[[what]][bm$scope == scope & bm$quantity == q]


# the statistics ----

# One row per key: target (name in the list passed to stats_table()), expr
# (evaluated with x = that target's value), fmt, place (file:line in the
# manuscript at a1d658e, "new" for statistics the final text needs that are
# not typed yet) and old (as typed there).
STATS_SPEC <- read.csv(text = '
key|target|expr|fmt|place|old
c1-main-sel-m|test_c1|x$desc_group1$mean|d2|60_results.tex:8|0.81
c1-main-sel-sd|test_c1|x$desc_group1$sd|d2|60_results.tex:8|0.24
c1-main-sel-mdn|test_c1|x$desc_group1$median|d2|60_results.tex:8|0.92
c1-main-rand-m|test_c1|x$desc_group2$mean|d2|60_results.tex:8|0.62
c1-main-rand-sd|test_c1|x$desc_group2$sd|d2|60_results.tex:8|0.34
c1-main-rand-mdn|test_c1|x$desc_group2$median|d2|60_results.tex:8|0.73
c1-main-df|test_c1|unname(x$df)|int|60_results.tex:8|47{,}339
c1-main-t|test_c1|unname(x$t)|d2|60_results.tex:8|71.57
c1-main-p|test_c1|x$`p-value`|p|60_results.tex:8|< .001
c1-main-d|test_c1|x$`effect size (cohen_d)`|d2|60_results.tex:9; 60_results.tex:152|0.66
c1-main-d-lo|test_c1|x$cohen_d_ci[["lo"]]|d2|60_results.tex:9|0.64
c1-main-d-hi|test_c1|x$cohen_d_ci[["hi"]]|d2|60_results.tex:9|0.67
c1-main-sel-iqr|test_c1|x$desc_group1$iqr|d2|60_results.tex:25|0.26
c1-main-rand-iqr|test_c1|x$desc_group2$iqr|d2|60_results.tex:25|0.65
c2-main-sel-mdn|test_c2|x$desc_group1$median|d2|60_results.tex:31|53.50
c2-main-rand-mdn|test_c2|x$desc_group2$median|d2|60_results.tex:31|56.00
c2-main-u|test_c2|unname(x$U)|int|60_results.tex:31|278{,}041{,}614
c2-main-z|test_c2|x$Z|d2|60_results.tex:31|-3.66
c2-main-p|test_c2|x$`p-value`|p|60_results.tex:31|< .001
c2-main-r|test_c2|x$`effect size (r)`|d2|60_results.tex:32|-0.02
m2-main-sxw-b|test_c3|cf(x$table_model2, "nb.isselective:nb.omega")|d3|60_results.tex:79|-0.482
m2-main-sxw-se|test_c3|cf(x$table_model2, "nb.isselective:nb.omega", "se")|d3|new|
m2-main-sxw-p|test_c3|cf(x$table_model2, "nb.isselective:nb.omega", "p")|p|new|
m2-main-sxa-b|test_c3|cf(x$table_model2, "nb.isselective:nb.alpha")|d3|60_results.tex:84|-0.318
m2-main-sxa-se|test_c3|cf(x$table_model2, "nb.isselective:nb.alpha", "se")|d3|new|
m2-main-sxa-p|test_c3|cf(x$table_model2, "nb.isselective:nb.alpha", "p")|p|new|
main-restricted-sxa-b|s_alpha_below_cut|x$estimate|d3|60_results.tex:90|-0.870
main-restricted-sxa-se|s_alpha_below_cut|x$se|d3|new|
main-restricted-sxa-p|s_alpha_below_cut|x$p|p|new|
m2-main-sxn-b|test_c3|cf(x$table_model2, "nb.isselective:nb.N")|d4|60_results.tex:93|-0.0005
m2-main-sxn-se|test_c3|cf(x$table_model2, "nb.isselective:nb.N", "se")|d4|new|
m2-main-sxn-p|test_c3|cf(x$table_model2, "nb.isselective:nb.N", "p")|p|new|
m2-main-sxd-b|test_c3|cf(x$table_model2, "nb.isselective:nb.d")|d3|new|
m2-main-sxd-se|test_c3|cf(x$table_model2, "nb.isselective:nb.d", "se")|d3|new|
m2-main-sxd-p|test_c3|cf(x$table_model2, "nb.isselective:nb.d", "p")|p|new|
m2-main-d-b|test_c3|cf(x$table_model2, "nb.d")|d3|60_results.tex:101|-4.489
peak-main-alpha-g010|alpha_peaks_main|x$alpha_peak[abs(x$gamma - 0.10) < 1e-9]|d2|60_results.tex:112|0.47
peak-main-alpha-g025|alpha_peaks_main|x$alpha_peak[abs(x$gamma - 0.25) < 1e-9]|d2|60_results.tex:112|0.38
peak-main-decline-from|alpha_peaks_main|decline_from_gamma(x)|d3|60_results.tex:113|0.275
r2-main-linear-nos|r2_variants_main|x$linear_alpha_no_s|d3|60_results.tex:114|0.540
m2-main-r2|test_c3|x$table_model2$pseudo_r2|d3|60_results.tex:114|0.589
r2-main-s-gain|r2_variants_main|x$s_gain|d4|60_results.tex:115|0.0012
pre-main-m|pre_homophily_main|x$mean[x$subset == "all"]|d2|60_results.tex:141|0.60
pre-w0-rand-m|w0_pre_homophily|x$estimate[x$subset == "random"]|d3|60_results.tex:149|-0.002
pre-w0-sel-m|w0_pre_homophily|x$estimate[x$subset == "selective"]|d3|60_results.tex:149|-0.003
pre-w0-rand-lo|pre_homophily_w0|x$lo[x$subset == "random"]|d4|new|
pre-w0-rand-hi|pre_homophily_w0|x$hi[x$subset == "random"]|d4|new|
pre-w0-sel-lo|pre_homophily_w0|x$lo[x$subset == "selective"]|d4|new|
pre-w0-sel-hi|pre_homophily_w0|x$hi[x$subset == "selective"]|d4|new|
pre-w0-diff|pre_homophily_w0_diff|x$diff|d4|new|
pre-w0-diff-lo|pre_homophily_w0_diff|x$lo|d4|new|
pre-w0-diff-hi|pre_homophily_w0_diff|x$hi|d4|new|
pre-w0-n80|pre_homophily_w0_by_n|x$mean[x$N == 80]|d4|new|
pre-w0-n160|pre_homophily_w0_by_n|x$mean[x$N == 160]|d4|new|
pre-w0-n240|pre_homophily_w0_by_n|x$mean[x$N == 240]|d4|new|
pre-w0-n320|pre_homophily_w0_by_n|x$mean[x$N == 320]|d4|new|
pre-w0-n400|pre_homophily_w0_by_n|x$mean[x$N == 400]|d4|new|
pre-w0-n480|pre_homophily_w0_by_n|x$mean[x$N == 480]|d4|new|
c1-w0-rand-m|test_c1_w0|x$desc_group2$mean|d3|60_results.tex:151|0.006
c1-w0-sel-m|test_c1_w0|x$desc_group1$mean|d2|60_results.tex:151|0.51
c1-w0-p|test_c1_w0|x$`p-value`|p|60_results.tex:151|< .001
c1-w0-d|test_c1_w0|x$`effect size (cohen_d)`|d2|60_results.tex:151|1.63
c1-w0-d-lo|test_c1_w0|x$cohen_d_ci[["lo"]]|d2|new|
c1-w0-d-hi|test_c1_w0|x$cohen_d_ci[["hi"]]|d2|new|
c1-w0-t|test_c1_w0|unname(x$t)|d2|new|
c1-w0-df|test_c1_w0|unname(x$df)|int|new|
c2-w0-sel-mdn|test_c2_w0|x$desc_group1$median|d2|60_results.tex:158|74.58
c2-w0-rand-mdn|test_c2_w0|x$desc_group2$median|d2|60_results.tex:158|74.17
c2-w0-p|test_c2_w0|x$`p-value`|p|60_results.tex:158|= .214
c2-w0-u|test_c2_w0|unname(x$U)|int|new|
c2-w0-z|test_c2_w0|x$Z|d2|new|
c2-w0-r|test_c2_w0|x$`effect size (r)`|d3|new|
to-w0-sel|test_takeoff_w0|100 * x$p_takeoff_selective|d1|60_results.tex:160|74.4
to-w0-rand|test_takeoff_w0|100 * x$p_takeoff_random|d1|60_results.tex:160|70.9
to-w0-diff|test_takeoff_w0|x$diff_pp|d1|60_results.tex:160|3.5
to-w0-diff-lo|test_takeoff_w0|x$diff_lo_pp|d1|60_results.tex:160|2.7
to-w0-diff-hi|test_takeoff_w0|x$diff_hi_pp|d1|60_results.tex:160|4.2
to-w0-p|test_takeoff_w0|x$p|p|60_results.tex:160|< .001
to-w0-chisq|test_takeoff_w0|x$chisq|d2|new|
sg-w0-sel-mean|twopart_w0|x$size_given_takeoff_selective|d1|60_results.tex:160|78.1
sg-w0-rand-mean|twopart_w0|x$size_given_takeoff_random|d1|60_results.tex:160|78.9
m2-w0-sxg-b|test_c3_w0|cf(x$table_model2, "nb.isselective:nb.gamma")|d3|60_results.tex:168|0.765
m2-w0-sxg-se|test_c3_w0|cf(x$table_model2, "nb.isselective:nb.gamma", "se")|d3|new|
m2-w0-sxg-p|test_c3_w0|cf(x$table_model2, "nb.isselective:nb.gamma", "p")|p|new|
m2-w0-sxd-b|test_c3_w0|cf(x$table_model2, "nb.isselective:nb.d")|d3|new|
m2-w0-sxd-se|test_c3_w0|cf(x$table_model2, "nb.isselective:nb.d", "se")|d3|new|
m2-w0-sxd-p|test_c3_w0|cf(x$table_model2, "nb.isselective:nb.d", "p")|p|new|
m2-w0-sxa-b|test_c3_w0|cf(x$table_model2, "nb.isselective:nb.alpha")|d3|new|
m2-w0-sxa-se|test_c3_w0|cf(x$table_model2, "nb.isselective:nb.alpha", "se")|d3|new|
m2-w0-sxa-p|test_c3_w0|cf(x$table_model2, "nb.isselective:nb.alpha", "p")|p|new|
w0spec-main-sxg-b|test_c3_main_reduced|cf(x, "nb.isselective:nb.gamma")|d3|60_results.tex:170|-0.001
w0spec-main-sxg-p|test_c3_main_reduced|cf(x, "nb.isselective:nb.gamma", "p")|p|60_results.tex:170|= .996
w0spec-main-sxg-se|test_c3_main_reduced|cf(x, "nb.isselective:nb.gamma", "se")|d3|new|
turnover-w0-sel-dissolved|turnover_w0|x$by_condition$ties_broken_per_agent[x$by_condition$nb.isselective == 1]|d1|60_results.tex:174|3.0
turnover-w0-rand-dissolved|turnover_w0|x$by_condition$ties_broken_per_agent[x$by_condition$nb.isselective == 0]|d1|60_results.tex:174|3.2
turnover-w0-sel-formed|turnover_w0|x$by_condition$ties_formed_per_agent[x$by_condition$nb.isselective == 1]|d1|60_results.tex:174|2.9
turnover-w0-rand-formed|turnover_w0|x$by_condition$ties_formed_per_agent[x$by_condition$nb.isselective == 0]|d1|60_results.tex:174|3.2
turnover-w0-dissolved-diff|turnover_by_design|x$diff[x$design == "omega0" & x$quantity == "dissolved"]|s2|new|
turnover-w0-dissolved-diff-lo|turnover_by_design|x$lo[x$design == "omega0" & x$quantity == "dissolved"]|d2|new|
turnover-w0-dissolved-diff-hi|turnover_by_design|x$hi[x$design == "omega0" & x$quantity == "dissolved"]|d2|new|
turnover-w0-formed-diff|turnover_by_design|x$diff[x$design == "omega0" & x$quantity == "formed"]|s2|new|
turnover-w0-formed-diff-lo|turnover_by_design|x$lo[x$design == "omega0" & x$quantity == "formed"]|d2|new|
turnover-w0-formed-diff-hi|turnover_by_design|x$hi[x$design == "omega0" & x$quantity == "formed"]|d2|new|
turnover-main-sel-dissolved|turnover_by_design|x$selective[x$design == "main" & x$quantity == "dissolved"]|d1|new|
turnover-main-rand-dissolved|turnover_by_design|x$random[x$design == "main" & x$quantity == "dissolved"]|d1|new|
turnover-main-sel-formed|turnover_by_design|x$selective[x$design == "main" & x$quantity == "formed"]|d1|new|
turnover-main-rand-formed|turnover_by_design|x$random[x$design == "main" & x$quantity == "formed"]|d1|new|
turnover-main-dissolved-diff|turnover_by_design|x$diff[x$design == "main" & x$quantity == "dissolved"]|s2|new|
turnover-main-dissolved-diff-lo|turnover_by_design|x$lo[x$design == "main" & x$quantity == "dissolved"]|d2|new|
turnover-main-dissolved-diff-hi|turnover_by_design|x$hi[x$design == "main" & x$quantity == "dissolved"]|d2|new|
turnover-main-formed-diff|turnover_by_design|x$diff[x$design == "main" & x$quantity == "formed"]|s2|new|
turnover-main-formed-diff-lo|turnover_by_design|x$lo[x$design == "main" & x$quantity == "formed"]|d2|new|
turnover-main-formed-diff-hi|turnover_by_design|x$hi[x$design == "main" & x$quantity == "formed"]|d2|new|
peak-w0-last-gamma|alpha_peaks_w0|peak_last_gamma(x)|d3|60_results.tex:179|0.30
peak-main-last-gamma|alpha_peaks_main|peak_last_gamma(x)|d3|60_results.tex:179|0.25
p3-frozen-takeoff|paired_p3|100 * frozen_pooled(x$by_condition, "takeoff_static")|d1|60_results.tex:186|98.3
p3-frozen-mean|paired_p3|frozen_pooled(x$by_condition, "static_mean")|d1|60_results.tex:186|95.4
p3-frozen-takeoff-sel|paired_p3|100 * x$by_condition$takeoff_static[x$by_condition$nb.selective == "selective"]|d1|new|
p3-frozen-takeoff-rand|paired_p3|100 * x$by_condition$takeoff_static[x$by_condition$nb.selective == "random"]|d1|new|
p3-frozen-mean-sel|paired_p3|x$by_condition$static_mean[x$by_condition$nb.selective == "selective"]|d1|new|
p3-frozen-mean-rand|paired_p3|x$by_condition$static_mean[x$by_condition$nb.selective == "random"]|d1|new|
p3-delta-more|paired_p3|-x$welch$delta_mean_diff|d1|60_results.tex:187|1.1
p3-delta-more-lo|paired_p3|-x$welch$ci_hi|d1|60_results.tex:187|0.4
p3-delta-more-hi|paired_p3|-x$welch$ci_lo|d1|60_results.tex:187|1.8
p3-delta-p|paired_p3|x$welch$p|p|new|
p3-delta-mdn-sel|paired_p3|x$by_condition$delta_median[x$by_condition$nb.selective == "selective"]|d1|new|
p3-delta-mdn-rand|paired_p3|x$by_condition$delta_median[x$by_condition$nb.selective == "random"]|d1|new|
p3-delta-mdn-diff|paired_p3|x$mann_whitney$delta_median_diff|s1|new|
p3-g010-frozen-a0|alpha_bins_p3|bins_p3(x, "0.100-0.125", "[0,0.1]", "static")|d1|60_results.tex:218|98.0
p3-g010-frozen-a4|alpha_bins_p3|bins_p3(x, "0.100-0.125", "(0.4,0.5]", "static")|d1|60_results.tex:218|95.2
p3-g010-frozen-a8|alpha_bins_p3|bins_p3(x, "0.100-0.125", "(0.8,0.9]", "static")|d1|60_results.tex:218|69.8
p3-g010-adapt-a0|alpha_bins_p3|bins_p3(x, "0.100-0.125", "[0,0.1]", "dynamic")|d1|60_results.tex:219|16.3
p3-g010-adapt-a4|alpha_bins_p3|bins_p3(x, "0.100-0.125", "(0.4,0.5]", "dynamic")|d1|60_results.tex:219|35.5
p3-g010-adapt-a8|alpha_bins_p3|bins_p3(x, "0.100-0.125", "(0.8,0.9]", "dynamic")|d1|60_results.tex:219|6.3
spline-r2-df3|spline_df_main|x$pseudo_r2[x$df == 3]|d3|50_analysis.tex:56|0.588
spline-r2-df4|spline_df_main|x$pseudo_r2[x$df == 4]|d3|50_analysis.tex:56|0.589
spline-r2-df5|spline_df_main|x$pseudo_r2[x$df == 5]|d3|50_analysis.tex:56|0.589
spline-r2-df6|spline_df_main|x$pseudo_r2[x$df == 6]|d3|50_analysis.tex:56|0.589
m1-main-r2|test_c3|x$table_model1$pseudo_r2|d4|50_analysis.tex:67|< 0.001
m1-w0-r2|test_c3_w0|x$table_model1$pseudo_r2|d4|50_analysis.tex:67|< 0.001
desc-alpha-m|descriptives_main|desc_of(x, "nb.alpha", "mean")|d2|APP_B_additional-results.tex:50|0.4--0.5
desc-d-m|descriptives_main|desc_of(x, "nb.d", "mean")|d2|APP_B_additional-results.tex:50|0.4--0.5
desc-r-min|descriptives_main|desc_of(x, "index.r.sigma", "min")|d2|APP_B_additional-results.tex:51|0.45
desc-r-max|descriptives_main|desc_of(x, "index.r.sigma", "max")|d1|APP_B_additional-results.tex:51|2.0
desc-r-m|descriptives_main|desc_of(x, "index.r.sigma", "mean")|d2|APP_B_additional-results.tex:51|1.22
desc-r-sd|descriptives_main|desc_of(x, "index.r.sigma", "sd")|d2|APP_B_additional-results.tex:51|0.37
desc-omega-m|descriptives_main|desc_of(x, "nb.omega", "mean")|d2|APP_B_additional-results.tex:53|0.48
desc-omega-sd|descriptives_main|desc_of(x, "nb.omega", "sd")|d2|APP_B_additional-results.tex:53|0.29
desc-gamma-min|descriptives_main|desc_of(x, "nb.gamma", "min")|d2|APP_B_additional-results.tex:55|0.10
desc-gamma-max|descriptives_main|desc_of(x, "nb.gamma", "max")|d2|APP_B_additional-results.tex:55|0.40
desc-sigma-min|descriptives_main|desc_of(x, "nb.sigma", "min")|d1|APP_B_additional-results.tex:55|1.0
desc-sigma-max|descriptives_main|desc_of(x, "nb.sigma", "max")|d1|APP_B_additional-results.tex:55|3.0
desc-size-m|descriptives_main|desc_of(x, "net.dynamic.pct.rec", "mean")|d2|APP_B_additional-results.tex:57|52.38
desc-size-sd|descriptives_main|desc_of(x, "net.dynamic.pct.rec", "sd")|d2|APP_B_additional-results.tex:57|39.98
desc-size-min|descriptives_main|desc_of(x, "net.dynamic.pct.rec", "min")|d2|APP_B_additional-results.tex:57|0.21
desc-size-max|descriptives_main|desc_of(x, "net.dynamic.pct.rec", "max")|d0|APP_B_additional-results.tex:57|100
size-w0-mdn|size_by_design|x$median[x$design == "omega0"]|d2|APP_B_additional-results.tex:67|74.38
size-w0-m|size_by_design|x$mean[x$design == "omega0"]|d2|APP_B_additional-results.tex:67|57.90
size-main-mdn|size_by_design|x$median[x$design == "main"]|d2|APP_B_additional-results.tex:67|54.79
size-main-m|size_by_design|x$mean[x$design == "main"]|d2|APP_B_additional-results.tex:67|52.38
takeoff-main-share|takeoff_by_design|x$estimate[x$design == "main" & x$statistic == "share"]|d1|APP_B_additional-results.tex:69|
takeoff-w0-share|takeoff_by_design|x$estimate[x$design == "omega = 0" & x$statistic == "share"]|d1|APP_B_additional-results.tex:69|
sizegto-main-mean|takeoff_by_design|x$estimate[x$design == "main" & x$statistic == "mean"]|d1|APP_B_additional-results.tex:69|
sizegto-w0-mean|takeoff_by_design|x$estimate[x$design == "omega = 0" & x$statistic == "mean"]|d1|APP_B_additional-results.tex:69|
tos-w0-cond-5|takeoff_sensitivity_pp|tos_of(x, 5)|s1|new|
tos-w0-cond-10|takeoff_sensitivity_pp|tos_of(x, 10)|s1|APP_B_additional-results.tex:407|+0.5
tos-w0-cond-20|takeoff_sensitivity_pp|tos_of(x, 20)|s1|APP_B_additional-results.tex:407|-0.4
tos-to-w4-20|takeoff_sensitivity_pp|unlist(x[x$design == "main" & x$scope == "0.35-0.65" & x$part == "takeoff" & x$takeoff_pct == 20, c("ame_pp", "lo", "hi")])|ppe2|new|
tos-to-w5-20|takeoff_sensitivity_pp|unlist(x[x$design == "main" & x$scope == "0.65-0.85" & x$part == "takeoff" & x$takeoff_pct == 20, c("ame_pp", "lo", "hi")])|ppe2|new|
p3-mw-p|paired_p3|x$mann_whitney$p|p|APP_B_additional-results.tex:470|= .004
placebo-b|placebo_p3|x$unadjusted$estimate|d3|APP_B_additional-results.tex:473|-0.001
placebo-se|placebo_p3|x$unadjusted$se|d3|APP_B_additional-results.tex:473|0.034
placebo-p|placebo_p3|x$unadjusted$p|p|APP_B_additional-results.tex:473|= .98
placebo-df1|placebo_p3|x$joint$df|int|APP_B_additional-results.tex:473|4
placebo-df2|placebo_p3|x$joint$df_resid|int|APP_B_additional-results.tex:473|47344
placebo-f|placebo_p3|x$joint$F|d2|APP_B_additional-results.tex:473|0.79
placebo-joint-p|placebo_p3|x$joint$p|p|APP_B_additional-results.tex:473|= .53
p3-dyn-w4-b|omega_gradient_p3|band_of(x$dynamic$bands, "0.35-0.65", "estimate")|d3|APP_B_additional-results.tex:475|-0.145
p3-dyn-w4-se|omega_gradient_p3|band_of(x$dynamic$bands, "0.35-0.65", "se")|d3|APP_B_additional-results.tex:475|0.024
p3-dyn-w4-p|omega_gradient_p3|band_of(x$dynamic$bands, "0.35-0.65", "p")|p|APP_B_additional-results.tex:475|< .001
p3-dyn-w5-b|omega_gradient_p3|band_of(x$dynamic$bands, "0.65-0.85", "estimate")|d3|APP_B_additional-results.tex:475|-0.190
p3-dyn-w5-se|omega_gradient_p3|band_of(x$dynamic$bands, "0.65-0.85", "se")|d3|APP_B_additional-results.tex:475|0.029
p3-dyn-w5-p|omega_gradient_p3|band_of(x$dynamic$bands, "0.65-0.85", "p")|p|APP_B_additional-results.tex:475|< .001
p3-dyn-w6-b|omega_gradient_p3|band_of(x$dynamic$bands, "> 0.85", "estimate")|d3|APP_B_additional-results.tex:475|-0.129
p3-dyn-w6-se|omega_gradient_p3|band_of(x$dynamic$bands, "> 0.85", "se")|d3|APP_B_additional-results.tex:475|0.035
p3-dyn-w6-p|omega_gradient_p3|band_of(x$dynamic$bands, "> 0.85", "p")|p|APP_B_additional-results.tex:475|< .001
p3-dyn-w1-b|omega_gradient_p3|band_of(x$dynamic$bands, "< 0.05", "estimate")|d3|APP_B_additional-results.tex:476|-0.085
p3-dyn-w1-se|omega_gradient_p3|band_of(x$dynamic$bands, "< 0.05", "se")|d3|APP_B_additional-results.tex:476|0.063
p3-dyn-w1-p|omega_gradient_p3|band_of(x$dynamic$bands, "< 0.05", "p")|p|APP_B_additional-results.tex:476|= .18
p3-dyn-w2-b|omega_gradient_p3|band_of(x$dynamic$bands, "0.05-0.15", "estimate")|d3|APP_B_additional-results.tex:476|0.089
p3-dyn-w2-se|omega_gradient_p3|band_of(x$dynamic$bands, "0.05-0.15", "se")|d3|APP_B_additional-results.tex:476|0.044
p3-dyn-w2-p|omega_gradient_p3|band_of(x$dynamic$bands, "0.05-0.15", "p")|p|APP_B_additional-results.tex:476|= .044
p3-dlt-w1|omega_gradient_p3|band_of(x$delta_pp$bands, "< 0.05", "estimate")|s1|new|
p3-dlt-w1-se|omega_gradient_p3|band_of(x$delta_pp$bands, "< 0.05", "se")|d2|new|
p3-dlt-w1-p|omega_gradient_p3|band_of(x$delta_pp$bands, "< 0.05", "p")|p|new|
p3-dlt-w2|omega_gradient_p3|band_of(x$delta_pp$bands, "0.05-0.15", "estimate")|s1|new|
p3-dlt-w2-se|omega_gradient_p3|band_of(x$delta_pp$bands, "0.05-0.15", "se")|d2|new|
p3-dlt-w2-p|omega_gradient_p3|band_of(x$delta_pp$bands, "0.05-0.15", "p")|p|new|
p3-dlt-w3|omega_gradient_p3|band_of(x$delta_pp$bands, "0.15-0.35", "estimate")|s1|new|
p3-dlt-w3-se|omega_gradient_p3|band_of(x$delta_pp$bands, "0.15-0.35", "se")|d2|new|
p3-dlt-w3-p|omega_gradient_p3|band_of(x$delta_pp$bands, "0.15-0.35", "p")|p|new|
p3-dlt-w4|omega_gradient_p3|band_of(x$delta_pp$bands, "0.35-0.65", "estimate")|s1|APP_B_additional-results.tex:477|-2.5
p3-dlt-w4-se|omega_gradient_p3|band_of(x$delta_pp$bands, "0.35-0.65", "se")|d2|APP_B_additional-results.tex:477|0.44
p3-dlt-w4-p|omega_gradient_p3|band_of(x$delta_pp$bands, "0.35-0.65", "p")|p|APP_B_additional-results.tex:477|< .001
p3-dlt-w5|omega_gradient_p3|band_of(x$delta_pp$bands, "0.65-0.85", "estimate")|s1|APP_B_additional-results.tex:477|-3.2
p3-dlt-w5-se|omega_gradient_p3|band_of(x$delta_pp$bands, "0.65-0.85", "se")|d2|APP_B_additional-results.tex:477|0.59
p3-dlt-w5-p|omega_gradient_p3|band_of(x$delta_pp$bands, "0.65-0.85", "p")|p|APP_B_additional-results.tex:477|< .001
p3-dlt-w6|omega_gradient_p3|band_of(x$delta_pp$bands, "> 0.85", "estimate")|s1|new|
p3-dlt-w6-se|omega_gradient_p3|band_of(x$delta_pp$bands, "> 0.85", "se")|d2|new|
p3-dlt-w6-p|omega_gradient_p3|band_of(x$delta_pp$bands, "> 0.85", "p")|p|new|
p3-m2-sxw-b|model_p3|cf(x$dynamic, "nb.isselective:nb.omega")|d3|APP_B_additional-results.tex:478|-0.314
p3-m2-sxw-se|model_p3|cf(x$dynamic, "nb.isselective:nb.omega", "se")|d3|APP_B_additional-results.tex:478|0.047
p3-m2-sxw-p|model_p3|cf(x$dynamic, "nb.isselective:nb.omega", "p")|p|APP_B_additional-results.tex:478|< .001
p3-m2-sxa-b|model_p3|cf(x$dynamic, "nb.isselective:nb.alpha")|d3|APP_B_additional-results.tex:478|-0.378
p3-m2-sxa-se|model_p3|cf(x$dynamic, "nb.isselective:nb.alpha", "se")|d3|APP_B_additional-results.tex:478|0.057
p3-m2-sxa-p|model_p3|cf(x$dynamic, "nb.isselective:nb.alpha", "p")|p|APP_B_additional-results.tex:478|< .001
p3-m2-sxn-b|model_p3|cf(x$dynamic, "nb.isselective:nb.N")|d4|APP_B_additional-results.tex:478|-0.0006
p3-m2-sxn-se|model_p3|cf(x$dynamic, "nb.isselective:nb.N", "se")|d4|APP_B_additional-results.tex:478|0.0001
p3-m2-sxn-p|model_p3|cf(x$dynamic, "nb.isselective:nb.N", "p")|p|APP_B_additional-results.tex:478|< .001
p3-m2-sxd-b|model_p3|cf(x$dynamic, "nb.isselective:nb.d")|d3|new|
p3-m2-sxd-se|model_p3|cf(x$dynamic, "nb.isselective:nb.d", "se")|d3|new|
p3-m2-sxd-p|model_p3|cf(x$dynamic, "nb.isselective:nb.d", "p")|p|new|
check3-maxdiff|mech_check3|check3_max(x)$mean_diff|s1|APP_B_additional-results.tex:489|+2.8
check3-maxdiff-arm|mech_check3|check3_max(x)$nb.selective|text|APP_B_additional-results.tex:489|random
check3-maxdiff-design|mech_check3|check3_max(x)$design|text|new|
check3-maxdiff-p|mech_check3|check3_max(x)$p_mean|p|APP_B_additional-results.tex:489|= .036
check3-maxdiff-p-holm|mech_check3|check3_max(x)$p_mean_holm|p|new|
h1-share-sel|mech_h1|100 * h1_of(x, "all", "selective", "share_formed")|d1|APP_B_additional-results.tex:506|17.9
h1-share-rand|mech_h1|100 * h1_of(x, "all", "random", "share_formed")|d1|APP_B_additional-results.tex:506|17.7
h1-share-diff|mech_h1|100 * h1_of(x, "all", "selective - random", "share_formed")|s1|new|
h1-share-diff-lo|mech_h1|100 * h1_of(x, "all", "selective - random", "share_formed", "lo")|d1|new|
h1-share-diff-hi|mech_h1|100 * h1_of(x, "all", "selective - random", "share_formed", "hi")|d1|new|
h1-r-sel|mech_h1|h1_of(x, "all", "selective", "pair_r_sigma")|d3|new|
h1-r-rand|mech_h1|h1_of(x, "all", "random", "pair_r_sigma")|d3|new|
h1-r-diff|mech_h1|h1_of(x, "all", "selective - random", "pair_r_sigma")|s3|new|
h1-r-diff-lo|mech_h1|h1_of(x, "all", "selective - random", "pair_r_sigma", "lo")|d3|new|
h1-r-diff-hi|mech_h1|h1_of(x, "all", "selective - random", "pair_r_sigma", "hi")|d3|new|
h1-to-share-diff|mech_h1|100 * h1_of(x, "takeoff", "selective - random", "share_formed")|s1|new|
h1-to-share-diff-lo|mech_h1|100 * h1_of(x, "takeoff", "selective - random", "share_formed", "lo")|d1|new|
h1-to-share-diff-hi|mech_h1|100 * h1_of(x, "takeoff", "selective - random", "share_formed", "hi")|d1|new|
h1-nto-share-diff|mech_h1|100 * h1_of(x, "no_takeoff", "selective - random", "share_formed")|s1|new|
h1-nto-share-diff-lo|mech_h1|100 * h1_of(x, "no_takeoff", "selective - random", "share_formed", "lo")|d1|new|
h1-nto-share-diff-hi|mech_h1|100 * h1_of(x, "no_takeoff", "selective - random", "share_formed", "hi")|d1|new|
h1-to-r-diff|mech_h1|h1_of(x, "takeoff", "selective - random", "pair_r_sigma")|s3|new|
h1-to-r-diff-lo|mech_h1|h1_of(x, "takeoff", "selective - random", "pair_r_sigma", "lo")|d3|new|
h1-to-r-diff-hi|mech_h1|h1_of(x, "takeoff", "selective - random", "pair_r_sigma", "hi")|d3|new|
h1-nto-r-diff|mech_h1|h1_of(x, "no_takeoff", "selective - random", "pair_r_sigma")|s3|new|
h1-nto-r-diff-lo|mech_h1|h1_of(x, "no_takeoff", "selective - random", "pair_r_sigma", "lo")|d3|new|
h1-nto-r-diff-hi|mech_h1|h1_of(x, "no_takeoff", "selective - random", "pair_r_sigma", "hi")|d3|new|
h1-tmn-share|mech_h1|100 * h1_tmn(x, "share_formed")|s1|new|
h1-tmn-share-lo|mech_h1|100 * h1_tmn(x, "share_formed", "lo")|d1|new|
h1-tmn-share-hi|mech_h1|100 * h1_tmn(x, "share_formed", "hi")|d1|new|
h1-tmn-r|mech_h1|h1_tmn(x, "pair_r_sigma")|s3|new|
h1-tmn-r-lo|mech_h1|h1_tmn(x, "pair_r_sigma", "lo")|d3|new|
h1-tmn-r-hi|mech_h1|h1_tmn(x, "pair_r_sigma", "hi")|d3|new|
h1-pred1|mech_h1|verdict(h1_of(x, "all", "selective - random", "share_formed", "lo"), h1_of(x, "all", "selective - random", "share_formed", "hi"), 1)|text|new|
h1-pred2|mech_h1|verdict(h1_of(x, "all", "selective - random", "pair_r_sigma", "lo"), h1_of(x, "all", "selective - random", "pair_r_sigma", "hi"), -1)|text|new|
h1-pred3-share|mech_h1|verdict(h1_tmn(x, "share_formed", "lo"), h1_tmn(x, "share_formed", "hi"), 1)|text|new|
h1-pred3-r|mech_h1|verdict(h1_tmn(x, "pair_r_sigma", "lo"), h1_tmn(x, "pair_r_sigma", "hi"), -1)|text|new|
ame-main-d0|ame_pp_d_ends|unlist(x[x$design == "main" & x$scope == "Model 2, d = 0", c("ame_pp", "lo", "hi")])|ppe|new|
ame-main-d1|ame_pp_d_ends|unlist(x[x$design == "main" & x$scope == "Model 2, d = 1", c("ame_pp", "lo", "hi")])|ppe|new|
ame-w0-d0|ame_pp_d_ends|unlist(x[x$design == "omega0" & x$scope == "Model 2, d = 0", c("ame_pp", "lo", "hi")])|ppe|new|
ame-w0-d1|ame_pp_d_ends|unlist(x[x$design == "omega0" & x$scope == "Model 2, d = 1", c("ame_pp", "lo", "hi")])|ppe|new|
burnin-all-degree|burn_in_max_cells|burn_of(x, "all", "degree", "mean_change")|d3|new|
burnin-all-degree-batch|burn_in_max_cells|BATCH_TEX[[burn_of(x, "all", "degree", "batch")]]|text|new|
burnin-all-degree-n|burn_in_max_cells|burn_of(x, "all", "degree", "N")|int|new|
burnin-all-degree-alpha|burn_in_max_cells|ALPHA_BIN_TEX(burn_of(x, "all", "degree", "alpha_bin"))|text|new|
burnin-all-clustering|burn_in_max_cells|burn_of(x, "all", "clustering", "mean_change")|d3|new|
burnin-all-clustering-batch|burn_in_max_cells|BATCH_TEX[[burn_of(x, "all", "clustering", "batch")]]|text|new|
burnin-all-clustering-n|burn_in_max_cells|burn_of(x, "all", "clustering", "N")|int|new|
burnin-all-clustering-alpha|burn_in_max_cells|ALPHA_BIN_TEX(burn_of(x, "all", "clustering", "alpha_bin"))|text|new|
burnin-all-homophily|burn_in_max_cells|burn_of(x, "all", "assortativity", "mean_change")|d4|new|
burnin-all-homophily-batch|burn_in_max_cells|BATCH_TEX[[burn_of(x, "all", "assortativity", "batch")]]|text|new|
burnin-all-homophily-n|burn_in_max_cells|burn_of(x, "all", "assortativity", "N")|int|new|
burnin-all-homophily-alpha|burn_in_max_cells|ALPHA_BIN_TEX(burn_of(x, "all", "assortativity", "alpha_bin"))|text|new|
burnin-main-degree|burn_in_max_cells|burn_of(x, "main", "degree", "mean_change")|d3|new|
burnin-main-degree-n|burn_in_max_cells|burn_of(x, "main", "degree", "N")|int|new|
burnin-main-degree-alpha|burn_in_max_cells|ALPHA_BIN_TEX(burn_of(x, "main", "degree", "alpha_bin"))|text|new|
burnin-main-clustering|burn_in_max_cells|burn_of(x, "main", "clustering", "mean_change")|d3|new|
burnin-main-clustering-n|burn_in_max_cells|burn_of(x, "main", "clustering", "N")|int|new|
burnin-main-clustering-alpha|burn_in_max_cells|ALPHA_BIN_TEX(burn_of(x, "main", "clustering", "alpha_bin"))|text|new|
burnin-main-homophily|burn_in_max_cells|burn_of(x, "main", "assortativity", "mean_change")|d4|new|
burnin-main-homophily-n|burn_in_max_cells|burn_of(x, "main", "assortativity", "N")|int|new|
burnin-main-homophily-alpha|burn_in_max_cells|ALPHA_BIN_TEX(burn_of(x, "main", "assortativity", "alpha_bin"))|text|new|
rec-ks-p-selective|recording_check|rec_ks(x, "selective")|p|APP_B_additional-results.tex:393|= .72
rec-ks-p-random|recording_check|rec_ks(x, "random")|p|APP_B_additional-results.tex:393|= .94
rec-runs-per-arm|recording_check|x$runs_per_arm|int|APP_B_additional-results.tex:393|200
rec-n|recording_check|x$N|int|APP_B_additional-results.tex:393|80
hgw-fs-shg-b|hg_vs_omega_pooled|hgw_of(x, "final size", "s:hg")|d3|new|
hgw-fs-shg-se|hg_vs_omega_pooled|hgw_of(x, "final size", "s:hg", "se")|d3|new|
hgw-fs-som-b|hg_vs_omega_pooled|hgw_of(x, "final size", "s:omega")|d3|new|
hgw-fs-som-se|hg_vs_omega_pooled|hgw_of(x, "final size", "s:omega", "se")|d3|new|
hgw-to-shg-b|hg_vs_omega_pooled|hgw_of(x, "take-off", "s:hg")|d3|new|
hgw-to-shg-se|hg_vs_omega_pooled|hgw_of(x, "take-off", "s:hg", "se")|d3|new|
hgw-to-som-b|hg_vs_omega_pooled|hgw_of(x, "take-off", "s:omega")|d3|new|
hgw-to-som-se|hg_vs_omega_pooled|hgw_of(x, "take-off", "s:omega", "se")|d3|new|
hgw-sg-shg-b|hg_vs_omega_pooled|hgw_of(x, "size given take-off", "s:hg")|d3|new|
hgw-sg-shg-se|hg_vs_omega_pooled|hgw_of(x, "size given take-off", "s:hg", "se")|d3|new|
hgw-sg-som-b|hg_vs_omega_pooled|hgw_of(x, "size given take-off", "s:omega")|d3|new|
hgw-sg-som-se|hg_vs_omega_pooled|hgw_of(x, "size given take-off", "s:omega", "se")|d3|new|
hgw-r|hg_vs_omega_pooled|x$r_omega_hg[1]|d3|new|
hgw-neg|hg_vs_omega_bins|hgw_neg(x)|text|new|
hgw-sig|hg_vs_omega_bins|hgw_sig(x)|int|new|
lv-r-h1|premise_levels_hg|lv_of(x, "H_G < 0.05", "random")|d1|new|
lv-r-h2|premise_levels_hg|lv_of(x, "H_G 0.05-0.15", "random")|d1|new|
lv-r-h3|premise_levels_hg|lv_of(x, "H_G 0.15-0.35", "random")|d1|new|
lv-r-h4|premise_levels_hg|lv_of(x, "H_G 0.35-0.65", "random")|d1|new|
lv-r-h5|premise_levels_hg|lv_of(x, "H_G 0.65-0.85", "random")|d1|new|
lv-r-h6|premise_levels_hg|lv_of(x, "H_G > 0.85", "random")|d1|new|
lv-s-h1|premise_levels_hg|lv_of(x, "H_G < 0.05", "selective")|d1|new|
lv-s-h2|premise_levels_hg|lv_of(x, "H_G 0.05-0.15", "selective")|d1|new|
lv-s-h3|premise_levels_hg|lv_of(x, "H_G 0.15-0.35", "selective")|d1|new|
lv-s-h4|premise_levels_hg|lv_of(x, "H_G 0.35-0.65", "selective")|d1|new|
lv-s-h5|premise_levels_hg|lv_of(x, "H_G 0.65-0.85", "selective")|d1|new|
lv-s-h6|premise_levels_hg|lv_of(x, "H_G > 0.85", "selective")|d1|new|
lv-r-w0|premise_levels_hg|lv_of(x, "omega = 0", "random")|d1|new|
lv-s-w0|premise_levels_hg|lv_of(x, "omega = 0", "selective")|d1|new|
', sep = "|", quote = "", stringsAsFactors = FALSE, colClasses = "character", strip.white = TRUE)


# Evaluates every row of STATS_SPEC against the targets in `targets` (a named
# list) and returns key, value (formatted), raw (the unformatted number or text,
# ";"-joined for ppe), target, expr, place, old.
# The paired batch's targets exist in scope "all" only (A37): their keys are
# left out when they are not passed; any other missing target stops.
STATS_PAIRED_TARGETS <- c("paired_p3", "alpha_bins_p3", "placebo_p3", "omega_gradient_p3", "model_p3")

stats_table <- function(targets, spec = STATS_SPEC) {
  spec <- spec[spec$target %in% names(targets) | !spec$target %in% STATS_PAIRED_TARGETS, ]
  missing <- setdiff(unique(spec$target), names(targets))
  if (length(missing)) stop("stats_table(): targets not passed: ", paste(missing, collapse = ", "), call. = FALSE)
  if (anyDuplicated(spec$key)) stop("stats_table(): duplicated keys", call. = FALSE)
  vals <- lapply(seq_len(nrow(spec)), function(i) {
    v <- tryCatch(eval(parse(text = spec$expr[i]), envir = list2env(list(x = targets[[spec$target[i]]]), parent = environment())),
                  error = function(e) stop("stats key ", spec$key[i], ": ", conditionMessage(e), call. = FALSE))
    if (length(v) != (if (spec$fmt[i] %in% c("ppe", "ppe2")) 3 else 1) || any(is.na(v)))
      stop("stats key ", spec$key[i], ": expected one value, got ", length(v), call. = FALSE)
    v
  })
  data.frame(key = spec$key,
             value = vapply(seq_along(vals), function(i) st_format(vals[[i]], spec$fmt[i]), ""),
             raw = vapply(vals, function(v) paste(if (is.numeric(v)) format(v, digits = 15) else v, collapse = ";"), ""),
             fmt = spec$fmt, target = spec$target, expr = spec$expr, place = spec$place, old = spec$old,
             stringsAsFactors = FALSE)
}

write_stats_macros <- function(tab, path = "reports/stats_macros.tex") {
  writeLines(c(
    "% Generated by target stats_macros of SelSWIDM-analysis (R/15_stats_macros.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". Result statistics of the text, one key each; the map with targets and"),
    "% manuscript places is reports/stats_macros_map.csv. Numbers for math mode; p keys carry their relation",
    "% (\"< .001\", \"= .214\"): write $p \\stat{key}$. *-ppe-style keys (ame-*) are text mode, as \\ppe.",
    "% \\stat{key}: the value. An unknown key prints ??key?? and warns.",
    paste0("\\providecommand{\\stat}[1]{\\ifcsname stat@#1\\endcsname\\csname stat@#1\\endcsname",
           "\\else\\textbf{??#1??}\\PackageWarning{stats_macros}{Unknown stat key `#1'}\\fi}"),
    "",
    sprintf("\\expandafter\\def\\csname stat@%s\\endcsname{%s}", tab$key, tab$value)), path, useBytes = TRUE)
  path
}

write_stats_map <- function(tab, path = "reports/stats_macros_map.csv") {
  write.csv(tab[, c("key", "value", "target", "expr", "place", "old")], path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}
