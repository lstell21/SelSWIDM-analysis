# Effects of s in percentage points (task A3, 22 Oct 2026).
#
# Co-authors and readers find log-odds hard to read, so every coefficient of s
# that the manuscript quotes (main at dcbeaaf) gets the matching effect in
# percentage points (pp) of the outcome, from the same fitted model:
# - the average marginal effect AME = 100 * mean_i[yhat_i(s = 1) - yhat_i(s = 0)]
#   over the model's estimation sample;
# - statements at given values (omega = 0, N = 80, gamma = 0.10, average
#   infectivity): the same, with that value set for every run. Nothing is
#   evaluated at the means (one convention since A4, 23 Oct 2026, so that one
#   b maps to one pp value); the at-means values A3 reported for the Model 2
#   rows are kept in ame_pp_at_means;
# - take-off models: pp of the take-off probability; size-given-take-off
#   models: pp of final size among the runs that took off.
# 95 % CI: percentile interval over AME_B draws of the coefficient vector from
# N(beta_hat, vcov(fit)) (dispersion-scaled for the quasi-binomial models).
# Interaction coefficients (s x omega etc.) stay in log-odds.
#
# Models that a target stores (test_c3, test_c3_w0) are used as stored; the
# others are refitted with the same specification on the same runs, and every
# refit is checked against the coefficient its target holds.

AME_B    <- 2000
AME_SEED <- 20261022

AME_PARTS <- c(final = "final size", takeoff = "take-off probability",
               conditional = "final size given take-off")

# alpha_stratified_s()'s specification (alpha linear within the band):
# ALPHA_STRATUM_TERMS, R/03_specification.R


# core ----

# Model matrix of `fit` for new data; the stored predvars carry the spline knots.
ame_matrix <- function(fit, newdata) {
  tt <- delete.response(terms(fit))
  model.matrix(tt, model.frame(tt, newdata, xlev = fit$xlevels))
}

# Effect of s in pp with its simulation CI, for one fitted model.
#   set:      named list of predictors fixed at a value
#   at_means: TRUE = one case with every other predictor at its sample mean;
#             FALSE = averaged over the estimation sample
# b_model is the matching effect on the log-odds scale (the mean difference of
# the linear predictors), for checking against the coefficient as printed.
# The draws are kept as attribute "sims".
ame_s <- function(fit, set = list(), at_means = FALSE, seed = AME_SEED, B = AME_B) {
  data <- fit$data
  stopifnot(nrow(data) == nrow(fit$model))
  vars <- setdiff(all.vars(delete.response(terms(fit))), "nb.isselective")
  nd <- if (at_means) as.data.frame(lapply(data[vars], mean)) else data
  for (v in names(set)) nd[[v]] <- set[[v]]
  x1 <- ame_matrix(fit, transform(nd, nb.isselective = 1))
  x0 <- ame_matrix(fit, transform(nd, nb.isselective = 0))
  beta <- coef(fit)
  effect <- function(b) 100 * colMeans(plogis(x1 %*% b) - plogis(x0 %*% b))
  set.seed(seed)
  draws <- t(MASS::mvrnorm(B, beta, vcov(fit)))
  sims <- unlist(lapply(split(seq_len(B), ceiling(seq_len(B) / 100)),
                        function(j) effect(draws[, j, drop = FALSE])))
  ci <- unname(quantile(sims, c(0.025, 0.975)))
  out <- data.frame(b_model = mean((x1 - x0) %*% beta), ame_pp = effect(beta),
                    lo = ci[1], hi = ci[2], n = nrow(data))
  attr(out, "sims") <- sims
  out
}

# A predicted curve with its 95 % band from the same B draws of the
# coefficients as ame_s(): fit = plogis(x'b_hat), lo/hi = central 95 % of
# plogis(x'b) over the draws (Figure 3, A13). newdata holds every predictor.
predict_draws_ci <- function(fit, newdata, seed = AME_SEED, B = AME_B) {
  x <- ame_matrix(fit, newdata)
  set.seed(seed)
  draws <- t(MASS::mvrnorm(B, coef(fit), vcov(fit)))
  p <- plogis(x %*% draws)
  q <- apply(p, 1, quantile, probs = c(0.025, 0.975), names = FALSE)
  data.frame(fit = plogis(drop(x %*% coef(fit))), lo = q[1, ], hi = q[2, ])
}

# One result row, keyed for AME_INVENTORY (the draws stay attached).
ame_row <- function(design, scope, part, conditioning, res) {
  out <- data.frame(key = paste(design, scope, part, sep = " | "), design = design, scope = scope,
                    part = part, conditioning = conditioning, res)
  attr(out, "sims") <- attr(res, "sims")
  out
}

# Result rows as stored in the targets: without the draws.
ame_rows <- function(...) {
  out <- rbind(...)
  attr(out, "sims") <- NULL
  rownames(out) <- NULL
  out
}

# Stops if a refit does not reproduce the coefficient its target holds.
check_same_b <- function(b_refit, b_stored, what, tol = 1e-8) {
  bad <- abs(b_refit - b_stored) > tol
  if (any(bad)) stop("ame: refit differs from ", what, " (", paste(signif(b_refit[bad], 6), collapse = ", "),
                     " vs ", paste(signif(b_stored[bad], 6), collapse = ", "), ")", call. = FALSE)
}

# The three models of twopart_s() (same specification and runs), as fits.
twopart_fits <- function(data, terms = STRATUM_TERMS, response = DEFAULT_RESPONSE, takeoff_pct = TAKEOFF_PCT) {
  d  <- with_takeoff(data, response, takeoff_pct)
  dt <- d %>% filter(takeoff == 1)
  list(final       = glm(make_formula(terms, response),  family = quasibinomial, data = d),
       takeoff     = glm(make_formula(terms, "takeoff"), family = binomial,      data = d),
       conditional = glm(make_formula(terms, response),  family = quasibinomial, data = dt))
}

# Within OMEGA_BANDS (or one band, `scope`, on all of `data`): AME of s for the
# requested parts of the two-part decomposition. With pooled = TRUE also the
# pooled final-size fit and the average of the band AMEs weighted by their
# share of runs (draws combined band by band; the bands are separate fits).
ame_omega_bands <- function(data, design, terms = STRATUM_TERMS, parts = names(AME_PARTS),
                            response = DEFAULT_RESPONSE, pooled = TRUE, takeoff_pct = TAKEOFF_PCT) {
  rows <- lapply(seq_along(OMEGA_BANDS), function(i) {
    b <- OMEGA_BANDS[[i]]
    fits <- twopart_fits(data %>% filter(nb.omega >= b[1], nb.omega < b[2]), terms, response, takeoff_pct)
    lapply(parts, function(p) ame_row(design, OMEGA_BAND_LABELS[i], p, "averaged over the band's runs",
                                      ame_s(fits[[p]], seed = AME_SEED + i)))
  })
  out <- do.call(ame_rows, unlist(rows, recursive = FALSE))
  if (pooled) {
    finals <- lapply(rows, function(r) Filter(function(x) x$part == "final", r)[[1]])
    share <- vapply(finals, function(x) as.numeric(x$n), numeric(1))
    share <- share / sum(share)
    sims <- Reduce(`+`, Map(function(x, w) w * attr(x, "sims"), finals, share))
    weighted <- data.frame(b_model = sum(share * vapply(finals, `[[`, numeric(1), "b_model")),
                           ame_pp  = sum(share * vapply(finals, `[[`, numeric(1), "ame_pp")),
                           lo = unname(quantile(sims, 0.025)), hi = unname(quantile(sims, 0.975)),
                           n = sum(vapply(finals, function(x) as.numeric(x$n), numeric(1))))
    all_fit <- glm(make_formula(terms, response), family = quasibinomial, data = data)
    out <- ame_rows(out,
                    ame_row(design, "pooled", "final", "averaged over all runs", ame_s(all_fit)),
                    ame_row(design, "weighted average of bands", "final",
                            "band AMEs weighted by their share of runs", weighted))
  }
  out
}

# ame_omega_bands() with the binning variable, its bands and their labels as
# arguments (A32, for the bins of H_G). With the defaults it returns what
# ame_omega_bands() returns (tests/test_ame.R). ame_omega_bands() itself is left
# as it is: its targets (ame_pp_main, 29 min in its last build; ame_pp_phase3)
# would rebuild if its code changed.
ame_bands <- function(data, design, var = "nb.omega", bands = OMEGA_BANDS, labels = OMEGA_BAND_LABELS,
                      terms = STRATUM_TERMS, parts = names(AME_PARTS), response = DEFAULT_RESPONSE, pooled = TRUE,
                      takeoff_pct = TAKEOFF_PCT, conditioning = "averaged over the band's runs") {
  rows <- lapply(seq_along(bands), function(i) {
    b <- bands[[i]]
    fits <- twopart_fits(data %>% filter(.data[[var]] >= b[1], .data[[var]] < b[2]), terms, response, takeoff_pct)
    lapply(parts, function(p) ame_row(design, labels[i], p, conditioning, ame_s(fits[[p]], seed = AME_SEED + i)))
  })
  out <- do.call(ame_rows, unlist(rows, recursive = FALSE))
  if (pooled) {
    finals <- lapply(rows, function(r) Filter(function(x) x$part == "final", r)[[1]])
    share <- vapply(finals, function(x) as.numeric(x$n), numeric(1))
    share <- share / sum(share)
    sims <- Reduce(`+`, Map(function(x, w) w * attr(x, "sims"), finals, share))
    weighted <- data.frame(b_model = sum(share * vapply(finals, `[[`, numeric(1), "b_model")),
                           ame_pp  = sum(share * vapply(finals, `[[`, numeric(1), "ame_pp")),
                           lo = unname(quantile(sims, 0.025)), hi = unname(quantile(sims, 0.975)),
                           n = sum(vapply(finals, function(x) as.numeric(x$n), numeric(1))))
    all_fit <- glm(make_formula(terms, response), family = quasibinomial, data = data)
    out <- ame_rows(out,
                    ame_row(design, "pooled", "final", "averaged over all runs", ame_s(all_fit)),
                    ame_row(design, "weighted average of bands", "final",
                            "band AMEs weighted by their share of runs", weighted))
  }
  out
}

# The design with initial homophily in bins of H_G at the outbreak's start
# (A32): the within-band AMEs of the three parts (take-off, size given take-off,
# final size), same specification and seeds as the omega bands.
ame_hg <- function(data) {
  ame_bands(data, "main", var = HG_VAR, bands = HG_BANDS, labels = HG_BAND_LABELS, pooled = FALSE,
            conditioning = "averaged over the bin's runs")
}

# Predicted final size (%) of every run of `fit` with s set to 0 (random) and
# to 1 (selective), averaged over the runs, with 95 % simulation intervals from
# the draws ame_s() takes with the same seed: selective - random is ame_s()'s
# AME (A32, the premise figure). runs: the fit's runs per condition.
levels_s <- function(fit, seed = AME_SEED, B = AME_B) {
  data <- fit$data
  x1 <- ame_matrix(fit, transform(data, nb.isselective = 1))
  x0 <- ame_matrix(fit, transform(data, nb.isselective = 0))
  beta <- coef(fit)
  level <- function(x, b) 100 * colMeans(plogis(x %*% b))
  set.seed(seed)
  draws <- t(MASS::mvrnorm(B, beta, vcov(fit)))
  chunks <- split(seq_len(B), ceiling(seq_len(B) / 100))
  sims <- function(x) unlist(lapply(chunks, function(j) level(x, draws[, j, drop = FALSE])))
  s0 <- sims(x0)
  s1 <- sims(x1)
  data.frame(condition = c("random", "selective"), level = c(level(x0, beta), level(x1, beta)),
             lo = unname(c(quantile(s0, 0.025), quantile(s1, 0.025))),
             hi = unname(c(quantile(s0, 0.975), quantile(s1, 0.975))),
             runs = c(sum(data$nb.isselective == 0), sum(data$nb.isselective == 1)), n = nrow(data))
}

# The premise figure's levels (A32): per H_G bin of the design with initial
# homophily, and for the design without (omega = 0), from the final-size fit
# behind the AME (twopart_fits(), seeds as ame_bands() and ame_omega0()). Stops
# if selective - random differs from the stored AME.
premise_levels <- function(data_main, data_w0, ame_hg, ame_w0) {
  rows <- lapply(seq_along(HG_BANDS), function(i) {
    b <- HG_BANDS[[i]]
    fit <- twopart_fits(data_main %>% filter(.data[[HG_VAR]] >= b[1], .data[[HG_VAR]] < b[2]))$final
    cbind(design = "main", bin = HG_BAND_LABELS[i], levels_s(fit, seed = AME_SEED + i))
  })
  w0 <- cbind(design = "omega0", bin = "omega = 0", levels_s(twopart_fits(data_w0)$final))
  out <- do.call(rbind, c(list(w0), rows))
  diff <- out$level[out$condition == "selective"] - out$level[out$condition == "random"]
  ame <- c(ame_w0$ame_pp[ame_w0$scope == "omega = 0" & ame_w0$part == "final"],
           vapply(HG_BAND_LABELS, function(l) ame_hg$ame_pp[ame_hg$scope == l & ame_hg$part == "final"], numeric(1)))
  check_same_b(diff, unname(ame), "the final-size AMEs (ame_pp_hg, ame_pp_omega0)", tol = 1e-8)
  out
}

# ame_pp_macros.tex keys of the H_G bins (A32), parallel to the band keys:
# to-h1 ... to-h6, sg-h1 ... sg-h6, fs-h1 ... fs-h6.
AME_HG_PART_KEYS <- c(takeoff = "to", conditional = "sg", final = "fs")
ame_hg_keys <- function(ame_hg) {
  d <- ame_hg[order(match(ame_hg$part, names(AME_HG_PART_KEYS)), match(ame_hg$scope, HG_BAND_LABELS)), ]
  data.frame(key = paste0(AME_HG_PART_KEYS[d$part], "-h", match(d$scope, HG_BAND_LABELS)),
             ame_pp = d$ame_pp, lo = d$lo, hi = d$hi, n = d$n, part = d$part, scope = d$scope)
}

# reports/ame_pp_hg.csv: per H_G bin the runs per condition, the three AMEs
# (pp, 95 % simulation interval, runs in the fit) and the premise levels (A32).
write_hg_csv <- function(ame_hg, levels, path = "reports/ame_pp_hg.csv") {
  k <- ame_hg_keys(ame_hg)
  ame <- data.frame(bin = k$scope, quantity = paste("AME,", AME_PARTS[k$part]), key = k$key, estimate = k$ame_pp,
                    lo = k$lo, hi = k$hi, runs = k$n)
  lv <- data.frame(bin = levels$bin, quantity = paste("predicted final size,", levels$condition),
                   key = paste0("lv-", substr(levels$condition, 1, 1), "-",
                                ifelse(levels$bin == "omega = 0", "w0", paste0("h", match(levels$bin, HG_BAND_LABELS)))),
                   estimate = levels$level, lo = levels$lo, hi = levels$hi, runs = levels$runs)
  out <- rbind(lv, ame)
  out[c("estimate", "lo", "hi")] <- lapply(out[c("estimate", "lo", "hi")], round, 3)
  write.csv(out, path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}


# Take-off and size-given-take-off AMEs on all of `data` (one design, e.g. the
# omega = 0 endpoint) at a take-off threshold (takeoff_sensitivity()).
twopart_ame_rows <- function(data, design, scope, takeoff_pct = TAKEOFF_PCT) {
  fits <- twopart_fits(data, takeoff_pct = takeoff_pct)
  do.call(ame_rows, lapply(c("takeoff", "conditional"), function(p)
    ame_row(design, scope, p, "averaged over all runs", ame_s(fits[[p]]))))
}


# the designs ----

# Main design: omega bands (three parts), pooled and weighted, Model 1 and
# Model 2 of Table 3 (stored in test_c3), Model 2 at the values the text names,
# alpha bands (Table s-by-alpha), and the main design under the omega = 0
# specification (test_c3_main_reduced, refitted uncentred).
ame_main <- function(data, test_c3, gradient, twopart, s_by_alpha, main_reduced) {
  bands <- ame_omega_bands(data, "main")
  b_of <- function(part) bands$b_model[bands$part == part & bands$scope %in% OMEGA_BAND_LABELS]
  check_same_b(b_of("final"), gradient$bands$estimate, "gradient_main")
  check_same_b(b_of("takeoff"), twopart$b_take, "twopart_main (take-off)")
  check_same_b(b_of("conditional"), twopart$b_cond, "twopart_main (size given take-off)")
  check_same_b(bands$b_model[bands$scope == "pooled"], gradient$pooled, "gradient_main (pooled)")

  m1 <- test_c3$models$model1
  m2 <- test_c3$models$model7
  omegas <- c(0, 0.5, 1)
  model_rows <- ame_rows(
    ame_row("main", "Model 1", "final", "averaged over all runs", ame_s(m1)),
    ame_row("main", "Model 2", "final", "averaged over all runs", ame_s(m2)),
    do.call(rbind, lapply(omegas, function(w)
      ame_row("main", sprintf("Model 2, omega = %g", w), "final",
              sprintf("omega = %g; averaged over all runs", w),
              ame_s(m2, set = list(nb.omega = w))))),
    do.call(rbind, lapply(c(80, 480), function(n)
      ame_row("main", sprintf("Model 2, N = %d", n), "final",
              sprintf("N = %d; averaged over all runs", n), ame_s(m2, set = list(nb.N = n))))))
  check_same_b(model_rows$b_model[1], test_c3$table_model1$coefficients["nb.isselective", "estimate"],
               "test_c3 (Model 1)")
  check_same_b(model_rows$b_model[2], test_c3$table_model2$coefficients["nb.isselective", "estimate"],
               "test_c3 (Model 2)", tol = 1e-6)

  alpha_rows <- do.call(ame_rows, lapply(seq_along(ALPHA_BANDS), function(i) {
    b <- ALPHA_BANDS[[i]]
    fit <- fit_quasi(ALPHA_STRATUM_TERMS, data %>% filter(nb.alpha >= b[1], nb.alpha < b[2]))
    ame_row("main", paste("alpha", ALPHA_BAND_LABELS[i]), "final", "averaged over the band's runs",
            ame_s(fit, seed = AME_SEED + i))
  }))
  check_same_b(alpha_rows$b_model, s_by_alpha$estimate, "s_by_alpha")

  reduced <- fit_quasi(W0_TERMS, data)
  reduced_rows <- ame_rows(
    ame_row("main", "omega = 0 specification", "final", "averaged over all runs", ame_s(reduced)),
    ame_row("main", "omega = 0 specification, average gamma", "final",
            "gamma at its mean; averaged over all runs",
            ame_s(reduced, set = list(nb.gamma = mean(data$nb.gamma)))))
  check_same_b(reduced_rows$b_model, rep(main_reduced$coefficients["nb.isselective", "estimate"], 2),
               "test_c3_main_reduced", tol = 1e-6)

  # earlier values, for AME_PREVIOUS: A3 evaluated the Model 2 rows at the means
  at_means_rows <- ame_rows(
    ame_row("main", "Model 2 at the means", "final", "all other predictors at their means",
            ame_s(m2, at_means = TRUE)),
    do.call(rbind, lapply(omegas, function(w)
      ame_row("main", sprintf("Model 2, omega = %g at the means", w), "final",
              sprintf("omega = %g; all other predictors at their means", w),
              ame_s(m2, set = list(nb.omega = w), at_means = TRUE)))))

  ame_rows(bands, model_rows, alpha_rows, reduced_rows, at_means_rows)
}

# Design without pre-existing homophily: the endpoint fitted with the within-band
# specification (three parts), Model 1 and Model 2 of Table 4 (test_c3_w0),
# Model 2 at gamma = 0.10 and 0.40, and at average infectivity (A4's value for
# lines 56 and 360, kept in AME_PREVIOUS since A5).
ame_omega0 <- function(data, test_c3_w0, endpoint, twopart) {
  fits <- twopart_fits(data)
  ep <- do.call(ame_rows, lapply(names(AME_PARTS), function(p)
    ame_row("omega0", "omega = 0", p, "averaged over all runs", ame_s(fits[[p]]))))
  check_same_b(ep$b_model, c(endpoint$estimate, twopart$b_take, twopart$b_cond), "gradient_endpoint_w0 / twopart_w0")
  m1 <- test_c3_w0$models$model1
  m2 <- test_c3_w0$models$model2
  rows <- ame_rows(
    ame_row("omega0", "Model 1", "final", "averaged over all runs", ame_s(m1)),
    ame_row("omega0", "Model 2", "final", "averaged over all runs", ame_s(m2)),
    ame_row("omega0", "Model 2, average gamma", "final", "gamma at its mean; averaged over all runs",
            ame_s(m2, set = list(nb.gamma = mean(data$nb.gamma)))),
    do.call(rbind, lapply(c(0.10, 0.40), function(g)
      ame_row("omega0", sprintf("Model 2, gamma = %.2f", g), "final",
              sprintf("gamma = %.2f; averaged over all runs", g), ame_s(m2, set = list(nb.gamma = g))))))
  check_same_b(rows$b_model[1], test_c3_w0$table_model1$coefficients["nb.isselective", "estimate"],
               "test_c3_w0 (Model 1)")
  check_same_b(rows$b_model[2:3], rep(test_c3_w0$table_model2$coefficients["nb.isselective", "estimate"], 2),
               "test_c3_w0 (Model 2)", tol = 1e-6)
  # earlier value, for AME_PREVIOUS: A3 evaluated Model 2 at the means
  at_means_row <- ame_row("omega0", "Model 2 at the means", "final", "all other predictors at their means",
                          ame_s(m2, at_means = TRUE))
  ame_rows(ep, rows, at_means_row)
}

# Paired batch: the omega gradient in the adapting runs (as omega_gradient_p3$
# dynamic) and the placebo, s alone on the frozen runs (placebo_p3$unadjusted).
ame_phase3 <- function(ss, gradient_p3, placebo) {
  if (is.null(ss) || is.null(gradient_p3) || is.null(placebo)) return(NULL)
  d <- ss %>% as_proportion()
  bands <- ame_omega_bands(d, "phase3 adapting", parts = "final", pooled = FALSE)
  check_same_b(bands$b_model, gradient_p3$dynamic$bands$estimate, "omega_gradient_p3 (dynamic)")
  frozen <- fit_quasi("nb.isselective", d, "net.static.pct.rec")
  pl <- ame_row("phase3 frozen", "s alone", "final", "averaged over all runs", ame_s(frozen))
  check_same_b(pl$b_model, placebo$unadjusted$estimate, "placebo_p3 (unadjusted)", tol = 1e-6)
  ame_rows(bands, pl)
}


# the manuscript's statements ----

# Every coefficient of s that the manuscript quotes (main at dcbeaaf), with the
# id of the computed effect it maps to, its macro key in ame_pp_macros.tex
# (from Claude Science's mapping of 22 Oct; rows that repeat a statement share
# a key) and the target holding the coefficient. Figure captions
# (60_results.tex:69, 87) map to the pp figures instead.
AME_INVENTORY <- tibble::tribble(
  ~location, ~statement, ~b_printed, ~id, ~key, ~model_target,
  "60_results.tex:52", "omega < 0.05, final size (within-band fit)", "0.285", "main | < 0.05 | final", "fs-w1", "gradient_main",
  "60_results.tex:52", "0.05 <= omega < 0.15, final size (within-band fit)", "0.232", "main | 0.05-0.15 | final", "fs-w2", "gradient_main",
  "60_results.tex:53", "0.15 <= omega < 0.35, final size (within-band fit)", "-0.027", "main | 0.15-0.35 | final", "fs-w3", "gradient_main",
  "60_results.tex:53", "0.35 <= omega < 0.65, final size (within-band fit)", "-0.193", "main | 0.35-0.65 | final", "fs-w4", "gradient_main",
  "60_results.tex:53", "0.65 <= omega < 0.85, final size (within-band fit)", "-0.232", "main | 0.65-0.85 | final", "fs-w5", "gradient_main",
  "60_results.tex:53", "omega >= 0.85, final size (within-band fit)", "-0.127", "main | > 0.85 | final", "fs-w6", "gradient_main",
  "60_results.tex:54", "pooled estimate (within-band specification, all runs)", "-0.081", "main | pooled | final", "fs-pooled", "gradient_main",
  "60_results.tex:54", "average of the band estimates weighted by their share of runs", "-0.081", "main | weighted average of bands | final", "fs-bandavg", "gradient_main",
  "60_results.tex:56", "omega = 0 design, within-band specification", "0.160", "omega0 | omega = 0 | final", "fs-w0", "gradient_endpoint_w0",
  "60_results.tex:56", "omega = 0 design, Model 2", "0.165", "omega0 | Model 2 | final", "m2-w0", "test_c3_w0",
  "60_results.tex:77", "omega < 0.05, take-off", "0.53", "main | < 0.05 | takeoff", "to-w1", "twopart_main",
  "60_results.tex:77", "0.05 <= omega < 0.15, take-off", "0.38", "main | 0.05-0.15 | takeoff", "to-w2", "twopart_main",
  "60_results.tex:77", "omega < 0.05, size given take-off", "0.04", "main | < 0.05 | conditional", "sg-w1", "twopart_main",
  "60_results.tex:77", "0.05 <= omega < 0.15, size given take-off", "0.08", "main | 0.05-0.15 | conditional", "sg-w2", "twopart_main",
  "60_results.tex:78", "0.35 <= omega < 0.65, size given take-off", "-0.22", "main | 0.35-0.65 | conditional", "sg-w4", "twopart_main",
  "60_results.tex:78", "0.65 <= omega < 0.85, size given take-off", "-0.24", "main | 0.65-0.85 | conditional", "sg-w5", "twopart_main",
  "60_results.tex:78", "0.35 <= omega < 0.65, take-off", "-0.12", "main | 0.35-0.65 | takeoff", "to-w4", "twopart_main",
  "60_results.tex:78", "0.65 <= omega < 0.85, take-off", "-0.21", "main | 0.65-0.85 | takeoff", "to-w5", "twopart_main",
  "60_results.tex:108", "Table regression-main, Model 1: s", "-0.044", "main | Model 1 | final", "m1-main", "test_c3",
  "60_results.tex:108", "Table regression-main, Model 2: s (centred main effect)", "-0.081", "main | Model 2 | final", "m2-main", "test_c3",
  "60_results.tex:165", "Model 2 at omega = 0, other parameters at their means", "0.149", "main | Model 2, omega = 0 | final", "m2-main-om0", "test_c3",
  "60_results.tex:165", "Model 2 at omega = 0.5, other parameters at their means", "-0.092", "main | Model 2, omega = 0.5 | final", "m2-main-om05", "test_c3",
  "60_results.tex:165", "Model 2 at omega = 1, other parameters at their means", "-0.332", "main | Model 2, omega = 1 | final", "m2-main-om1", "test_c3",
  "60_results.tex:177", "Table s-by-alpha: 0.0 <= alpha < 0.2", "0.086", "main | alpha 0.0-0.2 | final", "fs-a1", "s_by_alpha",
  "60_results.tex:178", "Table s-by-alpha: 0.2 <= alpha < 0.4", "-0.138", "main | alpha 0.2-0.4 | final", "fs-a2", "s_by_alpha",
  "60_results.tex:179", "Table s-by-alpha: 0.4 <= alpha < 0.6", "-0.276", "main | alpha 0.4-0.6 | final", "fs-a3", "s_by_alpha",
  "60_results.tex:180", "Table s-by-alpha: 0.6 <= alpha < 0.8", "-0.036", "main | alpha 0.6-0.8 | final", "fs-a4", "s_by_alpha",
  "60_results.tex:181", "Table s-by-alpha: 0.8 <= alpha <= 1.0", "-0.006", "main | alpha 0.8-0.9 | final", "fs-a5", "s_by_alpha",
  "60_results.tex:202", "least clustered networks (alpha < 0.2)", "0.086", "main | alpha 0.0-0.2 | final", "fs-a1", "s_by_alpha",
  "60_results.tex:202", "0.4 <= alpha < 0.6", "-0.276", "main | alpha 0.4-0.6 | final", "fs-a3", "s_by_alpha",
  "60_results.tex:203", "0.6 <= alpha < 0.8", "-0.036", "main | alpha 0.6-0.8 | final", "fs-a4", "s_by_alpha",
  "60_results.tex:203", "alpha >= 0.8", "-0.006", "main | alpha 0.8-0.9 | final", "fs-a5", "s_by_alpha",
  "60_results.tex:211", "Model 2 at N = 80", "0.021", "main | Model 2, N = 80 | final", "m2-main-n80", "test_c3",
  "60_results.tex:211", "Model 2 at N = 480", "-0.188", "main | Model 2, N = 480 | final", "m2-main-n480", "test_c3",
  "60_results.tex:282", "Table regression-omega0, Model 1: s", "0.081", "omega0 | Model 1 | final", "m1-w0", "test_c3_w0",
  "60_results.tex:282", "Table regression-omega0, Model 2: s (centred main effect)", "0.165", "omega0 | Model 2 | final", "m2-w0", "test_c3_w0",
  "60_results.tex:360", "omega = 0 design, Model 2", "0.165", "omega0 | Model 2 | final", "m2-w0", "test_c3_w0",
  "60_results.tex:360", "omega = 0 design, take-off (within-band specification)", "0.29", "omega0 | omega = 0 | takeoff", "to-w0", "twopart_w0",
  "60_results.tex:360", "omega = 0 design, size given take-off (within-band specification)", "0.05", "omega0 | omega = 0 | conditional", "sg-w0", "twopart_w0",
  "60_results.tex:361", "main design, Model 2 (Table regression-main)", "-0.081", "main | Model 2 | final", "m2-main", "test_c3",
  "60_results.tex:362", "main design under the omega = 0 specification", "-0.081", "main | omega = 0 specification | final", "w0spec-main", "test_c3_main_reduced",
  "60_results.tex:366", "omega = 0 design, Model 2 at gamma = 0.10", "0.050", "omega0 | Model 2, gamma = 0.10 | final", "m2-w0-g010", "test_c3_w0",
  "60_results.tex:366", "omega = 0 design, Model 2 at gamma = 0.40", "0.280", "omega0 | Model 2, gamma = 0.40 | final", "m2-w0-g040", "test_c3_w0",
  "60_results.tex:370", "main design, omega < 0.05 (as line 52)", "0.285", "main | < 0.05 | final", "fs-w1", "gradient_main",
  "60_results.tex:370", "main design, 0.05 <= omega < 0.15 (as line 52)", "0.232", "main | 0.05-0.15 | final", "fs-w2", "gradient_main",
  "60_results.tex:370", "omega = 0 design, within-band specification (as line 56)", "0.160", "omega0 | omega = 0 | final", "fs-w0", "gradient_endpoint_w0",
  "60_results.tex:424", "paired batch, frozen runs (placebo), s alone", "-0.001", "phase3 frozen | s alone | final", "p3-frozen", "placebo_p3",
  "60_results.tex:439", "paired batch, adapting runs, 0.35 <= omega < 0.65", "-0.145", "phase3 adapting | 0.35-0.65 | final", "p3-w4", "omega_gradient_p3",
  "60_results.tex:439", "paired batch, adapting runs, 0.65 <= omega < 0.85", "-0.190", "phase3 adapting | 0.65-0.85 | final", "p3-w5", "omega_gradient_p3",
  "60_results.tex:439", "paired batch, adapting runs, omega >= 0.85", "-0.129", "phase3 adapting | > 0.85 | final", "p3-w6", "omega_gradient_p3",
  "60_results.tex:440", "paired batch, adapting runs, omega < 0.05", "-0.085", "phase3 adapting | < 0.05 | final", "p3-w1", "omega_gradient_p3",
  "60_results.tex:440", "paired batch, adapting runs, 0.05 <= omega < 0.15", "0.089", "phase3 adapting | 0.05-0.15 | final", "p3-w2", "omega_gradient_p3",
  "APP_B_additional-results.tex:162", "pooled estimate, batch reported in the main text", "-0.081", "main | pooled | final", "fs-pooled", "gradient_main"
)

# The values statements had before the one-AME convention, kept for comparison
# in their own columns: A3 evaluated the Model 2 rows at the means (A4 replaced
# them), and A4 still set gamma to its mean where the text said "at average
# infectivity" (A5 dropped that; lines 56 and 360 now share m2-w0 with 282).
AME_PREVIOUS <- tibble::tribble(
  ~location, ~statement, ~column, ~prev_id,
  "60_results.tex:108", "Table regression-main, Model 2: s (centred main effect)", "ame_pp_at_means", "main | Model 2 at the means | final",
  "60_results.tex:165", "Model 2 at omega = 0, other parameters at their means", "ame_pp_at_means", "main | Model 2, omega = 0 at the means | final",
  "60_results.tex:165", "Model 2 at omega = 0.5, other parameters at their means", "ame_pp_at_means", "main | Model 2, omega = 0.5 at the means | final",
  "60_results.tex:165", "Model 2 at omega = 1, other parameters at their means", "ame_pp_at_means", "main | Model 2, omega = 1 at the means | final",
  "60_results.tex:282", "Table regression-omega0, Model 2: s (centred main effect)", "ame_pp_at_means", "omega0 | Model 2 at the means | final",
  "60_results.tex:361", "main design, Model 2 (Table regression-main)", "ame_pp_at_means", "main | Model 2 at the means | final",
  "60_results.tex:56", "omega = 0 design, Model 2", "ame_pp_gamma_at_mean", "omega0 | Model 2, average gamma | final",
  "60_results.tex:360", "omega = 0 design, Model 2", "ame_pp_gamma_at_mean", "omega0 | Model 2, average gamma | final",
  "60_results.tex:362", "main design under the omega = 0 specification", "ame_pp_gamma_at_mean", "main | omega = 0 specification, average gamma | final"
)

# The inventory with its effects in pp and, per statement, its earlier value;
# stops if a statement has no effect or an earlier value is missing. (The
# result rows call their id "key".) Without the paired batch's results
# (ame_pp_phase3: scope "all" only, A37) its rows of the inventory are left out.
AME_PAIRED_TARGETS <- c("placebo_p3", "omega_gradient_p3")

ame_table <- function(inventory, previous, ...) {
  res <- bind_rows(Filter(Negate(is.null), list(...))) %>% rename(id = key)
  stopifnot(!anyDuplicated(res$id))
  if (!any(startsWith(res$id, "phase3 "))) inventory <- inventory[!inventory$model_target %in% AME_PAIRED_TARGETS, ]
  out <- inventory %>% left_join(res, by = "id")
  if (anyNA(out$ame_pp)) stop("ame_table: no effect for ", paste(unique(out$id[is.na(out$ame_pp)]), collapse = "; "))
  prev <- previous %>% mutate(value = res$ame_pp[match(prev_id, res$id)])
  row_of <- match(paste(prev$location, prev$statement), paste(out$location, out$statement))
  if (anyNA(prev$value) || anyNA(row_of)) stop("ame_table: AME_PREVIOUS does not match the results or the inventory")
  for (col in c("ame_pp_at_means", "ame_pp_gamma_at_mean")) {
    out[[col]] <- NA_real_
    out[[col]][row_of[prev$column == col]] <- prev$value[prev$column == col]
  }
  out %>%
    transmute(location, key, statement, b_printed, ame_pp, lo, hi, n, model_target,
              outcome = unname(AME_PARTS[part]), conditioning, b_model, ame_pp_at_means, ame_pp_gamma_at_mean) %>%
    as.data.frame()
}

write_ame_csv <- function(tab, path = "reports/ame_pp.csv") {
  out <- tab %>% mutate(across(c(ame_pp, lo, hi, ame_pp_at_means, ame_pp_gamma_at_mean), ~ round(.x, 3)),
                        b_model = round(b_model, 4))
  write.csv(out, path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}


# macros for the manuscript ----

# pp with one decimal (the intervals come from 2,000 draws; a second decimal is
# noise); "-0.0" becomes "0.0". sign = TRUE writes an explicit "+" on positive
# values ("0.0" stays unsigned).
fmt_pp <- function(x, sign = FALSE) {
  s <- sprintf("%.1f", x)
  s[s == "-0.0"] <- "0.0"
  if (sign) s <- ifelse(s == "0.0" | startsWith(s, "-"), s, paste0("+", s))
  s
}

# reports/ame_pp_macros.tex, read by the manuscript: per key \ppe (estimate and
# interval), \ppv (estimate) and \ppci (interval); an unknown key prints
# ??key?? in bold and warns, so a typo shows in the PDF. Numbers are set in math
# mode, so the minus is a true minus.
write_ame_macros <- function(tab, path = "reports/ame_pp_macros.tex") {
  by_key <- tab %>% group_by(key) %>%
    summarise(n_est = n_distinct(ame_pp), ame_pp = first(ame_pp), lo = first(lo), hi = first(hi),
              .groups = "drop")
  by_key <- by_key[order(match(by_key$key, tab$key)), ]   # in the order of the manuscript
  if (any(by_key$n_est > 1)) stop("write_ame_macros: keys with different estimates: ",
                                  paste(by_key$key[by_key$n_est > 1], collapse = ", "))
  m <- function(x) paste0("$", x, "$")
  v  <- m(fmt_pp(by_key$ame_pp, sign = TRUE))
  ci <- sprintf("[%s, %s]", m(fmt_pp(by_key$lo)), m(fmt_pp(by_key$hi)))
  def <- function(form, body) sprintf("\\expandafter\\def\\csname %s@%s\\endcsname{%s}", form, by_key$key, body)
  lookup <- function(form) sprintf(paste0(
    "\\providecommand{\\%s}[1]{\\ifcsname %s@#1\\endcsname\\csname %s@#1\\endcsname",
    "\\else\\textbf{??#1??}\\PackageWarning{ame_pp_macros}{Unknown pp key `#1'}\\fi}"), form, form, form)
  lines <- c(
    "% Generated by target ame_pp_macros of SelSWIDM-analysis (R/06_ame.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". Effects of s in percentage points (average marginal effects,"),
    "% 95 % simulation intervals); one key per statement, see the key column of reports/ame_pp.csv.",
    "% \\ppe{key}: estimate and interval; \\ppv{key}: estimate; \\ppci{key}: interval.",
    lookup("ppe"), lookup("ppv"), lookup("ppci"),
    "",
    as.vector(rbind(def("ppe", paste0(v, "~pp ", ci)), def("ppv", v), def("ppci", ci))))
  writeLines(lines, path, useBytes = TRUE)
  path
}


# figures in pp ----

# As plot_omega_gradient() and plot_twopart(), with the effects in pp and the
# simulation CIs.
# The designs' names from R/03_specification.R (A32; until then "main design,
# within bands of ω" and "ω fixed at 0 (separate design)", relabelled at export).
PP_DESIGNS <- c(design_name_2l("main"), design_name_2l("w0"))

# `labels`: the band (or bin) keys of the main design's rows (A32: the H_G bins).
ame_band_data <- function(ame_main, ame_w0, labels = OMEGA_BAND_LABELS) {
  d <- rbind(ame_w0[ame_w0$scope == "omega = 0", ],
             ame_main[ame_main$scope %in% labels, ])
  d$design <- factor(ifelse(d$scope == "omega = 0", PP_DESIGNS[2], PP_DESIGNS[1]), levels = PP_DESIGNS)
  d
}

# The look of the other print figures (Figure 9, B.8, 6): theme_minimal, text
# size 12, bold one-line axis titles, a titled legend on the right. Two viridis
# colours (A7, 27 Oct), not the yellow/purple pair that marks random vs
# selective contact reduction elsewhere.
# Since the figure audit (27 Oct): theme_selcor() and PAL_DESIGN from
# R/00_theme.R (the same two colours, mapped by level order: main design first).
pp_figure_look <- function(legend_title) {
  list(scale_colour_manual(values = unname(PAL_DESIGN)),
       labs(x = FIG_LABELS$omega_baseline, y = FIG_LABELS$effect_pp, colour = legend_title),
       theme_selcor(),
       theme(legend.key.height = unit(2.2, "lines")))
}

plot_omega_gradient_pp <- function(ame_main, ame_w0) {
  d <- ame_band_data(ame_main, ame_w0) %>% filter(part == "final")
  d$band <- factor(d$scope, levels = c("omega = 0", OMEGA_BAND_LABELS),
                   labels = c("ω = 0", OMEGA_BAND_DISPLAY))
  ggplot(d, aes(band, ame_pp, colour = design)) +
    geom_hline(yintercept = 0, colour = FIG_REF_COLOUR, linewidth = FIG_BAR_LINEWIDTH) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = FIG_BAR_LINEWIDTH) +
    geom_point(size = FIG_ESTIMATE_SIZE) +
    pp_figure_look("Design") +
    # next to the legend the seven band labels collide at the theme size: angled, not shrunk
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# Figure 2's panel titles name outcome and unit, and its y axis spells out
# percentage points (Leonard, 30 Oct). At 140 mm the three panels are about
# 29 mm wide, narrower than these titles even on two lines at 9 pt: the strips
# do not clip, so the two final-size titles reach about 2 mm past their panels
# into the space between them. Kept apart from FIG_LABELS, which every figure
# target depends on.
TWOPART_TITLES <- c(final       = "Final size (% infected),\nall runs",
                    takeoff     = "Take-off\nprobability (%)",
                    conditional = "Final size (% infected),\noutbreaks that took off")
TWOPART_Y      <- "Effect of contact selection\n(percentage points)"
# In each panel a dashed line at the omega = 0 batch's estimate, so that the
# main design's bands can be read against it (Hendrik, 30 Oct; A13)
TWOPART_REF_LABEL <- "ω = 0 batch"

# A32: the same figure by H_G bins (labels = HG_BAND_LABELS, display =
# HG_BAND_DISPLAY, x_title = HG_AXIS_TITLE); the defaults draw it by omega bands.
# ref_vjust lifts the reference line's label: by H_G, -1 keeps it 1 mm clear of
# the take-off panel's 0.35-0.65 interval (at -0.5, 0.4 mm at 400 %).
plot_twopart_pp <- function(ame_main, ame_w0, labels = OMEGA_BAND_LABELS, display = OMEGA_BAND_DISPLAY,
                            x_title = NULL, ref_vjust = -0.5) {
  d <- ame_band_data(ame_main, ame_w0, labels)
  d$band <- factor(d$scope, levels = c("omega = 0", labels),
                   labels = c("ω = 0", display))   # the same labels as before, now from one constant
  d$part <- factor(d$part, levels = names(TWOPART_TITLES), labels = TWOPART_TITLES)
  ref <- d[d$scope == "omega = 0", c("part", "ame_pp")]
  ggplot(d, aes(band, ame_pp, colour = design)) +
    geom_hline(yintercept = 0, colour = FIG_REF_COLOUR, linewidth = FIG_BAR_LINEWIDTH) +
    geom_hline(data = ref, aes(yintercept = ame_pp), colour = PAL_DESIGN[["comparison"]],
               linetype = "dashed", linewidth = FIG_BAR_LINEWIDTH) +
    geom_text(data = ref, aes(x = Inf, y = ame_pp), label = TWOPART_REF_LABEL, inherit.aes = FALSE,
              hjust = 1.05, vjust = ref_vjust, size = FIG_LABEL_SIZE, colour = PAL_DESIGN[["comparison"]]) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = FIG_BAR_LINEWIDTH) +
    geom_point(size = FIG_ESTIMATE_SIZE) +
    facet_wrap(~ part, nrow = 1) +
    pp_figure_look("Design") +
    labs(y = TWOPART_Y) +
    # seven band labels per panel collide at the theme size: angled, not shrunk;
    # facet titles at the theme's text size (A7b) are now theme_selcor()'s default
    theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.clip = "off") +
    if (is.null(x_title)) NULL else labs(x = x_title)
}

# x axis of the figures by H_G (A32): H with subscript G, bold like the other
# axis titles (plotmath ignores the theme's bold face, so bold() sets it).
HG_AXIS_TITLE <- expression(bold(H[G] ~ "at the outbreak's start"))
PREMISE_Y <- "Predicted final size (% infected)"

# The premise figure (A32, design check D1): predicted final size per condition
# in each H_G bin of the design with initial homophily, averaged over the bin's
# runs (premise_levels()), with 95 % simulation intervals; the design without
# (omega = 0) as two reference points at the left, set off by a dotted line.
plot_premise_levels <- function(levels) {
  d <- levels
  d$bin <- factor(d$bin, levels = c("omega = 0", HG_BAND_LABELS), labels = c("ω = 0", HG_BAND_DISPLAY))
  d$condition <- factor(d$condition, levels = names(PAL_CONDITION))
  dodge <- position_dodge(width = 0.45)
  ggplot(d, aes(bin, level, colour = condition)) +
    geom_vline(xintercept = 1.5, colour = FIG_REF_COLOUR, linewidth = FIG_BAR_LINEWIDTH, linetype = "dotted") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, linewidth = FIG_BAR_LINEWIDTH, position = dodge) +
    geom_point(size = FIG_ESTIMATE_SIZE, position = dodge) +
    scale_colour_manual(values = PAL_CONDITION) +
    labs(x = HG_AXIS_TITLE, y = PREMISE_Y, colour = FIG_LABELS$condition) +
    theme_selcor()
}
