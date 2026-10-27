# Model specification and the analyses built on it.
#
# Two changes to the published specification live here.
#
# 1. alpha enters as a natural spline, interacted with gamma. The observed
#    relationship between preferred clustering and outbreak size is
#    non-monotone -- it rises to a peak near alpha = 0.45 at low and moderate
#    infectivity and falls steeply above it at every infectivity -- which a
#    single slope cannot represent. alpha_bins_by_gamma() is the shape-free
#    check: it makes no assumption about functional form at all.
#
# 2. Interactions involving selective contact reduction (s) are screened on
#    significance (p < 0.001) and magnitude (|estimate| > 0.01 per SD of the
#    continuous variable) only, without the delta pseudo-R2 > 0.01 test the
#    structural interactions face. The s effect explains almost nothing in
#    variance terms (a model with s alone has pseudo-R2 = 0.000), so the R2
#    test removes every s interaction regardless of the evidence.
#    screen_s_interactions() applies the rule as a forward screen against the
#    final specification and is the record of which terms it admits.


ALPHA_SPLINE <- "ns(nb.alpha, df = 4)"

# Final specification, main design. The s interactions are the ones the
# forward screen admits against this base, in order (see screen_s_main).
MAIN_TERMS <- c(
  "nb.isselective", "nb.N", "nb.d", "nb.omega", "nb.gamma", "nb.sigma",
  ALPHA_SPLINE, paste0(ALPHA_SPLINE, ":nb.gamma"),
  "nb.N:nb.d", "nb.d:nb.gamma", "nb.omega:nb.gamma",
  "nb.isselective:nb.omega", "nb.isselective:nb.alpha", "nb.isselective:nb.N"
)

# Final specification, omega = 0 design. Terms involving omega are inestimable
# because omega is constant; s x gamma is the only s interaction admitted.
W0_TERMS <- c(
  "nb.isselective", "nb.N", "nb.d", "nb.gamma", "nb.sigma",
  ALPHA_SPLINE, paste0(ALPHA_SPLINE, ":nb.gamma"),
  "nb.N:nb.d", "nb.d:nb.gamma",
  "nb.isselective:nb.gamma"
)

# Base used inside strata of omega: no omega terms (omega is near-constant
# within a band) and no s interactions, so the s coefficient is the average
# effect of s within the band.
STRATUM_TERMS <- c(
  "nb.isselective", "nb.N", "nb.d", "nb.gamma", "nb.sigma",
  ALPHA_SPLINE, paste0(ALPHA_SPLINE, ":nb.gamma"),
  "nb.N:nb.d", "nb.d:nb.gamma"
)

CENTER_VARS <- c("nb.isselective", "nb.N", "nb.d", "nb.d1", "nb.alpha",
                 "nb.omega", "nb.gamma", "nb.sigma")

OMEGA_BANDS <- list(c(0, 0.05), c(0.05, 0.15), c(0.15, 0.35),
                    c(0.35, 0.65), c(0.65, 0.85), c(0.85, 1.01))
OMEGA_BAND_LABELS <- c("< 0.05", "0.05-0.15", "0.15-0.35",
                       "0.35-0.65", "0.65-0.85", "> 0.85")
# As printed in the figures: the top band is omega >= 0.85 (A7b, 27 Oct). The
# labels above stay as they are because they key the stored results.
OMEGA_BAND_DISPLAY <- sub("^> ", "≥ ", OMEGA_BAND_LABELS)
ALPHA_BANDS <- list(c(0, 0.2), c(0.2, 0.4), c(0.4, 0.6), c(0.6, 0.8), c(0.8, 1.01))
ALPHA_BAND_LABELS <- c("0.0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0")


# helpers ----

# Outcome of the dynamic-only designs and of the dynamic arm of a BOTH design.
DEFAULT_RESPONSE <- "net.dynamic.pct.rec"

make_formula <- function(terms, response = "net.dynamic.pct.rec") {
  as.formula(paste(response, "~", paste(terms, collapse = " + ")))
}

fit_quasi <- function(terms, data, response = "net.dynamic.pct.rec") {
  # The formula is built here and written into the call, so that its environment
  # holds `data`: ggeffects re-reads the raw predictors from there whenever the
  # model frame only holds the spline basis.
  f <- make_formula(terms, response)
  # This frame is stored (and hashed) with every model as the formula
  # environment; dropping `response` keeps it identical to the frame before the
  # argument existed, so the stored models of existing targets are unchanged.
  rm(response)
  environment(f) <- environment()
  eval(bquote(glm(.(f), family = quasibinomial, data = data)))
}

# Intercept-only model, the pseudo-R2 baseline.
fit_null <- function(data, response = "net.dynamic.pct.rec") {
  glm(reformulate("1", response), family = quasibinomial, data = data)
}

# Outcome columns stored in percent; as_proportion() rescales whichever exist.
OUTCOME_PCT_COLS <- c("net.dynamic.pct.rec", "net.static.pct.rec")

# Mean-centres the predictors so that main effects in a model with interactions
# describe the average case rather than the other variable at zero. Centring is
# a reparameterisation: predictions, interaction coefficients and fit are
# unchanged. Constant columns (omega in the omega = 0 design) centre to zero.
center_predictors <- function(data, vars = CENTER_VARS) {
  for (v in intersect(vars, names(data))) data[[v]] <- data[[v]] - mean(data[[v]])
  data
}

# Outcome expected on the 0-1 scale. Rescales the dynamic and, in a BOTH
# design, the static final size (delta.pct.rec stays in percentage points).
# Dynamic-only batches carry net.static.pct.rec as an all-NA logical column;
# only numeric columns are rescaled, so their data come back as before.
as_proportion <- function(data) {
  data %>% mutate(across(any_of(OUTCOME_PCT_COLS) & where(is.numeric), ~ .x / 100))
}

block_test <- function(full, reduced) {
  a <- anova(reduced, full, test = "F")
  # these p-values underflow double precision, so log10(p) is kept as well
  data.frame(df = a$Df[2], df_resid = a$`Resid. Df`[2], F = a$F[2], p = a$`Pr(>F)`[2],
             log10_p = pf(a$F[2], a$Df[2], a$`Resid. Df`[2], lower.tail = FALSE,
                          log.p = TRUE) / log(10))
}


# regression tables ----

# Fits a specification on centred predictors and returns everything a results
# table needs: the linear coefficients, joint F-tests for the spline blocks
# (eight spline coefficients are not readable individually), and pseudo-R2.
table_model <- function(terms, data, response = "net.dynamic.pct.rec") {
  dc <- center_predictors(data)
  # The returned model keeps fit_quasi()'s frame, and the lazy `data` argument
  # in it records this call verbatim; on the default outcome the call is kept
  # exactly as before so stored models of existing targets stay bit-identical.
  m  <- if (identical(response, DEFAULT_RESPONSE)) fit_quasi(terms, dc) else fit_quasi(terms, dc, response)
  m0 <- fit_null(dc, response)
  co <- as.data.frame(summary(m)$coefficients)
  co$term <- rownames(co)
  co <- co[!grepl("ns\\(", co$term), ]
  names(co)[1:4] <- c("estimate", "se", "t", "p")

  blocks <- NULL
  if (ALPHA_SPLINE %in% terms) {
    no_int   <- setdiff(terms, paste0(ALPHA_SPLINE, ":nb.gamma"))
    no_alpha <- setdiff(no_int, ALPHA_SPLINE)
    m_no_int   <- fit_quasi(no_int, dc, response)
    m_no_alpha <- fit_quasi(no_alpha, dc, response)
    blocks <- rbind(
      cbind(block = "alpha (spline and its interaction with gamma)",
            block_test(m, m_no_alpha)),
      cbind(block = "alpha x gamma (spline)", block_test(m, m_no_int))
    )
  }
  list(model = m, coefficients = co, blocks = blocks,
       pseudo_r2 = 1 - deviance(m) / deviance(m0), n = nrow(dc))
}


# screening record ----

# Forward screen: each round tests every remaining candidate against the base
# plus the terms already admitted, admits the one with the smallest p if it
# passes, and stops when none does. Testing candidates only one at a time
# against the base can admit terms that fail once the others are in the model
# (s x d did: p = 0.00014 alone, 0.0076 next to s x omega and s x alpha), so
# every admitted term here meets the rule in the final model. Returns each
# candidate's test from the last round it took part in.
#
# The magnitude test is applied per standard deviation of each continuous
# variable in the term (s stays 0/1). On raw units it would depend on the unit:
# s x N is -0.0005 per agent but -0.06 per SD of N, and N x d, which the
# original screen retained, is -0.002 per unit but about -0.07 per SD.
per_sd <- function(term, data) {
  vars <- strsplit(term, ":", fixed = TRUE)[[1]]
  prod(vapply(vars, function(v) if (v == "nb.isselective") 1 else sd(data[[v]]), numeric(1)))
}

screen_s_interactions <- function(data, base_terms, candidates, response = "net.dynamic.pct.rec") {
  m0 <- fit_null(data, response)
  r2 <- function(m) 1 - deviance(m) / deviance(m0)
  admitted <- character(0)
  out <- NULL
  round <- 0
  repeat {
    round <- round + 1
    remaining <- setdiff(candidates, admitted)
    if (length(remaining) == 0) break
    current <- c(base_terms, admitted)
    mb <- fit_quasi(current, data, response)
    tests <- do.call(rbind, lapply(remaining, function(tm) {
      m  <- fit_quasi(c(current, tm), data, response)
      co <- summary(m)$coefficients[tm, ]
      std <- co[1] * per_sd(tm, data)
      data.frame(term = tm, round = round, estimate = co[1], estimate_per_sd = std,
                 se = co[2], p = co[4], delta_r2 = r2(m) - r2(mb),
                 passes = unname(co[4] < 0.001 & abs(std) > 0.01))
    }))
    best <- tests[tests$passes, ]
    if (nrow(best) == 0) {
      out <- rbind(out, transform(tests, admitted = FALSE))
      break
    }
    pick <- best$term[which.min(best$p)]
    admitted <- c(admitted, pick)
    out <- rbind(out, transform(tests[tests$term == pick, ], admitted = TRUE))
  }
  out$passes <- NULL
  rownames(out) <- NULL
  out
}

S_CANDIDATES <- c("nb.isselective:nb.omega", "nb.isselective:nb.alpha",
                  "nb.isselective:nb.gamma", "nb.isselective:nb.N",
                  "nb.isselective:nb.d", "nb.isselective:nb.sigma")


# conjecture 2: the omega gradient ----

# Effect of s fitted separately within bands of omega. dvar lets the same
# function run on the preprint data, which predates the single nb.d weight.
omega_gradient <- function(data, dvar = "nb.d") {
  terms <- gsub("nb.d", dvar, STRATUM_TERMS, fixed = TRUE)
  rows <- do.call(rbind, lapply(seq_along(OMEGA_BANDS), function(i) {
    b <- OMEGA_BANDS[[i]]
    d <- data %>% filter(nb.omega >= b[1], nb.omega < b[2])
    co <- summary(fit_quasi(terms, d))$coefficients["nb.isselective", ]
    data.frame(band = OMEGA_BAND_LABELS[i], n = nrow(d),
               estimate = co[1], se = co[2], p = co[4])
  }))
  rows$share <- rows$n / sum(rows$n)
  pooled <- summary(fit_quasi(terms, data))$coefficients["nb.isselective", ]
  list(bands = rows,
       pooled = unname(pooled[1]),
       weighted_sum = sum(rows$share * rows$estimate),
       share_above_015 = sum(rows$share[3:6]))
}

# The omega = 0 design fitted with the same within-stratum specification, so
# its estimate sits on the same footing as the bands as the endpoint at omega 0.
omega_zero_endpoint <- function(data_w0) {
  co <- summary(fit_quasi(STRATUM_TERMS, data_w0))$coefficients["nb.isselective", ]
  data.frame(band = "omega = 0", n = nrow(data_w0),
             estimate = co[1], se = co[2], p = co[4])
}

# Is the connectivity exclusion balanced between the two arms within each band?
exclusion_balance <- function(data_complete, var, bands, labels) {
  do.call(rbind, lapply(seq_along(bands), function(i) {
    b <- bands[[i]]
    d <- data_complete %>% filter(.data[[var]] >= b[1], .data[[var]] < b[2]) %>%
      mutate(excluded = net.pathlength.pre.epidemic.av >= 100)
    by_arm <- d %>% group_by(nb.isselective) %>% summarise(x = mean(excluded), .groups = "drop")
    data.frame(band = labels[i], n = nrow(d),
               excluded_pct = 100 * mean(d$excluded),
               gap_pp = 100 * diff(by_arm$x[order(by_arm$nb.isselective)]))
  }))
}


# conjecture 3: the clustering clause ----

alpha_stratified_s <- function(data_filtered, data_complete) {
  terms <- c("nb.isselective", "nb.N", "nb.d", "nb.alpha", "nb.omega", "nb.gamma",
             "nb.sigma", "nb.N:nb.d", "nb.d:nb.gamma", "nb.omega:nb.gamma")
  do.call(rbind, lapply(seq_along(ALPHA_BANDS), function(i) {
    b  <- ALPHA_BANDS[[i]]
    d  <- data_filtered %>% filter(nb.alpha >= b[1], nb.alpha < b[2])
    dc <- data_complete %>% filter(nb.alpha >= b[1], nb.alpha < b[2])
    co <- summary(fit_quasi(terms, d))$coefficients["nb.isselective", ]
    data.frame(band = ALPHA_BAND_LABELS[i], n = nrow(d),
               estimate = co[1], se = co[2], p = co[4],
               excluded_pct = 100 * (1 - nrow(d) / nrow(dc)))
  }))
}

# s x alpha within the alpha range the connectivity exclusion leaves untouched.
# The 0.5 cut is where the exclusion begins; it was chosen after seeing that.
s_alpha_restricted <- function(data, cut = 0.5) {
  m <- fit_quasi(MAIN_TERMS, center_predictors(data %>% filter(nb.alpha < cut)))
  co <- summary(m)$coefficients["nb.isselective:nb.alpha", ]
  data.frame(estimate = co[1], se = co[2], t = co[3], p = co[4],
             df = df.residual(m), n = nrow(data %>% filter(nb.alpha < cut)))
}


# figure 3c: shape-free check ----

# alpha in bins, every other parameter at its mean, fitted separately within
# each gamma band. No functional form is imposed on alpha. `gammas` are the
# lower edges of the bands and `width` their width (Phase 3 samples gamma in
# [0.10, 0.20] only and uses bands of 0.025); `response` is the outcome, as a
# proportion. `covariates` are the linear adjustment terms (drop
# nb.isselective when the data hold one condition only).
alpha_bins_by_gamma <- function(data, gammas = seq(0.10, 0.35, 0.05), width = 0.05,
                                response = "net.dynamic.pct.rec",
                                covariates = c("nb.isselective", "nb.N", "nb.d", "nb.omega", "nb.sigma", "nb.gamma")) {
  f <- make_formula(c("ab", covariates), response)
  do.call(rbind, lapply(gammas, function(g0) {
    d <- data %>% filter(nb.gamma >= g0, nb.gamma < g0 + width) %>%
      mutate(ab = cut(nb.alpha, seq(0, 0.9, 0.1), include.lowest = TRUE)) %>%
      filter(!is.na(ab)) %>% mutate(ab = droplevels(ab))
    m <- glm(f, family = quasibinomial, data = d)
    nd <- d %>% group_by(ab) %>% summarise(alpha = mean(nb.alpha), n = n(), .groups = "drop") %>%
      mutate(nb.isselective = mean(d$nb.isselective), nb.N = mean(d$nb.N),
             nb.d = mean(d$nb.d), nb.omega = mean(d$nb.omega),
             nb.sigma = mean(d$nb.sigma), nb.gamma = g0 + width / 2)
    pr <- predict(m, nd, type = "link", se.fit = TRUE)
    nd %>% mutate(gamma_band = sprintf(if (width < 0.05) "%.3f-%.3f" else "%.2f-%.2f", g0, g0 + width),
                  fit = 100 * plogis(pr$fit),
                  lo  = 100 * plogis(pr$fit - 1.96 * pr$se.fit),
                  hi  = 100 * plogis(pr$fit + 1.96 * pr$se.fit)) %>%
      filter(n >= 100) %>%
      select(gamma_band, ab, alpha, n, fit, lo, hi)
  }))
}


# figures ----

plot_omega_gradient <- function(gradient, endpoint) {
  d <- rbind(gradient$bands[, c("band", "estimate", "se")],
             endpoint[, c("band", "estimate", "se")])
  d$band <- factor(d$band, levels = c("omega = 0", OMEGA_BAND_LABELS),
                   labels = c("ω = 0", OMEGA_BAND_DISPLAY))
  d$design <- ifelse(d$band == "ω = 0", "ω fixed at 0 (separate design)",
                     "main design, within bands of ω")
  ggplot(d, aes(band, estimate, colour = design)) +
    geom_hline(yintercept = 0, colour = "grey55") +
    geom_errorbar(aes(ymin = estimate - 1.96 * se, ymax = estimate + 1.96 * se),
                  width = 0.15, linewidth = 0.6) +
    geom_point(size = 2.8) +
    scale_colour_manual(values = setNames(c("#1B5E9B", "#C1272D"),
                                          c("main design, within bands of ω",
                                            "ω fixed at 0 (separate design)"))) +
    labs(x = expression("Baseline likelihood of ties similar in risk perception (" * omega * ")"),
         y = "Effect of selective contact
reduction (log-odds)", colour = NULL) +
    theme_minimal() +
    theme(legend.position = "bottom", text = element_text(size = 12),
          axis.title = element_text(face = "bold"))
}

# Legend labels name each batch with its number of runs, computed from the
# band fits (A7b: "main design" for the batch reported in the main text).
batch_label <- function(name, n) sprintf("%s (%s)", name, formatC(n, format = "d", big.mark = ","))

plot_omega_gradient_replication <- function(gradient_main, gradient_preprint) {
  batches <- c(batch_label("main design", sum(gradient_main$bands$n)),
               batch_label("earlier batch", sum(gradient_preprint$bands$n)))
  d <- rbind(cbind(gradient_main$bands, data = batches[1]),
             cbind(gradient_preprint$bands, data = batches[2]))
  d$band <- factor(d$band, levels = OMEGA_BAND_LABELS, labels = OMEGA_BAND_DISPLAY)
  ggplot(d, aes(band, estimate, colour = data, group = data)) +
    geom_hline(yintercept = 0, colour = "grey55") +
    geom_line(position = position_dodge(0.3), alpha = 0.6) +
    geom_errorbar(aes(ymin = estimate - 1.96 * se, ymax = estimate + 1.96 * se),
                  width = 0.13, position = position_dodge(0.3), linewidth = 0.6) +
    geom_point(position = position_dodge(0.3), size = 2.6) +
    scale_colour_manual(values = setNames(c("#1B5E9B", "#C1272D"), batches)) +
    labs(x = expression("Baseline likelihood of ties similar in risk perception (" * omega * ")"),
         y = "Effect of selective contact
reduction (log-odds)", colour = NULL) +
    theme_minimal() +
    theme(legend.position = "bottom", text = element_text(size = 12),
          axis.title = element_text(face = "bold"))
}

# With an `arm` column (Phase 3: static vs dynamic), the arms are drawn as line
# types within each gamma band; without one the figure is the single-arm
# version. (The arm mapping is added as a term rather than an argument so that
# the function frame -- stored in the plot as plot_env -- is unchanged.)
plot_alpha_bins_by_gamma <- function(bins) {
  ggplot(bins, aes(alpha, fit, colour = gamma_band, fill = gamma_band)) +
    (if ("arm" %in% names(bins)) aes(linetype = arm, group = interaction(gamma_band, arm))) +
    annotate("rect", xmin = 0.5, xmax = 0.9, ymin = -Inf, ymax = Inf,
             fill = "grey50", alpha = 0.08) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.6) +
    scale_colour_viridis_d(option = "plasma", end = 0.9, direction = -1) +
    scale_fill_viridis_d(option = "plasma", end = 0.9, direction = -1) +
    labs(x = expression("Preferred proportion of closed triads (" * alpha * ")"),
         y = "Final outbreak size (%)",
         colour = expression("Infectivity (" * gamma * ")"),
         fill = expression("Infectivity (" * gamma * ")")) +
    (if ("arm" %in% names(bins)) labs(linetype = "Network during outbreak")) +
    theme_minimal() +
    theme(legend.position = "right", text = element_text(size = 12),
          axis.title = element_text(face = "bold"))
}


# conjecture 2: take-off versus size given take-off ----
#
# Final outbreak size is bimodal (contained vs. widespread outbreaks, see
# Appendix B.1), so a single mean model -- and a Mann-Whitney test on medians --
# mixes two different quantities: whether the index case seeds a major
# outbreak at all, and how large a major outbreak becomes. The two-part
# decomposition fits them separately with the within-band specification
# (STRATUM_TERMS): a logistic model for take-off (final size above
# TAKEOFF_PCT) and the quasi-binomial size model on the take-off runs only.
# Added 8 Oct 2026 after the review of the omega = 0 results: at omega = 0 the
# harm of s is almost entirely a higher take-off probability, at high omega the
# protection is mostly in the size of outbreaks that do take off.

TAKEOFF_PCT <- 10

with_takeoff <- function(data, response = "net.dynamic.pct.rec") {
  data %>% mutate(takeoff = as.integer(.data[[response]] * 100 > TAKEOFF_PCT))
}

# s coefficient from the three models, for one data set (already a proportion)
twopart_s <- function(data, terms = STRATUM_TERMS, response = "net.dynamic.pct.rec") {
  d  <- with_takeoff(data, response)
  f  <- make_formula(terms, response)
  environment(f) <- environment()
  ft <- make_formula(terms, response = "takeoff")
  environment(ft) <- environment()
  m_all  <- eval(bquote(glm(.(f),  family = quasibinomial, data = d)))
  m_take <- eval(bquote(glm(.(ft), family = binomial,      data = d)))
  dt <- d %>% filter(takeoff == 1)
  m_cond <- eval(bquote(glm(.(f),  family = quasibinomial, data = dt)))
  pick <- function(m) summary(m)$coefficients["nb.isselective", ]
  a <- pick(m_all); t <- pick(m_take); k <- pick(m_cond)
  data.frame(n = nrow(d), n_takeoff = nrow(dt),
             p_takeoff_random    = mean(d$takeoff[d$nb.isselective == 0]),
             p_takeoff_selective = mean(d$takeoff[d$nb.isselective == 1]),
             size_given_takeoff_random    = 100 * mean(dt[[response]][dt$nb.isselective == 0]),
             size_given_takeoff_selective = 100 * mean(dt[[response]][dt$nb.isselective == 1]),
             b_all  = a[1], se_all  = a[2], p_all  = a[4],
             b_take = t[1], se_take = t[2], p_take = t[4],
             b_cond = k[1], se_cond = k[2], p_cond = k[4])
}

# Within bands of omega, main design.
omega_twopart <- function(data) {
  do.call(rbind, lapply(seq_along(OMEGA_BANDS), function(i) {
    b <- OMEGA_BANDS[[i]]
    d <- data %>% filter(nb.omega >= b[1], nb.omega < b[2])
    cbind(band = OMEGA_BAND_LABELS[i], twopart_s(d))
  }))
}

# The omega = 0 design, same specification: the endpoint of the gradient.
omega_zero_twopart <- function(data_w0) {
  cbind(band = "omega = 0", twopart_s(data_w0))
}

# Unadjusted take-off test for the omega = 0 design, to replace the
# Mann-Whitney test on medians in Section 6.4.2: a 2 x 2 chi-square on
# condition x take-off, plus the difference in take-off proportions.
takeoff_test <- function(data, response = "net.dynamic.pct.rec") {
  d  <- with_takeoff(data, response)
  tb <- table(selective = d$nb.isselective, takeoff = d$takeoff)
  ct <- chisq.test(tb, correct = FALSE)
  p  <- prop.table(tb, 1)[, "1"]
  list(table = tb, chisq = unname(ct$statistic), df = unname(ct$parameter),
       p = ct$p.value, p_takeoff_random = unname(p["0"]),
       p_takeoff_selective = unname(p["1"]), diff_pp = 100 * unname(p["1"] - p["0"]))
}

plot_twopart <- function(gradient_twopart, endpoint_twopart) {
  d <- rbind(endpoint_twopart, gradient_twopart)
  long <- rbind(
    data.frame(band = d$band, part = "final size (all runs)",      estimate = d$b_all,  se = d$se_all),
    data.frame(band = d$band, part = "P(outbreak takes off)",      estimate = d$b_take, se = d$se_take),
    data.frame(band = d$band, part = "size given take-off",        estimate = d$b_cond, se = d$se_cond))
  long$band <- factor(long$band, levels = c("omega = 0", OMEGA_BAND_LABELS),
                      labels = c("ω = 0", "< 0.05", "0.05–\n0.15", "0.15–\n0.35",
                                 "0.35–\n0.65", "0.65–\n0.85", "≥ 0.85"))
  long$part <- factor(long$part, levels = c("final size (all runs)", "P(outbreak takes off)", "size given take-off"))
  long$design <- ifelse(long$band == "ω = 0", "ω fixed at 0 (separate design)", "main design, within bands of ω")
  ggplot(long, aes(band, estimate, colour = design)) +
    geom_hline(yintercept = 0, colour = "grey55") +
    geom_errorbar(aes(ymin = estimate - 1.96 * se, ymax = estimate + 1.96 * se),
                  width = 0.15, linewidth = 0.6) +
    geom_point(size = 2.4) +
    facet_wrap(~ part, nrow = 1) +
    scale_colour_manual(values = setNames(c("#1B5E9B", "#C1272D"),
                                          c("main design, within bands of ω",
                                            "ω fixed at 0 (separate design)"))) +
    labs(x = expression("Baseline likelihood of ties similar in risk perception (" * omega * ")"),
         y = "Effect of selective contact\nreduction (log-odds)", colour = NULL) +
    theme_minimal() +
    theme(legend.position = "bottom", text = element_text(size = 12),
          axis.title = element_text(face = "bold"),
          axis.text.x = element_text(size = 8, lineheight = 0.85))
}


# tie turnover during the outbreak ----

# Ties dissolved (actively) and formed per agent during the epidemic, by
# condition, plus the s coefficient of the omega = 0 Model 2 once both turnover
# rates are added as covariates. Backs the Discussion sentence that the seeding
# effect at omega = 0 is not a matter of how much the network is rewired.
tie_turnover <- function(data, terms = W0_TERMS) {
  d <- data %>%
    mutate(broken_pa = net.dynamic.ties.broken.active.epidemic / nb.N,
           formed_pa = net.dynamic.ties.out.accepted.epidemic / nb.N)
  by_cond <- d %>% group_by(nb.isselective) %>%
    summarise(ties_broken_per_agent = mean(broken_pa),
              ties_formed_per_agent = mean(formed_pa), n = n(), .groups = "drop")
  m0 <- fit_quasi(terms, center_predictors(d))
  m1 <- fit_quasi(c(terms, "broken_pa", "formed_pa"), center_predictors(d))
  list(by_condition = as.data.frame(by_cond),
       b_s_without_turnover = unname(coef(m0)["nb.isselective"]),
       b_s_with_turnover    = unname(coef(m1)["nb.isselective"]),
       se_s_with_turnover   = unname(summary(m1)$coefficients["nb.isselective", 2]))
}


# spline degrees of freedom ----

# Why df = 4: deviance and pseudo-R2 of the final specification with the alpha
# spline at df = 3..6, main design. The text reports the smallest df after
# which the gain in pseudo-R2 is negligible.
spline_df_check <- function(data, dfs = 3:6, terms = MAIN_TERMS, response = "net.dynamic.pct.rec") {
  m0 <- fit_null(data, response)
  do.call(rbind, lapply(dfs, function(k) {
    tk <- gsub(ALPHA_SPLINE, sprintf("ns(nb.alpha, df = %d)", k), terms, fixed = TRUE)
    m  <- fit_quasi(tk, data, response)
    data.frame(df = k, deviance = deviance(m), pseudo_r2 = 1 - deviance(m) / deviance(m0),
               n_coef = length(coef(m)))
  }))
}


# screening record for the appendix ----

# The forward screen's record (screen_s_main / screen_s_w0) as a table with the
# per-SD estimate, p and delta R2 for every candidate, for Appendix B.
screen_table <- function(screen) {
  screen %>%
    mutate(term = gsub("nb.isselective:nb.", "s x ", term, fixed = TRUE)) %>%
    select(term, round, estimate, estimate_per_sd, se, p, delta_r2, admitted)
}


# preprint data ----

# The batch reported in the accepted extended abstract. It is the cached,
# already-wrangled merge, so nb.selective is "selective"/"random" rather than
# the raw "true"/"false", and it carries the older nb.d1/nb.d2 weights.
read_preprint_filtered <- function(path = "./data/preprint data/simulation-summary-filtered.csv") {
  read.csv(path) %>%
    mutate(nb.isselective = if_else(nb.selective == "selective", 1, 0))
}


# spec checks (A7b, 27 Oct 2026) ----
#
# Three numbers the manuscript printed without a scripted source, now targets
# collected in reports/spec_checks.csv (one row per quantity: estimate, SE,
# SD, p, n). All on the runs after the connectivity exclusion.

spec_row <- function(quantity, design, subset, statistic, estimate, se = NA, sd = NA, p = NA, n = NA) {
  data.frame(quantity = quantity, design = design, subset = subset, statistic = statistic,
             estimate = estimate, se = se, sd = sd, p = p, n = n)
}

# Pre-outbreak health-behaviour homophily (assortativity of risk perception
# before the outbreak) by s in the omega = 0 design. Networks whose
# assortativity is undefined (NaN) are dropped and counted.
pre_homophily_by_s <- function(data) {
  do.call(rbind, lapply(split(data, data$nb.isselective), function(d) {
    x <- d$net.assortativity.risk.perception.pre.epidemic
    ok <- is.finite(x)
    cbind(spec_row("pre-outbreak homophily (assortativity of risk perception)", "omega = 0",
                   if (d$nb.isselective[1] == 1) "selective" else "random", "mean",
                   mean(x[ok]), sd(x[ok]) / sqrt(sum(ok)), sd(x[ok]), NA, sum(ok)),
          undefined = sum(!ok))
  }))
}

# s x alpha with alpha entered linearly (quasi-binomial, predictors centred as
# in table_model()), with the structural interactions alpha x gamma, d x N,
# gamma x d and gamma x omega: (i) s x alpha as the only interaction with s,
# (ii) s x alpha together with s x omega and s x N. b, SE and p of s x alpha.
S_ALPHA_LINEAR_TERMS <- c("nb.isselective", "nb.N", "nb.d", "nb.alpha", "nb.omega", "nb.gamma", "nb.sigma",
                          "nb.alpha:nb.gamma", "nb.N:nb.d", "nb.d:nb.gamma", "nb.omega:nb.gamma")

s_alpha_linear_check <- function(data) {
  specs <- list("(i) s x alpha the only interaction with s" = "nb.isselective:nb.alpha",
                "(ii) s x alpha with s x omega and s x N" = c("nb.isselective:nb.alpha", "nb.isselective:nb.omega",
                                                              "nb.isselective:nb.N"))
  do.call(rbind, lapply(names(specs), function(k) {
    tm <- table_model(c(S_ALPHA_LINEAR_TERMS, specs[[k]]), data)
    co <- tm$coefficients["nb.isselective:nb.alpha", ]
    spec_row("s x alpha, alpha linear (log-odds)", "main", k, "b", co$estimate, co$se, NA, co$p, tm$n)
  }))
}

# Share of outbreaks that take off (final size > TAKEOFF_PCT %) and mean final
# size given take-off, main design and omega = 0 design, and the differences
# (omega = 0 minus main; z test for the share, Welch t test for the mean).
# Final sizes in percent, as stored.
takeoff_by_design_table <- function(main, w0) {
  one <- function(d, design) {
    to <- d$net.dynamic.pct.rec > TAKEOFF_PCT; y <- d$net.dynamic.pct.rec[to]; p <- mean(to)
    rbind(spec_row("share of outbreaks that take off (%)", design, "all runs", "share",
                   100 * p, 100 * sqrt(p * (1 - p) / length(to)), NA, NA, length(to)),
          spec_row("mean final size given take-off (%)", design, "take-off runs", "mean",
                   mean(y), sd(y) / sqrt(length(y)), sd(y), NA, length(y)))
  }
  a <- one(main, "main"); b <- one(w0, "omega = 0")
  ds <- b$estimate[1] - a$estimate[1]; se_s <- sqrt(a$se[1]^2 + b$se[1]^2)
  tt <- t.test(w0$net.dynamic.pct.rec[w0$net.dynamic.pct.rec > TAKEOFF_PCT],
               main$net.dynamic.pct.rec[main$net.dynamic.pct.rec > TAKEOFF_PCT])
  rbind(a, b,
        spec_row("share of outbreaks that take off (%)", "omega = 0 - main", "all runs", "difference (pp)",
                 ds, se_s, NA, 2 * pnorm(-abs(ds / se_s)), NA),
        spec_row("mean final size given take-off (%)", "omega = 0 - main", "take-off runs", "difference (pp)",
                 unname(diff(rev(tt$estimate))), unname(tt$stderr), NA, tt$p.value, NA))
}

write_spec_checks <- function(parts, path = "reports/spec_checks.csv") {
  out <- do.call(rbind, lapply(parts, function(x) x[c("quantity", "design", "subset", "statistic",
                                                      "estimate", "se", "sd", "p", "n")]))
  write.csv(out, path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}
