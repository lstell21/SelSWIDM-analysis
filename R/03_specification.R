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

# Structural interactions (A13, decision of 30 Oct). The regression
# specifications below take them from the switch `structural_terms`:
#   "fixed4": d x N, gamma x d, gamma x alpha (spline), gamma x omega -- the
#             current manuscript;
#   "screen": the ones structural_screen() admits (Q1 option B, rule fixed
#             30 Oct), read from STRUCTURAL_SCREEN_FILE, which the target
#             structural_screen_csv writes. Switch only after a tar_make() has
#             written the screen of the data in use; check_structural_terms
#             stops if the file and the screen of the current data differ.
# Default "fixed4" until the re-run data are in.
structural_terms <- "screen"
STRUCTURAL_SCREEN_FILE <- "reports/structural_screen.csv"
STRUCTURAL_FIXED4 <- c(paste0(ALPHA_SPLINE, ":nb.gamma"), "nb.N:nb.d", "nb.d:nb.gamma", "nb.omega:nb.gamma")

structural_from_screen <- function(path = STRUCTURAL_SCREEN_FILE) {
  if (!file.exists(path)) {
    stop("structural_terms = \"screen\" needs ", path, ": build it with \"fixed4\" first", call. = FALSE)
  }
  s <- read.csv(path)
  s$term[s$admitted]
}
STRUCTURAL <- switch(structural_terms,
                     fixed4 = STRUCTURAL_FIXED4,
                     screen = structural_from_screen(),
                     stop("structural_terms must be \"fixed4\" or \"screen\"", call. = FALSE))

# the terms without those involving `var` (omega in the omega = 0 design and
# within omega bands, alpha within alpha bands)
without_var <- function(terms, var) terms[!grepl(var, terms, fixed = TRUE)]

# Final specification, main design. The s interactions are the ones the
# forward screen admits against this base, in order (see screen_s_main): on
# the final data s x omega, s x alpha, s x N and s x d (A20, 9 Nov 2026;
# s x omega and s x alpha stay whatever the screen says, plan A7).
MAIN_TERMS <- c(
  "nb.isselective", "nb.N", "nb.d", "nb.omega", "nb.gamma", "nb.sigma",
  ALPHA_SPLINE, STRUCTURAL,
  "nb.isselective:nb.omega", "nb.isselective:nb.alpha", "nb.isselective:nb.N", "nb.isselective:nb.d"
)

# Final specification, omega = 0 design. Terms involving omega are inestimable
# because omega is constant. The s interactions are the ones the forward screen
# admits, in order (see screen_s_w0): on the final data s x d, s x gamma and
# s x alpha (A20, 9 Nov 2026).
W0_TERMS <- c(
  "nb.isselective", "nb.N", "nb.d", "nb.gamma", "nb.sigma",
  ALPHA_SPLINE, without_var(STRUCTURAL, "nb.omega"),
  "nb.isselective:nb.d", "nb.isselective:nb.gamma", "nb.isselective:nb.alpha"
)

# Base used inside strata of omega: no omega terms (omega is near-constant
# within a band) and no s interactions, so the s coefficient is the average
# effect of s within the band.
STRATUM_TERMS <- c(
  "nb.isselective", "nb.N", "nb.d", "nb.gamma", "nb.sigma",
  ALPHA_SPLINE, without_var(STRUCTURAL, "nb.omega")
)

# Inside bands of alpha (alpha_stratified_s(), the pp effects per band): alpha
# linear, no alpha interactions.
ALPHA_STRATUM_TERMS <- c("nb.isselective", "nb.N", "nb.d", "nb.alpha", "nb.omega", "nb.gamma",
                         "nb.sigma", without_var(STRUCTURAL, "nb.alpha"))

CENTER_VARS <- c("nb.isselective", "nb.N", "nb.d", "nb.d1", "nb.alpha",
                 "nb.omega", "nb.gamma", "nb.sigma")

OMEGA_BANDS <- list(c(0, 0.05), c(0.05, 0.15), c(0.15, 0.35),
                    c(0.35, 0.65), c(0.65, 0.85), c(0.85, 1.01))
OMEGA_BAND_LABELS <- c("< 0.05", "0.05-0.15", "0.15-0.35",
                       "0.35-0.65", "0.65-0.85", "> 0.85")
# As printed in the figures: the top band is omega >= 0.85 (A7b, 27 Oct). The
# labels above stay as they are because they key the stored results. Ranges
# with an en dash, as in every other figure label (figure audit, 27 Oct).
OMEGA_BAND_DISPLAY <- gsub("-", "\u2013", sub("^> ", "≥ ", OMEGA_BAND_LABELS), fixed = TRUE)
# Bins of H_G, the network's homophily in risk perception at the outbreak's
# start (A32, 25 Nov 2026), with the inner cut points of OMEGA_BANDS: the lowest
# bin takes every value below 0.05, negative ones included, the top bin every
# value from 0.85 (as hg_band in Claude Science's tie_mechanism.py). The labels
# key the stored results, so they differ from the omega bands' keys; printed,
# the bins read like the bands.
HG_VAR <- "net.assortativity.risk.perception.pre.epidemic"
HG_BANDS <- list(c(-Inf, 0.05), c(0.05, 0.15), c(0.15, 0.35), c(0.35, 0.65), c(0.65, 0.85), c(0.85, Inf))
HG_BAND_LABELS <- paste("H_G", OMEGA_BAND_LABELS)
HG_BAND_DISPLAY <- OMEGA_BAND_DISPLAY

# The term for the homophily the network has before the outbreak (A32): every
# figure and table label takes it from here, capitalised at label starts.
# Leonard decides the term with André on 27 Nov 2026; the default is "initial
# homophily".
TERM_INIT <- "initial homophily"
cap1 <- function(x) paste0(toupper(substring(x, 1, 1)), substring(x, 2))
# The two designs' names, the same in every figure and table the manuscript
# includes (A30, A32); _TEX for the LaTeX tables, bold_tex() for bold heads.
DESIGN_NAMES <- c(main = paste("with", TERM_INIT, "(ω from 0 to 1)"), w0 = paste("without", TERM_INIT, "(ω = 0)"))
DESIGN_NAMES_TEX <- c(main = paste("with", TERM_INIT, "($\\omega$ from 0 to 1)"),
                      w0 = paste("without", TERM_INIT, "($\\omega = 0$)"))
bold_tex <- function(x) sprintf("\\textbf{%s}", gsub("\\$([^$]*)\\$", "$\\\\boldsymbol{\\1}$", x))
# In figures on two lines: the term, then the range of omega.
design_name_2l <- function(design, cap = FALSE) {
  x <- sub(" (", "\n(", DESIGN_NAMES[[design]], fixed = TRUE)
  if (cap) cap1(x) else x
}
# Panel titles of the figures with both designs (Figures 1 and 3; until A32 in
# R/00_theme.R, where the main design's title was relabelled at export).
DESIGN_TITLES <- c(main = design_name_2l("main", cap = TRUE), w0 = design_name_2l("w0", cap = TRUE))

ALPHA_BANDS <- list(c(0, 0.2), c(0.2, 0.4), c(0.4, 0.6), c(0.6, 0.8), c(0.8, 1.01))
# The top band is labelled 0.8-0.9: the final batches draw alpha ~ U[0, 0.9]
# (A19, plan item 9). Its bounds stay [0.8, 1.01), so in the current batches
# (alpha up to 1) it still holds alpha 0.8-1.0 under that label.
ALPHA_BAND_LABELS <- c("0.0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-0.9")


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

  # Joint F tests: the spline with all its interactions, then each interaction
  # of the spline on its own (A19, plan item 5: the structural screen may admit
  # a second interaction of alpha besides gamma). With gamma only, the rows and
  # their labels are the ones before.
  blocks <- NULL
  if (ALPHA_SPLINE %in% terms) {
    ints <- terms[startsWith(terms, paste0(ALPHA_SPLINE, ":"))]
    with_of <- sub("^nb\\.", "", sub(paste0(ALPHA_SPLINE, ":"), "", ints, fixed = TRUE))
    no_alpha <- setdiff(terms, c(ALPHA_SPLINE, ints))
    blocks <- rbind(
      cbind(block = if (length(ints) == 0) "alpha (spline)" else
                      paste0("alpha (spline and its interaction", if (length(ints) > 1) "s", " with ",
                             paste(with_of, collapse = ", "), ")"),
            block_test(m, fit_quasi(no_alpha, dc, response))),
      do.call(rbind, lapply(seq_along(ints), function(i)
        cbind(block = paste0("alpha x ", with_of[i], " (spline)"),
              block_test(m, fit_quasi(setdiff(terms, ints[i]), dc, response))))))
  }
  list(model = m, coefficients = co, blocks = blocks,
       pseudo_r2 = 1 - deviance(m) / deviance(m0), n = nrow(dc))
}


# screening record ----

# Forward screen: each round tests every remaining candidate against the base
# plus the terms already admitted, admits the one with the smallest p if it
# passes, and stops when none does. Testing candidates only one at a time
# against the base can admit terms that fail once the others are in the model
# (on the earlier main batch s x d did: p = 0.00014 alone, 0.0076 next to
# s x omega and s x alpha; on the final data it passes in the fourth round), so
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

# Structural screen (Q1 option B; A13, rule fixed 30 Oct before the re-run
# data). Candidates: the 15 pairwise interactions of N, d, sigma, omega, gamma
# and alpha, alpha entering through the model's spline basis. Each candidate
# is added on its own to the main-effects model (all main effects including s,
# alpha as spline; quasi-binomial, predictors centred as in table_model()) and
# admitted if all three hold: p < 0.001 (F test for the spline terms, t test
# otherwise), |estimate| > 0.01 per SD of each continuous variable involved
# (not applied to spline terms), and a gain in pseudo-R2 above 0.01.
STRUCTURAL_VARS       <- c("nb.N", "nb.d", "nb.omega", "nb.gamma", "nb.sigma")   # as in the formula, so the
                                                                               # pairs read as R labels them
STRUCTURAL_CANDIDATES <- c(combn(STRUCTURAL_VARS, 2, paste, collapse = ":"),
                           paste0(ALPHA_SPLINE, ":", STRUCTURAL_VARS))
SCREEN_BASE_TERMS     <- c("nb.isselective", "nb.N", "nb.d", "nb.omega", "nb.gamma", "nb.sigma", ALPHA_SPLINE)

structural_screen <- function(data, candidates = STRUCTURAL_CANDIDATES, base_terms = SCREEN_BASE_TERMS) {
  dc <- center_predictors(data)
  m0 <- fit_null(dc)
  base <- fit_quasi(base_terms, dc)
  r2 <- function(m) 1 - deviance(m) / deviance(m0)
  out <- do.call(rbind, lapply(candidates, function(tm) {
    m <- fit_quasi(c(base_terms, tm), dc)
    spline <- startsWith(tm, ALPHA_SPLINE)
    if (spline) {
      bt <- block_test(m, base)
      res <- data.frame(df = bt$df, F = bt$F, estimate = NA_real_, estimate_per_sd = NA_real_,
                        p = bt$p, log10_p = bt$log10_p)
    } else {
      co <- summary(m)$coefficients[setdiff(names(coef(m)), names(coef(base))), ]
      res <- data.frame(df = 1, F = unname(co[3]^2), estimate = unname(co[1]),
                        estimate_per_sd = unname(co[1]) * per_sd(tm, dc), p = unname(co[4]),
                        log10_p = (log(2) + pt(-abs(co[3]), df.residual(m), log.p = TRUE)) / log(10))
    }
    cbind(candidate = gsub("nb.", "", sub(ALPHA_SPLINE, "alpha", tm, fixed = TRUE), fixed = TRUE),
          term = tm, res, gain_r2 = r2(m) - r2(base))
  }))
  out$candidate <- gsub(":", " x ", out$candidate, fixed = TRUE)
  out$pass_p    <- out$p < 0.001
  out$pass_size <- is.na(out$estimate_per_sd) | abs(out$estimate_per_sd) > 0.01   # not applied to spline terms
  out$pass_gain <- out$gain_r2 > 0.01
  out$admitted  <- out$pass_p & out$pass_size & out$pass_gain
  out$in_fixed4 <- out$term %in% STRUCTURAL_FIXED4
  rownames(out) <- NULL
  out
}

write_structural_screen <- function(screen, path = STRUCTURAL_SCREEN_FILE) {
  write.csv(screen, path, row.names = FALSE)
  path
}

# With structural_terms = "screen", the terms in use must be the ones the
# screen of the current data admits (the file is read when the pipeline is
# defined, the screen computed when it runs).
check_structural_terms <- function(screen, mode = structural_terms, in_use = STRUCTURAL) {
  admitted <- screen$term[screen$admitted]
  if (mode == "screen" && !setequal(admitted, in_use)) {
    stop("structural terms in use (", paste(in_use, collapse = ", "), ") differ from the screen of the current data (",
         paste(admitted, collapse = ", "), "): run tar_make() again", call. = FALSE)
  }
  data.frame(mode = mode, in_use = paste(in_use, collapse = " + "), admitted = paste(admitted, collapse = " + "))
}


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

# The same exclusion for every batch in alpha bins of width 0.1 (A11, Leonard
# 30 Oct), closed on the right as in R/05_mechanism.R: [0, 0.1], (0.1, 0.2],
# ... (0.9, 1]. `batches` is a named list of complete (unfiltered) run tables
# with nb.alpha, net.pathlength.pre.epidemic.av and nb.isselective or
# nb.selective; NULL entries (no data) are skipped. gap_pp as in
# exclusion_balance(): selective - random, in pp.
EXCLUSION_BATCHES      <- c(main = "main design", w0 = "omega = 0", paired = "paired batch",
                            tie1 = "first tie-level batch", tie2 = "second tie-level batch")
EXCLUSION_ALPHA_BREAKS <- round(seq(0, 1, 0.1), 1)
EXCLUSION_BINS         <- paste0("a", 0:9)

exclusion_alpha_bins <- function(batches) {
  out <- do.call(rbind, lapply(names(batches), function(b) {
    d <- batches[[b]]
    if (is.null(d)) return(NULL)
    sel <- if ("nb.isselective" %in% names(d)) d$nb.isselective == 1 else as.character(d$nb.selective) == "selective"
    bin <- cut(d$nb.alpha, EXCLUSION_ALPHA_BREAKS, labels = EXCLUSION_BINS, include.lowest = TRUE)
    excluded <- d$net.pathlength.pre.epidemic.av >= 100
    do.call(rbind, lapply(seq_along(EXCLUSION_BINS), function(i) {
      k <- !is.na(bin) & bin == EXCLUSION_BINS[i]
      data.frame(batch = b, bin = EXCLUSION_BINS[i],
                 alpha_from = EXCLUSION_ALPHA_BREAKS[i], alpha_to = EXCLUSION_ALPHA_BREAKS[i + 1],
                 n = sum(k), excluded = sum(excluded[k]), excluded_pct = 100 * mean(excluded[k]),
                 gap_pp = 100 * (mean(excluded[k & sel]) - mean(excluded[k & !sel])))
    }))
  }))
  rownames(out) <- NULL
  out
}

# Where the alpha bins of the binned analyses (alpha_bins_by_gamma(): Figures
# S11 and 4) end (option b, Leonard 2 Nov): max(nb.alpha) of the batch rounded
# to 0.1, at most 0.9 (above 0.9 too few networks stay connected). 0.9 for the
# current batches (max about 0.9999) and for alpha ~ U[0, 0.9]; 0.7 for
# alpha ~ U[0, 0.7]. A narrower alpha range then needs no code change.
alpha_bin_end <- function(alpha) min(0.9, round(max(alpha), 1))

# The shaded region of every shaded alpha figure: Figures 3, 4, S11 and the
# mechanism figures (rule fixed 1 Nov, before any re-run data; to the panel
# edge, option b of 2 Nov): from the lower edge of the first 0.1 bin whose
# exclusion share in that batch exceeds 5 %, to the right edge of the panel
# (to = Inf). end: alpha_bin_end() of the batch, where its alpha bins stop (NA
# for batches without binned figures, i.e. not in `ends`). share_from and
# share_below: the exclusion shares of that bin and of the bin below it.
SHADE_MIN_PCT <- 5

shading_bounds <- function(tab, ends, batches = unique(tab$batch)) {
  do.call(rbind, lapply(batches, function(b) {
    d <- tab[tab$batch == b, ]
    i <- which(d$excluded_pct > SHADE_MIN_PCT)[1]
    if (is.na(i)) stop("shading: no alpha bin of batch ", b, " exceeds ", SHADE_MIN_PCT, " % excluded", call. = FALSE)
    data.frame(batch = b, from = d$alpha_from[i], to = Inf,
               end = if (b %in% names(ends)) ends[[b]] else NA_real_, share_from = d$excluded_pct[i],
               share_below = if (i > 1) d$excluded_pct[i - 1] else NA_real_)
  }))
}

# c(from, to) of one batch, for the plot functions
shade_of <- function(shading, batch) unlist(shading[shading$batch == batch, c("from", "to")])

# The 0.1 bins pooled into wider bands (by run counts), e.g. the 0.2-wide
# bands of Table S4 with `width` = 2 bins.
exclusion_pool <- function(tab, batch, width = 2) {
  d <- tab[tab$batch == batch, ]
  g <- (seq_len(nrow(d)) - 1) %/% width
  data.frame(alpha_from = tapply(d$alpha_from, g, min), alpha_to = tapply(d$alpha_to, g, max),
             n = tapply(d$n, g, sum), excluded_pct = 100 * tapply(d$excluded, g, sum) / tapply(d$n, g, sum),
             row.names = NULL)
}

# Connected runs that the binned figures leave out: alpha_bins_by_gamma() cuts
# alpha at seq(0, 0.9, 0.1), so runs with alpha > 0.9 fall outside every bin.
# Per gamma band of the figure (lower edges `gammas`, width `width`, labels as
# in alpha_bins_by_gamma()); n_band = connected runs in the band.
alpha_above_last_bin <- function(data_filtered, gammas, width, figure) {
  if (is.null(data_filtered)) return(NULL)
  in_band <- lapply(gammas, function(g0) data_filtered$nb.gamma >= g0 & data_filtered$nb.gamma < g0 + width)
  data.frame(figure = figure,
             gamma_band = sprintf(if (width < 0.05) "%.3f-%.3f" else "%.2f-%.2f", gammas, gammas + width),
             n_band = vapply(in_band, sum, integer(1)),
             n_above = vapply(in_band, function(k) sum(k & data_filtered$nb.alpha > 0.9), integer(1)))
}

write_exclusion_csv <- function(tab, path = "reports/exclusion_by_alpha.csv") {
  write.csv(cbind(batch_name = unname(EXCLUSION_BATCHES[tab$batch]), tab), path, row.names = FALSE)
  path
}

# reports/exclusion_macros.tex in the style of mechanism_macros.tex: \excl{key}
# prints the value; an unknown key prints ??key?? and warns.
write_exclusion_macros <- function(tab, above, shading = NULL, path = "reports/exclusion_macros.tex") {
  tab <- tab[tab$n > 0, ]   # no key for a bin without simulated networks (alpha > 0.9 in the final batches; A24)
  vals <- setNames(sprintf("%.1f", tab$excluded_pct), paste(tab$batch, tab$bin, sep = "-"))
  if (!is.null(above)) {
    key <- ifelse(above$figure == "Figure S11", "s11", "fig4")
    vals <- c(vals,
              setNames(sprintf("\\num{%d}", above$n_above), paste0("above09-", key, "-", above$gamma_band)),
              setNames(sprintf("\\num{%d}", as.integer(tapply(above$n_above, key, sum)[unique(key)])),
                       paste0("above09-", unique(key))))
  }
  if (!is.null(shading)) {
    ends <- shading[!is.na(shading$end), ]
    vals <- c(vals,
              setNames(sprintf("%.1f", shading$from), paste0("shade-", shading$batch)),
              setNames(sprintf("%.1f", ends$end), paste0("shade-end-", ends$batch)),
              setNames(sprintf("%.1f", shading$share_from), paste0("shade-share-", shading$batch)),
              setNames(sprintf("%.1f", shading$share_below), paste0("shade-below-", shading$batch)))
  }
  p <- "paired" %in% tab$batch   # the paired batch and its Figure 4: scope "all" only (A37)
  lines <- c(
    "% Generated by target exclusion_macros of SelSWIDM-analysis (R/03_specification.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". Share of simulated networks excluded as disconnected",
           " (net.pathlength.pre.epidemic.av >= 100), in %."),
    paste0("% Keys <batch>-<bin>: batches main, w0 (omega = 0), ", if (p) "paired, ",
           "tie1, tie2 (first and second tie-level batch);"),
    "% bins a0 = alpha [0, 0.1], a1 = (0.1, 0.2], ..., a9 = (0.9, 1]. One decimal (sprintf %.1f), no % sign.",
    "% A bin without simulated networks has no key (alpha <= 0.9 in the final batches: no a9 keys).",
    if (p) "% Keys above09-s11-<gamma band>, above09-fig4-<gamma band> and the totals above09-s11, above09-fig4:" else
      "% Keys above09-s11-<gamma band> and the total above09-s11:",
    paste0("% connected runs with alpha > 0.9, which the alpha bins of ", if (p) "Figures S11 and 4" else "Figure S11",
           " leave out, in \\num{}."),
    paste0("% Keys shade-<batch> (main, w0, ", if (p) "paired, ", "tie1, tie2): where the shaded alpha region of Figures 3, ",
           if (p) "4, ", "S11 and the"),
    "% mechanism figures (tie1) starts: the first 0.1 bin with more than 5 % excluded; it runs to the panel edge.",
    paste0("% shade-end-<batch> (main, w0", if (p) ", paired", "): where the alpha bins of ",
           if (p) "Figures S11 and 4" else "Figure S11", " end. One decimal."),
    "% shade-share-<batch>, shade-below-<batch>: the exclusion share of that bin and of the bin below it.",
    "% \\excl{key}: the value. An unknown key prints ??key?? and warns.",
    paste0("\\providecommand{\\excl}[1]{\\ifcsname excl@#1\\endcsname\\csname excl@#1\\endcsname",
           "\\else\\textbf{??#1??}\\PackageWarning{exclusion_macros}{Unknown exclusion key `#1'}\\fi}"),
    "",
    sprintf("\\expandafter\\def\\csname excl@%s\\endcsname{%s}", names(vals), vals))
  writeLines(lines, path, useBytes = TRUE)
  path
}

# Run counts of every batch for the text (A19, plan item 8; the table "Batch
# sizes and run counts in the text" of the analysis plan): from the complete
# run tables (`batches`, as exclusion_alpha_bins(); excluded = path length at
# onset >= 100), the main design's analyzed runs by s, the share of its runs
# with omega >= 0.15 (gradient_main) and the restricted refit (s_alpha_below_cut).
batch_counts <- function(batches) {
  do.call(rbind, lapply(names(Filter(Negate(is.null), batches)), function(b) {
    d <- batches[[b]]
    per_n <- unique(as.vector(table(d$nb.N)))
    if (length(per_n) != 1) warning("batch_macros: ", b, " has different run counts per N: ",
                                    paste(per_n, collapse = ", "), call. = FALSE)
    excluded <- sum(d$net.pathlength.pre.epidemic.av >= 100)
    data.frame(batch = b, n_levels = length(unique(d$nb.N)), per_n = if (length(per_n) == 1) per_n else NA_real_,
               runs = nrow(d), excluded = excluded, excluded_pct = 100 * excluded / nrow(d), analyzed = nrow(d) - excluded)
  }))
}

write_batch_macros <- function(batches, main_filtered, gradient, restricted, path = "reports/batch_macros.tex") {
  cnt <- batch_counts(batches)
  num <- function(x) ifelse(is.na(x), "??", sprintf("\\num{%d}", as.integer(round(x))))
  pct <- function(x) sprintf("%.1f", x)
  sel <- tolower(as.character(main_filtered$nb.selective)) %in% c("true", "selective")
  vals <- c(
    setNames(num(cnt$per_n), paste0(cnt$batch, "-perN")),
    setNames(num(cnt$runs), paste0(cnt$batch, "-runs")),
    setNames(num(cnt$excluded), paste0(cnt$batch, "-excluded")),
    setNames(pct(cnt$excluded_pct), paste0(cnt$batch, "-excluded-pct")),
    setNames(num(cnt$analyzed), paste0(cnt$batch, "-analyzed")),
    "main-selective" = num(sum(sel)), "main-selective-pct" = pct(100 * mean(sel)),
    "main-random" = num(sum(!sel)), "main-random-pct" = pct(100 * mean(!sel)),
    "main-omega015-pct" = pct(100 * gradient$share_above_015),
    "main-restricted-n" = num(restricted$n), "main-restricted-cut" = sprintf("%.1f", restricted$cut))
  vals <- vals[order(match(sub("-.*$", "", names(vals)), names(batches)))]
  lines <- c(
    "% Generated by target batch_macros of SelSWIDM-analysis (R/03_specification.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". Run counts of the batches (the plan's table \"Batch sizes and run counts",
           " in the text\")."),
    "% Keys <batch>-perN (runs per network size), -runs, -excluded (disconnected at onset: path length >= 100),",
    paste0("% -excluded-pct (one decimal, no % sign), -analyzed; batches main, w0 (omega = 0), ",
           if ("paired" %in% cnt$batch) "paired, ", "tie1, tie2."),   # paired: scope "all" only (A37)
    "% main-selective / main-random (analyzed runs of the main design by s) with -pct; main-omega015-pct (share of",
    "% analyzed main-design runs with omega >= 0.15); main-restricted-n and main-restricted-cut (refit of Model 2 at",
    "% alpha < the shading boundary). Counts in \\num{}.",
    "% \\batch{key}: the value. An unknown key prints ??key?? and warns.",
    paste0("\\providecommand{\\batch}[1]{\\ifcsname batch@#1\\endcsname\\csname batch@#1\\endcsname",
           "\\else\\textbf{??#1??}\\PackageWarning{batch_macros}{Unknown batch key `#1'}\\fi}"),
    "",
    sprintf("\\expandafter\\def\\csname batch@%s\\endcsname{%s}", names(vals), vals))
  writeLines(lines, path, useBytes = TRUE)
  path
}

# reports/exclusion_by_alpha_table.tex: a booktabs tabular for the supplement
# (\input inside a table environment; the caption gives the unit, %).
# The table's columns: A35 dropped the paired batch (no longer in the supplement,
# M115); exclusion_by_alpha and exclusion_by_alpha.csv still hold it.
EXCLUSION_TABLE_BATCHES <- c("main", "w0", "tie1", "tie2")
EXCLUSION_TABLE_HEADS <- c(main = bold_tex(cap1(DESIGN_NAMES_TEX[["main"]])), w0 = bold_tex(cap1(DESIGN_NAMES_TEX[["w0"]])),
                           tie1 = "\\textbf{Tie-level 1}", tie2 = "\\textbf{Tie-level 2}")

write_exclusion_table <- function(tab, path = "reports/exclusion_by_alpha_table.tex") {
  batches <- intersect(EXCLUSION_TABLE_BATCHES, unique(tab$batch))
  tab <- tab[tab$batch %in% batches, ]
  # bins without simulated networks in any batch are left out (alpha > 0.9 in the final batches; A24); a bin
  # empty in one batch only shows "--" there
  used <- which(vapply(seq_along(EXCLUSION_BINS), function(i) any(tab$n[tab$bin == EXCLUSION_BINS[i]] > 0), logical(1)))
  rows <- vapply(used, function(i) {
    cells <- vapply(batches, function(b) {
      r <- tab[tab$batch == b & tab$bin == EXCLUSION_BINS[i], ]
      if (nrow(r) == 0 || r$n == 0) "--" else sprintf("%.1f", r$excluded_pct)
    }, "")
    paste0(sprintf("$%.1f$--$%.1f$", EXCLUSION_ALPHA_BREAKS[i], EXCLUSION_ALPHA_BREAKS[i + 1]), " & ",
           paste(cells, collapse = " & "), " \\\\")
  }, "")
  lines <- c(
    "% Generated by target exclusion_table of SelSWIDM-analysis (R/03_specification.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". Share of simulated networks excluded as disconnected, in %,",
           " by alpha bin (first bin [0, 0.1], then (a, a + 0.1]); one decimal."),
    "% Tie-level 1 and 2: the first and the second tie-level batch. Needs booktabs.",
    paste0("\\begin{tabular}{l ", paste(rep("r", length(batches)), collapse = " "), "}"),
    "    \\toprule",
    paste0("    \\textbf{Band of $\\alpha$} & ",
           paste(sprintf("\\multicolumn{1}{c}{%s}", EXCLUSION_TABLE_HEADS[batches]), collapse = " & "), " \\\\"),
    "    \\midrule",
    paste0("    ", rows),
    "    \\bottomrule",
    "\\end{tabular}")
  writeLines(lines, path, useBytes = TRUE)
  path
}


# conjecture 3: the clustering clause ----

alpha_stratified_s <- function(data_filtered, data_complete) {
  terms <- ALPHA_STRATUM_TERMS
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
# The cut follows the shading rule (A19, plan item 9, decision D5): the
# networks strictly below the shaded region, alpha < the lower edge of the
# first 0.1 bin of alpha with more than 5 % excluded (shading_bounds()$from).
# The earlier fixed 0.5 was chosen after seeing where the exclusion began.
s_alpha_restricted <- function(data, cut) {
  d <- data %>% filter(nb.alpha < cut)
  m <- fit_quasi(MAIN_TERMS, center_predictors(d))
  co <- summary(m)$coefficients["nb.isselective:nb.alpha", ]
  data.frame(estimate = co[1], se = co[2], t = co[3], p = co[4], df = df.residual(m), n = nrow(d), cut = cut)
}


# figure 3c: shape-free check ----

# alpha in bins, every other parameter at its mean, fitted separately within
# each gamma band. No functional form is imposed on alpha. `gammas` are the
# lower edges of the bands and `width` their width (Phase 3 samples gamma in
# [0.10, 0.20] only and uses bands of 0.025); `response` is the outcome, as a
# proportion. `covariates` are the linear adjustment terms (drop
# nb.isselective when the data hold one condition only).
# The bins end at `alpha_end` (alpha_bin_end(): 0.9 for the current batches
# and for alpha ~ U[0, 0.9]).
alpha_bins_by_gamma <- function(data, gammas = seq(0.10, 0.35, 0.05), width = 0.05,
                                response = "net.dynamic.pct.rec",
                                covariates = c("nb.isselective", "nb.N", "nb.d", "nb.omega", "nb.sigma", "nb.gamma"),
                                alpha_end = alpha_bin_end(data$nb.alpha)) {
  f <- make_formula(c("ab", covariates), response)
  breaks <- seq(0, alpha_end, 0.1)
  do.call(rbind, lapply(gammas, function(g0) {
    d <- data %>% filter(nb.gamma >= g0, nb.gamma < g0 + width) %>%
      mutate(ab = cut(nb.alpha, breaks, include.lowest = TRUE)) %>%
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
  # log-odds version of Figure 2's first panel (not in the manuscript); looks
  # as the pp figures, R/00_theme.R
  ggplot(d, aes(band, estimate, colour = design)) +
    geom_hline(yintercept = 0, colour = FIG_REF_COLOUR, linewidth = FIG_BAR_LINEWIDTH) +
    geom_errorbar(aes(ymin = estimate - 1.96 * se, ymax = estimate + 1.96 * se),
                  width = 0.15, linewidth = FIG_BAR_LINEWIDTH) +
    geom_point(size = FIG_ESTIMATE_SIZE) +
    scale_colour_manual(values = setNames(unname(PAL_DESIGN),
                                          c("main design, within bands of ω",
                                            "ω fixed at 0 (separate design)"))) +
    labs(x = FIG_LABELS$omega_baseline, y = FIG_LABELS$effect_logodds, colour = "Design") +
    theme_selcor() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# With an `arm` column (Phase 3: static vs dynamic), the arms are drawn as line
# types within each gamma band; without one the figure is the single-arm
# version. (The arm mapping is added as a term rather than an argument so that
# the function frame -- stored in the plot as plot_env -- is unchanged.)
# Colours: scale_gamma() (R/00_theme.R); `anchored_gamma = TRUE` gives each band
# the colour of its midpoint on the main design's gamma scale, FALSE spreads
# the palette over the bands shown (the 0.10-0.20 batches). Linetypes of the
# arms fixed by name (LINETYPE_ARM). `shade`: c(from, to) of the batch
# (shade_of(shading, batch)); NULL draws no shaded region.
plot_alpha_bins_by_gamma <- function(bins, anchored_gamma = TRUE, shade = NULL) {
  bands <- if (is.factor(bins$gamma_band)) levels(droplevels(bins$gamma_band)) else
    sort(unique(as.character(bins$gamma_band)))
  ggplot(bins, aes(alpha, fit, colour = gamma_band, fill = gamma_band)) +
    (if ("arm" %in% names(bins)) aes(linetype = arm, group = interaction(gamma_band, arm))) +
    (if (!is.null(shade)) exclusion_shade(shade[[1]], shade[[2]])) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = FIG_CI_ALPHA, colour = NA) +
    geom_line(linewidth = FIG_LINEWIDTH) + geom_point(size = FIG_POINT_SIZE) +
    scale_gamma(bands, labels = band_display(bands), anchored = anchored_gamma) +
    (if ("arm" %in% names(bins)) scale_linetype_manual(values = LINETYPE_ARM)) +
    labs(x = FIG_LABELS$alpha,
         y = FIG_LABELS$size,
         colour = FIG_LABELS$gamma,
         fill = FIG_LABELS$gamma) +
    (if ("arm" %in% names(bins)) labs(linetype = "Network during outbreak")) +
    theme_selcor()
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
# The threshold is an argument (A19, plan item 6, decision D4): the paper uses
# 10 %; the supplement repeats the decomposition at TAKEOFF_SENSITIVITY_PCT.
TAKEOFF_SENSITIVITY_PCT <- c(5, 20)

with_takeoff <- function(data, response = "net.dynamic.pct.rec", takeoff_pct = TAKEOFF_PCT) {
  data %>% mutate(takeoff = as.integer(.data[[response]] * 100 > takeoff_pct))
}

# s coefficient from the three models, for one data set (already a proportion)
twopart_s <- function(data, terms = STRATUM_TERMS, response = "net.dynamic.pct.rec", takeoff_pct = TAKEOFF_PCT) {
  d  <- with_takeoff(data, response, takeoff_pct)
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
omega_twopart <- function(data, takeoff_pct = TAKEOFF_PCT) {
  do.call(rbind, lapply(seq_along(OMEGA_BANDS), function(i) {
    b <- OMEGA_BANDS[[i]]
    d <- data %>% filter(nb.omega >= b[1], nb.omega < b[2])
    cbind(band = OMEGA_BAND_LABELS[i], twopart_s(d, takeoff_pct = takeoff_pct))
  }))
}

# The omega = 0 design, same specification: the endpoint of the gradient.
omega_zero_twopart <- function(data_w0, takeoff_pct = TAKEOFF_PCT) {
  cbind(band = "omega = 0", twopart_s(data_w0, takeoff_pct = takeoff_pct))
}

# Unadjusted take-off test for the omega = 0 design, to replace the
# Mann-Whitney test on medians in Section 6.4.2: a 2 x 2 chi-square on
# condition x take-off, plus the difference in take-off proportions, selective
# - random, with its 95 % Wald interval (prop.test() without continuity
# correction; at thousands of runs per condition Wald is adequate; A19, plan
# item 6).
takeoff_test <- function(data, response = "net.dynamic.pct.rec", takeoff_pct = TAKEOFF_PCT) {
  d  <- with_takeoff(data, response, takeoff_pct)
  tb <- table(selective = d$nb.isselective, takeoff = d$takeoff)
  ct <- chisq.test(tb, correct = FALSE)
  p  <- prop.table(tb, 1)[, "1"]
  ci <- suppressWarnings(prop.test(tb[c("1", "0"), c("1", "0")], correct = FALSE))$conf.int
  list(table = tb, chisq = unname(ct$statistic), df = unname(ct$parameter),
       p = ct$p.value, p_takeoff_random = unname(p["0"]),
       p_takeoff_selective = unname(p["1"]), diff_pp = 100 * unname(p["1"] - p["0"]),
       diff_lo_pp = 100 * ci[1], diff_hi_pp = 100 * ci[2], diff_interval = "Wald")
}

# Supplement (A19, plan item 6, decision D4): the AMEs of the two-part
# decomposition (take-off and size given take-off) within the omega bands of
# the main design and at omega = 0, at each threshold of `pcts`; and the
# reading rule of the plan (A5): a 10 % take-off AME whose interval excludes 0
# is reversed when, at 5 % or 20 %, its interval excludes 0 with the other sign.
takeoff_sensitivity <- function(main, w0, ame_main, ame_w0, pcts = TAKEOFF_SENSITIVITY_PCT) {
  rows <- do.call(rbind, lapply(pcts, function(pct) {
    rbind(ame_omega_bands(main, "main", parts = c("takeoff", "conditional"), pooled = FALSE, takeoff_pct = pct),
          if (!is.null(w0)) twopart_ame_rows(w0, "omega0", "omega = 0", pct)) %>%
      mutate(takeoff_pct = pct)
  }))
  ten <- rbind(ame_main, ame_w0) %>% filter(part %in% c("takeoff", "conditional"), scope %in% unique(rows$scope)) %>%
    mutate(takeoff_pct = TAKEOFF_PCT)
  takeoff_reversal(bind_rows(ten, rows) %>% select(design, scope, part, takeoff_pct, b_model, ame_pp, lo, hi, n))
}

# Sign of each AME from its interval ("+", "-", "0" if it includes 0), the
# sign of the same AME at the paper's threshold, and whether it is reversed.
takeoff_reversal <- function(tab) {
  out <- as.data.frame(tab)
  out$sign <- ifelse(out$lo > 0, "+", ifelse(out$hi < 0, "-", "0"))
  base <- out[out$takeoff_pct == TAKEOFF_PCT, c("design", "scope", "part", "sign")]
  out$sign_at_10 <- base$sign[match(paste(out$design, out$scope, out$part), paste(base$design, base$scope, base$part))]
  out$reversed <- out$sign_at_10 != "0" & out$sign != "0" & out$sign != out$sign_at_10
  out
}

write_takeoff_sensitivity <- function(tab, path = "reports/takeoff_sensitivity.csv") {
  write.csv(tab %>% mutate(across(c(ame_pp, lo, hi), ~ round(.x, 3)), b_model = round(b_model, 4)), path,
            row.names = FALSE, fileEncoding = "UTF-8")
  path
}

plot_twopart <- function(gradient_twopart, endpoint_twopart) {
  d <- rbind(endpoint_twopart, gradient_twopart)
  long <- rbind(
    data.frame(band = d$band, part = "final size (all runs)",      estimate = d$b_all,  se = d$se_all),
    data.frame(band = d$band, part = "P(outbreak takes off)",      estimate = d$b_take, se = d$se_take),
    data.frame(band = d$band, part = "size given take-off",        estimate = d$b_cond, se = d$se_cond))
  long$band <- factor(long$band, levels = c("omega = 0", OMEGA_BAND_LABELS),
                      labels = c("ω = 0", OMEGA_BAND_DISPLAY))
  long$part <- factor(long$part, levels = c("final size (all runs)", "P(outbreak takes off)", "size given take-off"))
  long$design <- ifelse(long$band == "ω = 0", "ω fixed at 0 (separate design)", "main design, within bands of ω")
  # log-odds version of Figure 2 (not in the manuscript); looks as the pp version
  ggplot(long, aes(band, estimate, colour = design)) +
    geom_hline(yintercept = 0, colour = FIG_REF_COLOUR, linewidth = FIG_BAR_LINEWIDTH) +
    geom_errorbar(aes(ymin = estimate - 1.96 * se, ymax = estimate + 1.96 * se),
                  width = 0.15, linewidth = FIG_BAR_LINEWIDTH) +
    geom_point(size = FIG_ESTIMATE_SIZE) +
    facet_wrap(~ part, nrow = 1) +
    scale_colour_manual(values = setNames(unname(PAL_DESIGN),
                                          c("main design, within bands of ω",
                                            "ω fixed at 0 (separate design)"))) +
    labs(x = FIG_LABELS$omega_baseline, y = FIG_LABELS$effect_logodds, colour = "Design") +
    theme_selcor() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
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
# in table_model()), with the structural interactions in use (STRUCTURAL, the
# alpha spline replaced by alpha): (i) s x alpha as the only interaction with s,
# (ii) s x alpha together with the other s terms of Model 2 (MAIN_TERMS; on the
# final data s x omega, s x N and s x d; A22, 10 Nov 2026, was s x omega and
# s x N). b, SE and p of s x alpha.
S_ALPHA_LINEAR_TERMS <- c("nb.isselective", "nb.N", "nb.d", "nb.alpha", "nb.omega", "nb.gamma", "nb.sigma",
                          sub(ALPHA_SPLINE, "nb.alpha", STRUCTURAL, fixed = TRUE))

s_alpha_linear_check <- function(data, model2_terms = MAIN_TERMS) {
  others <- setdiff(model2_terms[startsWith(model2_terms, "nb.isselective:")], "nb.isselective:nb.alpha")
  specs <- setNames(list("nb.isselective:nb.alpha", c("nb.isselective:nb.alpha", others)),
                    c("(i) s x alpha the only interaction with s",
                      paste0("(ii) s x alpha with the other s terms of Model 2 (",
                             paste(sub("nb.isselective:nb.", "s x ", others, fixed = TRUE), collapse = ", "), ")")))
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
