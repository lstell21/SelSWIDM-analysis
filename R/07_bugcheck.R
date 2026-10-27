# Bug check (Agent.java:1087), task A8 (27 Oct 2026).
#
# Agent.java:1087 removes the friends of friends a second time from the sorted
# pool instead of from the shuffled one, so a "random other" can be a friend of
# a friend. Two batches from simulation task S6 differ only in that line:
# buggy (selective-contact-reduction, b903e12) and fixed (bugfix-1087-test,
# 1a5e520), each with Run B's options at N = 80 (omega = 0, the worst case).
# The criteria were fixed before any run by Claude Science
# (reports/memo/handoff-2026-10-14/bugcheck_criteria.md); these functions
# implement them as written:
#   - exclusion as in the pipeline: net.pathlength.pre.epidemic.av >= 100;
#   - primary: effect of s on final size (pp) in each build, OLS of
#     net.dynamic.pct.rec on s plus every parameter drawn at random in the
#     batch (from its config.properties.source; alpha also squared), HC1
#     standard errors; the raw difference in means alongside;
#   - Delta = effect(fixed) - effect(buggy), 95 % CI from the summed variances;
#   - decision: CI of Delta inside [-1, +1] pp or not;
#   - secondary: take-off (> 10 %) by build and condition and the effect of s
#     on it; pre-outbreak degree, clustering and path length by build and
#     condition; the buggy batch against Run B's N = 80 runs.
# sandwich is not in renv.lock, so HC1 is computed here (ols_hc1()) and tested
# against closed forms in tests/test_bugcheck.R.

BUGCHECK_ROOT   <- "./data/bugcheck/"
BUGCHECK2_ROOT  <- "./data/bugcheck2/"   # the extension (A8b): 48,000 further runs per build
BUGCHECK_BUILDS <- c("buggy", "fixed")
BUGCHECK_BOUND  <- 1   # pp; the decision rule's interval [-1, +1]
BUGCHECK_N      <- 80


# data ----

# Files the bug-check targets read, with size and time: checked on every run
# (cue "always"), so unpacking the batches triggers the reads.
bugcheck_manifest <- function(root = BUGCHECK_ROOT) {
  f <- list.files(root, pattern = "^(simulation-summary[.]csv|config[.]properties([.]source)?|batch-info[.]txt)$",
                  recursive = TRUE, full.names = TRUE)
  i <- file.info(f)
  data.frame(file = f, size = i$size, mtime = format(i$mtime), stringsAsFactors = FALSE)
}

# Run-level parameters drawn at random in a batch: the nb.* keys with
# "<name>.random=true" in config.properties.source, without s (nb.selective).
# Returns the names as they appear in the simulation summary (nb.<name>).
bugcheck_random_parameters <- function(config_lines) {
  keys <- sub("^nb[.](.+)[.]random=true$", "\\1",
              grep("^nb[.].+[.]random=true[[:space:]]*$", trimws(config_lines), value = TRUE))
  setdiff(paste0("nb.", keys), "nb.selective")
}

# One build: every simulation summary under <root>/<build>/ (one per shard),
# runs keyed by shard directory + sim.uid, N from the shard's config.properties;
# the batch's config.properties.source and batch-info.txt.
read_bugcheck_build <- function(build, manifest, root = BUGCHECK_ROOT) {
  dir <- file.path(root, build)
  files <- manifest$file[grepl(paste0("/", build, "/"), manifest$file, fixed = TRUE) &
                           basename(manifest$file) == "simulation-summary.csv"]
  if (!length(files)) return(NULL)
  runs <- do.call(rbind, lapply(files, function(f) {
    x <- as.data.frame(data.table::fread(f, sep = ";", colClasses = list(character = "sim.uid")))
    shard <- dirname(dirname(dirname(f)))   # <shard>/data/nunnerbuskens/simulation-summary.csv
    cfg <- readLines(file.path(shard, "config.properties"))
    x$nb.N <- as.numeric(sub("^nb[.]N=", "", grep("^nb[.]N=", cfg, value = TRUE)[1]))
    x$run <- paste(basename(shard), x$sim.uid, sep = "|")
    x
  }))
  runs$nb.isselective <- as.integer(runs$nb.selective %in% c("true", TRUE))
  runs$connected <- runs$net.pathlength.pre.epidemic.av < 100
  runs$takeoff_pct <- 100 * (runs$net.dynamic.pct.rec > TAKEOFF_PCT)
  src <- list.files(dir, pattern = "^config[.]properties[.]source$", recursive = TRUE, full.names = TRUE)
  info <- list.files(dir, pattern = "^batch-info[.]txt$", recursive = TRUE, full.names = TRUE)
  config <- if (length(src)) readLines(src[1]) else character(0)
  params <- bugcheck_random_parameters(config)
  in_summary <- params[params %in% names(runs)]
  list(build = build, runs = runs, config_source = src, config_identical = length(unique(lapply(src, readLines))) <= 1,
       random_parameters = params,
       covariates = in_summary[vapply(in_summary, function(p) length(unique(runs[[p]])) > 1, logical(1))],
       not_in_summary = setdiff(params, names(runs)),
       batch_info = if (length(info)) readLines(info[1]) else character(0))
}

bugcheck_read <- function(manifest, root = BUGCHECK_ROOT) {
  out <- setNames(lapply(BUGCHECK_BUILDS, read_bugcheck_build, manifest = manifest, root = root), BUGCHECK_BUILDS)
  if (any(vapply(out, is.null, logical(1)))) {
    message("bugcheck: no data under ", root)
    return(NULL)
  }
  out
}


# estimators ----

# OLS with HC1 (heteroskedasticity-consistent, n / (n - k) scaled) covariance.
ols_hc1 <- function(formula, data) {
  fit <- lm(formula, data = data)
  X <- model.matrix(fit); e <- residuals(fit)
  n <- nrow(X); k <- ncol(X)
  bread <- solve(crossprod(X))
  V <- bread %*% crossprod(X * e) %*% bread * n / (n - k)
  list(coef = coef(fit), vcov = V, se = sqrt(diag(V)), n = n, k = k)
}

# Effect of s on `outcome` (in % or pp) in connected runs: adjusted (OLS with
# HC1 SEs on s and `covariates`, alpha also squared) and raw (difference in
# means, Welch SE).
bugcheck_effect <- function(runs, outcome, covariates) {
  d <- runs[runs$connected, ]
  terms <- c("nb.isselective", covariates, if ("nb.alpha" %in% covariates) "I(nb.alpha^2)")
  fit <- ols_hc1(reformulate(terms, outcome), d)
  y1 <- d[[outcome]][d$nb.isselective == 1]; y0 <- d[[outcome]][d$nb.isselective == 0]
  rbind(data.frame(estimator = "adjusted", estimate = unname(fit$coef["nb.isselective"]),
                   se = unname(fit$se["nb.isselective"]), n = fit$n),
        data.frame(estimator = "raw", estimate = mean(y1) - mean(y0),
                   se = sqrt(var(y1) / length(y1) + var(y0) / length(y0)), n = nrow(d)))
}

with_ci <- function(d) transform(d, lo = estimate - qnorm(0.975) * se, hi = estimate + qnorm(0.975) * se)

# Difference of two independent estimates (a - b), SE from the summed variances.
diff_independent <- function(a, b) {
  data.frame(estimate = a$estimate - b$estimate, se = sqrt(a$se^2 + b$se^2))
}


# analysis ----

# Primary, decision, secondary and sanity check, as fixed in the criteria.
# `runB` is the omega = 0 design (ss_data_w0_filtered: connected runs, outcome
# in %); its N = 80 runs are the reference for the buggy batch.
bugcheck_analysis <- function(bc, runB, bound = BUGCHECK_BOUND) {
  if (is.null(bc)) return(NULL)
  cov <- lapply(bc, `[[`, "covariates")
  if (!identical(sort(cov$buggy), sort(cov$fixed))) stop("bugcheck: the two builds vary different parameters")
  covariates <- cov$buggy
  eff <- function(outcome) do.call(rbind, lapply(BUGCHECK_BUILDS, function(b)
    cbind(build = b, outcome = outcome, bugcheck_effect(bc[[b]]$runs, outcome, covariates))))
  effects <- with_ci(rbind(eff("net.dynamic.pct.rec"), eff("takeoff_pct")))
  delta <- do.call(rbind, lapply(split(effects, list(effects$outcome, effects$estimator), drop = TRUE), function(e)
    cbind(outcome = e$outcome[1], estimator = e$estimator[1],
          diff_independent(e[e$build == "fixed", ], e[e$build == "buggy", ]))))
  delta <- with_ci(delta)
  rownames(delta) <- NULL
  primary <- delta[delta$outcome == "net.dynamic.pct.rec" & delta$estimator == "adjusted", ]
  decision <- list(bound = bound, delta = primary$estimate, lo = primary$lo, hi = primary$hi,
                   inside = primary$lo >= -bound && primary$hi <= bound)
  # the criteria name gamma, alpha, alpha^2, d and sigma explicitly: the same model with those only
  named5 <- c("nb.gamma", "nb.alpha", "nb.d", "nb.sigma")
  five <- do.call(rbind, lapply(BUGCHECK_BUILDS, function(b)
    cbind(build = b, outcome = "net.dynamic.pct.rec",
          bugcheck_effect(bc[[b]]$runs, "net.dynamic.pct.rec", named5)[1, ])))
  five <- with_ci(rbind(five, cbind(build = "fixed - buggy", outcome = "net.dynamic.pct.rec", estimator = "adjusted",
                                    diff_independent(five[2, ], five[1, ]), n = NA)))
  by_condition <- do.call(rbind, lapply(BUGCHECK_BUILDS, function(b) {
    r <- bc[[b]]$runs
    do.call(rbind, lapply(split(r, r$nb.isselective), function(g) {
      cg <- g[g$connected, ]
      data.frame(build = b, condition = if (g$nb.isselective[1] == 1) "selective" else "random",
                 runs = nrow(g), connected = nrow(cg), excluded_pct = 100 * mean(!g$connected),
                 final_size_mean = mean(cg$net.dynamic.pct.rec), takeoff_pct = mean(cg$takeoff_pct),
                 degree_pre = mean(cg$net.degree.pre.epidemic.av),
                 clustering_pre = mean(cg$net.clustering.pre.epidemic.av),
                 pathlength_pre = mean(cg$net.pathlength.pre.epidemic.av))
    }))
  }))
  rownames(by_condition) <- NULL
  # sanity: buggy batch vs Run B at N = 80 (both connected runs only)
  rb <- runB[runB$nb.N == BUGCHECK_N, ]
  rb$connected <- TRUE
  rb$net.dynamic.pct.rec <- if (max(rb$net.dynamic.pct.rec) <= 1) 100 * rb$net.dynamic.pct.rec else rb$net.dynamic.pct.rec
  bg <- bc$buggy$runs[bc$buggy$runs$connected, ]
  m <- function(y) data.frame(estimate = mean(y), se = sd(y) / sqrt(length(y)), n = length(y))
  mean_rb <- m(rb$net.dynamic.pct.rec); mean_bg <- m(bg$net.dynamic.pct.rec)
  eff_rb <- bugcheck_effect(rb, "net.dynamic.pct.rec", covariates)
  eff_bg <- effects[effects$build == "buggy" & effects$outcome == "net.dynamic.pct.rec", ]
  sanity <- with_ci(rbind(
    cbind(quantity = "mean final size (%)", source = c("Run B, N = 80", "buggy batch"),
          rbind(mean_rb, mean_bg)),
    cbind(quantity = "mean final size (%)", source = "buggy - Run B", diff_independent(mean_bg, mean_rb), n = NA),
    cbind(quantity = "effect of s (pp, adjusted)", source = c("Run B, N = 80", "buggy batch"),
          rbind(eff_rb[eff_rb$estimator == "adjusted", c("estimate", "se", "n")],
                eff_bg[eff_bg$estimator == "adjusted", c("estimate", "se", "n")])),
    cbind(quantity = "effect of s (pp, adjusted)", source = "buggy - Run B",
          diff_independent(eff_bg[eff_bg$estimator == "adjusted", ], eff_rb[eff_rb$estimator == "adjusted", ]),
          n = NA)))
  list(covariates = covariates, alpha_squared = "nb.alpha" %in% covariates,
       random_parameters = bc$buggy$random_parameters, not_in_summary = bc$buggy$not_in_summary,
       runs = vapply(bc, function(x) nrow(x$runs), numeric(1)),
       connected = vapply(bc, function(x) sum(x$runs$connected), numeric(1)),
       effects = effects, delta = delta, decision = decision, named_five = five,
       by_condition = by_condition, sanity = sanity)
}


# extension (A8b, 27 Oct 2026) ----
#
# The first batch was inconclusive by construction (SE(Delta) 0.65). Addendum
# to the criteria, written before the extension ran: 48,000 further runs per
# build, pooled with the first 16,000, the primary analysis unchanged and run
# once on the pooled runs, the same decision rule, no further extension. The
# model's generators are unseeded, so the extension must not repeat a run of the
# first batch: compared on the drawn run-level parameters, s and the final size.

BUGCHECK_DUP_PARAMS <- c("nb.alpha", "nb.gamma", "nb.d", "nb.sigma", "nb.r.min", "nb.r.max", "nb.isselective")

bugcheck_duplicate_check <- function(first, ext) {
  if (is.null(first) || is.null(ext)) return(NULL)
  key <- function(r, cols) do.call(paste, c(lapply(r[cols], as.character), sep = "|"))
  do.call(rbind, lapply(BUGCHECK_BUILDS, function(b) {
    f <- first[[b]]$runs; e <- ext[[b]]$runs
    params <- intersect(BUGCHECK_DUP_PARAMS, intersect(names(f), names(e)))   # the ones both batches record
    all_cols <- c(params, "net.dynamic.pct.rec")
    kf <- key(f, all_cols); ke <- key(e, all_cols)
    pf <- key(f, params); pe <- key(e, params)
    data.frame(build = b, runs_first = nrow(f), runs_extension = nrow(e),
               duplicates_across = sum(ke %in% kf), duplicates_within_extension = sum(duplicated(ke)),
               same_parameters_across = sum(pe %in% pf))
  }))
}

# First batch and extension per build, runs keyed by batch so that keys stay
# unique; stops if the duplicate check found a repeated run or if the batches
# vary different parameters.
bugcheck_pool <- function(first, ext, duplicates) {
  if (is.null(first) || is.null(ext)) return(NULL)
  if (any(duplicates$duplicates_across > 0 | duplicates$duplicates_within_extension > 0)) {
    stop("bugcheck: the extension repeats runs (see bugcheck_duplicates); not pooled", call. = FALSE)
  }
  setNames(lapply(BUGCHECK_BUILDS, function(b) {
    f <- first[[b]]; e <- ext[[b]]
    if (!identical(sort(f$covariates), sort(e$covariates))) stop("bugcheck: first batch and extension vary different parameters")
    cols <- intersect(names(f$runs), names(e$runs))
    runs <- rbind(transform(f$runs[cols], batch = "first", run = paste0("first|", run)),
                  transform(e$runs[cols], batch = "extension", run = paste0("extension|", run)))
    list(build = b, runs = runs, random_parameters = f$random_parameters, covariates = f$covariates,
         not_in_summary = f$not_in_summary, batch_info = list(first = f$batch_info, extension = e$batch_info))
  }), BUGCHECK_BUILDS)
}


# outputs ----

# reports/bugcheck.csv: every estimate in one long table, one block per
# analysis (`analyses` is a named list, e.g. pooled and first batch; NULL
# entries are left out).
write_bugcheck_csv <- function(analyses, path = "reports/bugcheck.csv") {
  analyses <- Filter(Negate(is.null), analyses)
  if (!length(analyses)) return(NULL)
  r <- function(x) round(x, 4)
  one <- function(a) rbind(
    with(a$effects, data.frame(section = "effect of s", build, outcome, estimator,
                               estimate = r(estimate), se = r(se), lo = r(lo), hi = r(hi), n)),
    with(a$delta, data.frame(section = "Delta (fixed - buggy)", build = "fixed - buggy", outcome, estimator,
                             estimate = r(estimate), se = r(se), lo = r(lo), hi = r(hi), n = NA)),
    with(a$named_five, data.frame(section = "effect of s, gamma/alpha/alpha^2/d/sigma only", build, outcome,
                                  estimator, estimate = r(estimate), se = r(se), lo = r(lo), hi = r(hi), n)),
    with(a$sanity, data.frame(section = "sanity: buggy vs Run B N = 80", build = source, outcome = quantity,
                              estimator = "", estimate = r(estimate), se = r(se), lo = r(lo), hi = r(hi), n)))
  out <- do.call(rbind, lapply(names(analyses), function(k) cbind(batch = k, one(analyses[[k]]))))
  write.csv(out, path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}

# The macro values of one analysis, named by key.
bugcheck_macro_values <- function(a) {
  m <- function(x) paste0("$", x, "$")
  est <- function(x) m(fmt_pp(x, sign = TRUE))
  ci  <- function(lo, hi) sprintf("[%s, %s]", m(fmt_pp(lo)), m(fmt_pp(hi)))
  pick <- function(build, estimator) a$effects[a$effects$build == build & a$effects$outcome == "net.dynamic.pct.rec" &
                                                 a$effects$estimator == estimator, ]
  dl <- function(estimator, outcome = "net.dynamic.pct.rec") a$delta[a$delta$outcome == outcome &
                                                                       a$delta$estimator == estimator, ]
  eb <- pick("buggy", "adjusted"); ef <- pick("fixed", "adjusted")
  rb <- pick("buggy", "raw"); rf <- pick("fixed", "raw")
  d <- dl("adjusted"); dr <- dl("raw"); dt <- dl("adjusted", "takeoff_pct")
  c("delta" = est(d$estimate), "delta-ci" = ci(d$lo, d$hi),
    "eff-buggy" = est(eb$estimate), "eff-buggy-ci" = ci(eb$lo, eb$hi),
    "eff-fixed" = est(ef$estimate), "eff-fixed-ci" = ci(ef$lo, ef$hi),
    "delta-raw" = est(dr$estimate), "delta-raw-ci" = ci(dr$lo, dr$hi),
    "eff-buggy-raw" = est(rb$estimate), "eff-fixed-raw" = est(rf$estimate),
    "delta-takeoff" = est(dt$estimate), "delta-takeoff-ci" = ci(dt$lo, dt$hi),
    "runs-buggy" = sprintf("\\num{%d}", a$connected[["buggy"]]),
    "runs-fixed" = sprintf("\\num{%d}", a$connected[["fixed"]]))
}

# reports/bugcheck_macros.tex in the style of mechanism_macros.tex: \bug{key}
# prints the value; an unknown key prints ??key?? and warns. pp with one
# decimal, estimates signed, numbers in math mode (true minus). The main keys
# hold `main` (the pooled analysis since A8b); `first` (the first batch) goes
# under the same keys with the suffix -first.
write_bugcheck_macros <- function(main, first = NULL, path = "reports/bugcheck_macros.tex") {
  if (is.null(main) && is.null(first)) return(NULL)
  vals <- c(if (!is.null(main)) bugcheck_macro_values(main),
            if (!is.null(first)) { v <- bugcheck_macro_values(first); setNames(v, paste0(names(v), "-first")) })
  lines <- c(
    "% Generated by target bugcheck_macros of SelSWIDM-analysis (R/07_bugcheck.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". Bug check Agent.java:1087, N = ", BUGCHECK_N,
           ", omega = 0; effect of s on final size, selective - random."),
    "% Main keys: first batch and extension pooled (16,000 + 48,000 runs per build; the sample was extended",
    "% after an inconclusive first look, rule fixed before the extension ran). Suffix -first: the first batch alone.",
    "% Rounding: percentage points with one decimal (sprintf %.1f; -0.0 printed as 0.0), estimates signed;",
    "% runs = connected runs analysed, in \\num{}. delta = effect(fixed) - effect(buggy), adjusted (primary).",
    "% \\bug{key}: the value. An unknown key prints ??key?? and warns.",
    paste0("\\providecommand{\\bug}[1]{\\ifcsname bug@#1\\endcsname\\csname bug@#1\\endcsname",
           "\\else\\textbf{??#1??}\\PackageWarning{bugcheck_macros}{Unknown bug-check key `#1'}\\fi}"),
    "",
    sprintf("\\expandafter\\def\\csname bug@%s\\endcsname{%s}", names(vals), vals))
  writeLines(lines, path, useBytes = TRUE)
  path
}
