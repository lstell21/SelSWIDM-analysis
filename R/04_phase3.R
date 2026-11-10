# Phase 3: the BOTH design (nb.ep.structure = both).
#
# Every simulation runs its outbreak twice from the same index case on the same
# pre-epidemic network: first on the frozen network (static arm, no tie
# decisions while an infection is active), then with the network adapting
# (dynamic arm). net.static.pct.rec is therefore each run's own
# no-adaptation counterfactual, and delta.pct.rec = dynamic - static is what
# adapting contacts did to that outbreak (see with_static_outcome()).
#
# The static arm cannot depend on s: selection acts only through tie decisions,
# and the frozen network makes none. Any model of net.static.pct.rec is a
# placebo test for s (placebo_p3()).
#
# Design: gamma ~ U[0.10, 0.20], so the gamma bands are 0.025 wide here
# (P3_GAMMAS) and gamma coefficients are not comparable in size with Table 3.
#
# The targets are written so the pipeline runs before the data exist: the read
# targets return NULL while data/phase3/split is absent, and the analyses that
# need the full batch return NULL below P3_MIN_N runs (the 12-run smoke test).


P3_MIN_N   <- 1000
P3_GAMMAS  <- seq(0.10, 0.175, 0.025)
P3_GAMMA_W <- 0.025


# data presence ----

# Listing of everything the Phase 3 read targets depend on: the run
# directories' files and batch-info.txt (path, size, modification time). The
# target that holds it runs on every tar_make(); the read targets downstream
# rerun only when the listing changes, i.e. when data are unpacked or replaced.
design_manifest <- function(design) {
  d <- DESIGNS[[design]]
  files <- c(if (dir.exists(d$split)) list.files(d$split, recursive = TRUE, full.names = TRUE),
             batch_info_files(design))
  info <- file.info(files)
  data.frame(path = files, size = info$size, mtime = format(info$mtime, "%Y-%m-%d %H:%M:%OS3"),
             row.names = NULL, stringsAsFactors = FALSE)
}

# Any run directory with both CSVs?
design_has_data <- function(manifest) {
  !is.null(manifest) && any(grepl("simulation-summary\\.csv$", manifest$path)) &&
    any(grepl("round-summary\\.csv$", manifest$path))
}

# Guard for the analyses that need the full batch.
p3_enough <- function(data, what, min_n = P3_MIN_N) {
  if (is.null(data)) {
    message(what, ": no Phase 3 data yet (data/phase3/split is empty) -- skipped")
    return(FALSE)
  }
  if (nrow(data) < min_n) {
    message(what, ": ", nrow(data), " runs < ", min_n, " -- skipped until the full batch is in")
    return(FALSE)
  }
  TRUE
}


# readers ----

read_ss_data_p3 <- function(filter, manifest) {
  if (!design_has_data(manifest)) {
    message("Phase 3 simulation summary: no data under ", DESIGNS$p3$split)
    return(NULL)
  }
  read_ss_data_design("p3", filter) %>% with_static_outcome()
}

read_rs_data_p3 <- function(manifest) {
  if (!design_has_data(manifest)) {
    message("Phase 3 round summary: no data under ", DESIGNS$p3$split)
    return(NULL)
  }
  read_rs_data_design("p3", TRUE) %>% add_phase_time()
}

# The re-run's paired batch records whether the adapting arm started from the
# network the frozen arm started from (paired.start.identical; simulation
# 051d8a5, 30 Oct). It must be true in every pair, connected or not; stops
# otherwise. NULL when the batch has no such column (the manuscript's paired
# batch predates it).
check_paired_start <- function(ss_complete) {
  if (is.null(ss_complete) || !"paired.start.identical" %in% names(ss_complete)) return(NULL)
  ok <- tolower(as.character(ss_complete$paired.start.identical)) == "true"
  if (!all(ok)) {
    stop("paired batch: paired.start.identical is not true in ", sum(!ok), " of ", length(ok), " pairs",
         call. = FALSE)
  }
  data.frame(pairs = length(ok), identical = sum(ok))
}


# layout integrity ----

# Provenance written by nidm-simulation-sel/batch/run-batch.sh, one
# batch-info.txt per run. The chunked driver (run-phase2.sh) installs them as
# <prefix>provenance/c<i>-batch-info.txt; a single run (the smoke-test tarball)
# has <prefix>batch-info.txt. The chunk files are used when present.
batch_info_files <- function(design) {
  d <- DESIGNS[[design]]
  chunks <- Sys.glob(paste0(d$prefix, "provenance/*batch-info.txt"))
  if (length(chunks) > 0) return(sort(chunks))
  Filter(file.exists, paste0(d$prefix, "batch-info.txt"))
}

# Simulations stated by the provenance: run-batch.sh records no total, but
# "ngrid : 80,160,..." (one level per entry) and "reps per N : <n>", so each
# file stands for length(ngrid) * reps runs. NA (with a warning) if a file
# lacks either field.
batch_info_count <- function(paths) {
  if (length(paths) == 0) return(NA_real_)
  field <- function(lines, key) {
    hit <- grep(paste0("^", key, "\\s*:"), lines, value = TRUE)
    if (length(hit) == 0) NA_character_ else trimws(sub("^[^:]*:", "", hit[1]))
  }
  per_file <- vapply(paths, function(p) {
    lines <- readLines(p, warn = FALSE)
    ngrid <- field(lines, "ngrid"); reps <- suppressWarnings(as.numeric(field(lines, "reps per N")))
    if (is.na(ngrid) || is.na(reps)) {
      warning("no ngrid / reps per N in ", p, call. = FALSE)
      return(NA_real_)
    }
    length(strsplit(ngrid, ",", fixed = TRUE)[[1]]) * reps
  }, numeric(1))
  sum(per_file)
}

# Per run directory: rows of simulation-summary.csv must equal the sim.round == 1
# rows of round-summary.csv. sim.cnt is a running count over the merged tables
# (row number in one, cumsum(sim.round == 1) in the other), so a partial
# directory would shift sim.cnt for every later directory and pair outcomes
# with the wrong rounds. The total must match batch-info.txt when it states one.
# No directory count or naming pattern is assumed.
check_layout <- function(design, manifest) {
  if (!design_has_data(manifest)) {
    message("check_layout(", design, "): no data")
    return(NULL)
  }
  d <- DESIGNS[[design]]
  dirs <- list.dirs(d$split, recursive = FALSE)
  per_dir <- do.call(rbind, lapply(dirs, function(x) {
    base <- file.path(x, "data", "nunnerbuskens")
    ss <- read.csv(file.path(base, "simulation-summary.csv"), sep = ";")
    rs <- read.csv(file.path(base, "round-summary.csv"), sep = ";")
    data.frame(dir = basename(x), ss_rows = nrow(ss), rs_starts = sum(rs$sim.round == 1))
  }))
  per_dir$ok <- per_dir$ss_rows == per_dir$rs_starts
  total <- sum(per_dir$ss_rows)
  info <- batch_info_files(design)
  stated <- batch_info_count(info)
  out <- list(per_dir = per_dir, n_dirs = nrow(per_dir), total = total,
              batch_info_files = basename(info), batch_info_total = stated,
              total_matches = if (is.na(stated)) NA else total == stated)
  if (!all(per_dir$ok)) {
    stop("layout check failed: simulation and round summaries disagree in ",
         paste(per_dir$dir[!per_dir$ok], collapse = ", "), call. = FALSE)
  }
  if (isFALSE(out$total_matches)) {
    stop("layout check failed: ", total, " simulations read, batch-info states ", stated,
         " (", paste(basename(info), collapse = ", "), ")", call. = FALSE)
  }
  out
}


# 1. paired static / dynamic comparison ----

# Per condition: the two arms and their difference, how often adapting
# contacts reduced / did not change / increased the outbreak, take-off in both
# arms. Between conditions (A19, plan item 4, decision D2): is the change from
# adapting larger under selective than under random contact reduction?
#   welch:        main row. Difference in mean delta.pct.rec, selective -
#                 random (pp), with its 95 % Welch interval and p.
#   mann_whitney: supplement row. Mann-Whitney on delta.pct.rec
#                 (compare_groups(): U, signed z, r).
# The signed-rank tests of delta against 0 are no longer reported (the size of
# the reduction itself is not a result, decision of 30 Oct).
paired_comparison <- function(ss) {
  if (!p3_enough(ss, "paired_p3", min_n = 2)) return(NULL)
  by_cond <- ss %>%
    group_by(nb.selective) %>%
    summarise(n = n(),
              static_mean  = mean(net.static.pct.rec),  static_median  = median(net.static.pct.rec),
              dynamic_mean = mean(net.dynamic.pct.rec), dynamic_median = median(net.dynamic.pct.rec),
              delta_mean   = mean(delta.pct.rec),       delta_median   = median(delta.pct.rec),
              share_reduced   = mean(delta.pct.rec < 0),
              share_unchanged = mean(delta.pct.rec == 0),
              share_increased = mean(delta.pct.rec > 0),
              takeoff_static  = mean(takeoff.static),
              takeoff_dynamic = mean(takeoff.dynamic),
              .groups = "drop") %>%
    as.data.frame()
  sel  <- ss$delta.pct.rec[ss$nb.isselective == 1]
  rand <- ss$delta.pct.rec[ss$nb.isselective == 0]
  if (min(length(sel), length(rand)) < 2) {
    message("paired_p3: fewer than 2 runs in a condition -- between-condition rows skipped")
    return(list(by_condition = by_cond, welch = NULL, mann_whitney = NULL))
  }
  tt <- t.test(sel, rand, var.equal = FALSE)
  mw <- compare_groups(sel, rand)
  list(by_condition = by_cond,
       welch = data.frame(delta_mean_diff = mean(sel) - mean(rand), ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2],
                          t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value,
                          n_selective = length(sel), n_random = length(rand)),
       mann_whitney = data.frame(U = unname(mw$U), z = mw$Z, p = mw$`p-value`, r = mw$`effect size (r)`,
                                 delta_median_diff = median(sel) - median(rand)))
}


# 2. placebo: s cannot affect the static arm ----

# The s coefficient in a model of net.static.pct.rec must be indistinguishable
# from zero. `adjusted` uses STRATUM_TERMS (s main effect, no s interactions)
# via table_model() and needs the full batch; `unadjusted` (s alone) is
# estimable on the smoke test and is the one to read there (wide CI expected).
# `joint`: all s terms of Model 2 (on the final data five: s, s x omega,
# s x alpha, s x N, s x d) tested together on the static arm -- quasi-binomial
# F test on the deviance difference between MAIN_TERMS and MAIN_TERMS without
# the s terms (one df per s term).
placebo_static_arm <- function(ss) {
  if (!p3_enough(ss, "placebo_p3", min_n = 4)) return(NULL)
  d <- ss %>% as_proportion()
  pick <- function(co) data.frame(estimate = co[["estimate"]], se = co[["se"]], p = co[["p"]],
                                  ci_lo = co[["estimate"]] - 1.96 * co[["se"]],
                                  ci_hi = co[["estimate"]] + 1.96 * co[["se"]])
  unadj <- table_model("nb.isselective", d, response = "net.static.pct.rec")
  out <- list(n = nrow(d),
              unadjusted = pick(unadj$coefficients["nb.isselective", ]),
              adjusted = NULL, joint = NULL)
  if (nrow(d) >= P3_MIN_N) {
    adj <- table_model(STRATUM_TERMS, d, response = "net.static.pct.rec")
    out$adjusted <- pick(adj$coefficients["nb.isselective", ])
    s_terms <- MAIN_TERMS[grepl("nb.isselective", MAIN_TERMS, fixed = TRUE)]
    full    <- fit_quasi(MAIN_TERMS, d, "net.static.pct.rec")
    reduced <- fit_quasi(setdiff(MAIN_TERMS, s_terms), d, "net.static.pct.rec")
    out$joint <- cbind(terms = paste(s_terms, collapse = " + "), block_test(full, reduced))
  } else {
    message("placebo_p3: adjusted model and joint test skipped below ", P3_MIN_N, " runs")
  }
  chk <- if (is.null(out$adjusted)) out$unadjusted else out$adjusted
  if (chk$p < 0.05) warning("placebo_p3: s coefficient on the static arm has p = ",
                            signif(chk$p, 3), " -- check the data and the readers", call. = FALSE)
  if (!is.null(out$joint) && out$joint$p < 0.05) {
    warning("placebo_p3: the s terms jointly have p = ", signif(out$joint$p, 3),
            " on the static arm -- check the data and the readers", call. = FALSE)
  }
  out
}


# 3. alpha bins in both arms ----

# alpha_bins_by_gamma() on each arm with 0.025-wide gamma bands, stacked with
# an `arm` column (for plot_alpha_bins_by_gamma()), plus dynamic - static per
# bin. A peak at moderate alpha in the static arm is structural.
# `by_condition`: the reacting arm fitted separately for random and selective
# contact reduction, in 0.05-wide gamma bands (s is constant within each fit,
# so it is dropped from the covariates). Shows whether the peak needs
# selective sorting.
alpha_bins_both_arms <- function(ss, alpha_end = alpha_bin_end(ss$nb.alpha)) {
  if (!p3_enough(ss, "alpha_bins_p3")) return(NULL)
  d <- ss %>% as_proportion()
  arm <- function(resp, label) {
    alpha_bins_by_gamma(d, gammas = P3_GAMMAS, width = P3_GAMMA_W, response = resp, alpha_end = alpha_end) %>%
      mutate(arm = label)
  }
  bins <- rbind(arm("net.static.pct.rec", "static"), arm("net.dynamic.pct.rec", "dynamic"))
  diff <- bins %>%
    select(gamma_band, ab, arm, fit) %>%
    tidyr::pivot_wider(names_from = arm, values_from = fit) %>%
    mutate(dynamic_minus_static = dynamic - static) %>%
    as.data.frame()
  by_condition <- do.call(rbind, lapply(c("random", "selective"), function(cond) {
    alpha_bins_by_gamma(d %>% filter(nb.selective == cond), gammas = c(0.10, 0.15), width = 0.05,
                        response = "net.dynamic.pct.rec",
                        covariates = c("nb.N", "nb.d", "nb.omega", "nb.sigma", "nb.gamma"),
                        alpha_end = alpha_end) %>%
      mutate(nb.selective = cond)
  }))
  list(bins = bins, difference = diff, by_condition = as.data.frame(by_condition))
}


# 4. Model 2 of Table 3 on each arm ----

# Dynamic arm: MAIN_TERMS (all s interactions admitted in the main design).
# Static arm: the same without the s terms. gamma spans 0.1 units here, so the
# gamma-involving coefficients are not comparable in size with Table 3.
model_both_arms <- function(ss) {
  if (!p3_enough(ss, "model_p3")) return(NULL)
  d <- ss %>% as_proportion()
  no_s <- MAIN_TERMS[!grepl("nb.isselective", MAIN_TERMS, fixed = TRUE)]
  list(dynamic = table_model(MAIN_TERMS, d),
       static  = table_model(no_s, d, response = "net.static.pct.rec"),
       note = "gamma ~ U[0.10, 0.20]: gamma coefficients not comparable in magnitude with Table 3")
}


# 5. the omega gradient against each run's own counterfactual ----

# Empirical logit of a final size in percent, with the count of recovered
# agents (pct/100 * N) and the usual 0.5 correction.
empirical_logit <- function(pct, n) {
  k <- pct / 100 * n
  log((k + 0.5) / (n - k + 0.5))
}

# s coefficient within OMEGA_BANDS from a Gaussian lm on `response`, with the
# within-band specification (STRATUM_TERMS), plus the pooled estimate.
# Standard errors HC1 (ols_hc1(), R/07_bugcheck.R; A19, plan item 4): delta is
# bounded and bimodal, so its spread differs between kinds of networks; p from
# t on n - k df.
omega_gradient_lm <- function(data, response) {
  s_coef <- function(d) {
    fit <- ols_hc1(make_formula(STRATUM_TERMS, response), d)
    est <- unname(fit$coef["nb.isselective"]); se <- unname(fit$se["nb.isselective"])
    c(estimate = est, se = se, p = 2 * pt(-abs(est / se), fit$n - fit$k))
  }
  rows <- do.call(rbind, lapply(seq_along(OMEGA_BANDS), function(i) {
    b <- OMEGA_BANDS[[i]]
    d <- data %>% filter(nb.omega >= b[1], nb.omega < b[2])
    co <- s_coef(d)
    data.frame(band = OMEGA_BAND_LABELS[i], n = nrow(d), estimate = co[["estimate"]], se = co[["se"]], p = co[["p"]])
  }))
  rows$share <- rows$n / sum(rows$n)
  pooled <- s_coef(data)
  rownames(rows) <- NULL
  list(bands = rows, pooled = pooled[["estimate"]], pooled_se = pooled[["se"]])
}

# dynamic:      omega_gradient() on the dynamic arm (as Figure 3)
# delta_pp:     MAIN VERSION. Gaussian lm of delta.pct.rec (percentage points):
#               the effect of s on how much adapting changed each run's outbreak
# delta_elogit: secondary. Gaussian lm of the difference of empirical logits
#               (dynamic - static), on the log-odds scale of Figure 3
omega_gradient_both_arms <- function(ss) {
  if (!p3_enough(ss, "omega_gradient_p3")) return(NULL)
  d <- ss %>%
    mutate(delta.elogit = empirical_logit(net.dynamic.pct.rec, nb.N) -
                          empirical_logit(net.static.pct.rec,  nb.N))
  list(dynamic      = omega_gradient(d %>% as_proportion()),
       delta_pp     = omega_gradient_lm(d, "delta.pct.rec"),
       delta_elogit = omega_gradient_lm(d, "delta.elogit"),
       main_version = "delta_pp")
}


# 6. two-part decomposition on both arms ----

twopart_both_arms <- function(ss) {
  if (!p3_enough(ss, "twopart_p3")) return(NULL)
  d <- ss %>% as_proportion()
  list(dynamic = twopart_s(d),
       static  = twopart_s(d, response = "net.static.pct.rec"),
       takeoff_dynamic = takeoff_test(d))
}


# 7. homophily over time, and the frozen-network check ----

# While an infection is active in the static arm the model makes no tie
# decisions (Simulation.computeSingleRound(): agent dynamics run only if no
# infection is active or the epidemic is not static), so degree, clustering
# and homophily must not change across the static arm's active-epidemic
# rounds. The arm's stopped-epidemic round is excluded on purpose: in the
# round in which the last infection clears, the model runs one round of tie
# decisions after marking the epidemic stopped, even in the static arm.
check_static_frozen <- function(rs, tol = 1e-9) {
  if (is.null(rs)) {
    message("check_p3: no Phase 3 round summary yet -- skipped")
    return(NULL)
  }
  ranges <- rs %>%
    filter(phase == "static", sim.stage == "active-epidemic") %>%
    group_by(sim.cnt) %>%
    summarise(rounds = n(),
              range_degree        = diff(range(net.degree.av)),
              range_clustering    = diff(range(net.clustering.av)),
              range_assortativity = diff(range(net.assortativity.risk.perception)),
              .groups = "drop")
  bad <- ranges %>% filter(range_degree > tol | range_clustering > tol | range_assortativity > tol)
  if (nrow(bad) > 0) {
    stop("check_p3: the network changed while an infection was active in the static arm in ", nrow(bad),
         " simulation(s), e.g. sim.cnt ", paste(head(bad$sim.cnt, 5), collapse = ", "), call. = FALSE)
  }
  list(n_sims = nrow(ranges),
       static_active_rounds = summary(ranges$rounds),
       max_range_degree        = max(ranges$range_degree),
       max_range_clustering    = max(ranges$range_clustering),
       max_range_assortativity = max(ranges$range_assortativity),
       tolerance = tol,
       start_network_shift = start_network_shift(rs, tol))
}

# Diagnostic, not a check: how far the dynamic arm's starting network is from
# the network the static outbreak ran on. The generator reuses the same
# network object for the dynamic arm and only resets disease states, so the
# dynamic arm starts after the tie decisions of the static arm's
# stopped-epidemic round. Compared here: that stopped round (still labelled
# static) against the static arm's last active-epidemic round. Not against the
# dynamic arm's first round, which already contains one round of reacting.
# Selection acts only while an infection is active, so the shift should not
# differ between conditions.
start_network_shift <- function(rs, tol = 1e-9) {
  per_sim <- rs %>%
    filter(phase == "static", sim.stage %in% c("active-epidemic", "stopped-epidemic")) %>%
    group_by(sim.cnt) %>%
    arrange(sim.round, .by_group = TRUE) %>%
    summarise(
      nb.selective = first(nb.selective),
      d_degree     = last(net.degree.av[sim.stage == "stopped-epidemic"]) -
                     last(net.degree.av[sim.stage == "active-epidemic"]),
      d_clustering = last(net.clustering.av[sim.stage == "stopped-epidemic"]) -
                     last(net.clustering.av[sim.stage == "active-epidemic"]),
      d_homophily  = last(net.assortativity.risk.perception[sim.stage == "stopped-epidemic"]) -
                     last(net.assortativity.risk.perception[sim.stage == "active-epidemic"]),
      .groups = "drop") %>%
    mutate(changed = abs(d_degree) > tol | abs(d_clustering) > tol | abs(d_homophily) > tol)
  by_condition <- per_sim %>%
    group_by(nb.selective) %>%
    summarise(n = n(), share_changed = mean(changed),
              mean_d_degree = mean(d_degree),         mean_abs_d_degree = mean(abs(d_degree)),
              mean_d_clustering = mean(d_clustering), mean_abs_d_clustering = mean(abs(d_clustering)),
              mean_d_homophily = mean(d_homophily),   mean_abs_d_homophily = mean(abs(d_homophily)),
              .groups = "drop") %>%
    as.data.frame()
  welch <- function(v) {
    t <- t.test(per_sim[[v]] ~ per_sim$nb.selective)
    data.frame(measure = v, t = unname(t$statistic), df = unname(t$parameter), p = t$p.value)
  }
  share <- suppressWarnings(chisq.test(table(per_sim$nb.selective, per_sim$changed), correct = FALSE))
  list(compared = "static stopped-epidemic round vs last static active-epidemic round",
       n_sims = nrow(per_sim), share_changed = mean(per_sim$changed),
       by_condition = by_condition,
       tests = rbind(data.frame(measure = "share_changed", t = NA_real_, df = unname(share$parameter),
                                p = share$p.value, chisq = unname(share$statistic)),
                     cbind(do.call(rbind, lapply(c("d_degree", "d_clustering", "d_homophily"), welch)),
                           chisq = NA_real_)))
}

plot_homophily_dynamic_arm <- function(rs) {
  if (is.null(rs)) {
    message("plot_c1_p3: no Phase 3 round summary yet -- skipped")
    return(NULL)
  }
  plot_change_homophily(rs, phase = "dynamic")
}

# export_plots() for a plot that may not exist yet
export_plots_if <- function(plot, name, width, height, is_appendix = FALSE) {
  if (is.null(plot)) return(NULL)
  export_plots(plot, name, width, height, is_appendix)
}

plot_alpha_bins_both_arms <- function(alpha_bins, shade = NULL) {
  if (is.null(alpha_bins)) return(NULL)
  # gamma 0.10-0.20 only: the palette spread over the four bands (R/00_theme.R, scale_gamma())
  plot_alpha_bins_by_gamma(alpha_bins$bins, anchored_gamma = FALSE, shade = shade)
}
