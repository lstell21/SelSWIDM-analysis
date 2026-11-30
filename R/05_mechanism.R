# Mechanism runs M1 / M2: tie-level tests of the two hypotheses in the
# Discussion (reports/memo/mechanism_run_brief.md, v3, 20 Oct 2026).
#
#   H1 Seeding (M2, omega = 0): selective contact reduction makes early
#      transmission run over ties formed during the outbreak, between agents
#      with low risk perception; more so in runs that take off.
#   H2 Path redundancy (M1, adapting runs): after a protective cut (a tie
#      between an infected and a susceptible agent dissolved while an infection
#      is active), the susceptible endpoint is most often infected anyway at
#      moderate alpha, and then via a detour.
#
# The definitions are fixed by the brief and must not be tuned:
#   - early phase       = the first EARLY_ROUNDS rounds of the active epidemic,
#                         i.e. rounds zeta + 1 ... zeta + 5 (11-15) in these
#                         dynamic-only designs
#   - protective cut    = dissolve event with one endpoint I and the other S
#                         (tie-events.csv only logs events while an infection
#                         is active)
#   - "within 5 rounds" = infection of the S endpoint in rounds r + 1 ... r + 5
#                         after a cut in round r (within a round the model runs
#                         disease dynamics before tie decisions, so an
#                         infection in round r precedes the cut)
#
# Simulator output (nidm-simulation-sel, branch mechanism-output, TieEventLog):
#   sim.round in both files is the round summary's cumulative counter;
#   tie.formed.round = -1 for ties that existed before the outbreak; the
#   infector is attributed at random among the infectee's infected neighbours
#   (separate random stream). sim.uid is unique within a run directory only, so
#   runs are keyed by run directory + sim.uid.


# data location: MECHANISM_DATA_ROOT in R/00_data-wrangling.R is the single
# switch (development data ./data/mechanism-dev/, real batches ./data/mechanism/);
# DESIGNS$m1 / DESIGNS$m2 are built from it.

# The burn-in (zeta rounds; the active epidemic starts at zeta + 1) is the
# batch's nb.zeta, read with the data (read_mechanism(), m$zeta): 10 in the
# current tie-level batches, 30 in the final ones (A19, plan item 1).
EARLY_ROUNDS      <- 5    # brief: "first 5 rounds of the active epidemic"
CUT_WINDOW        <- 5    # brief: "infected within 5 rounds after the cut"
MECH_BOOT         <- 2000 # bootstrap replicates (over runs) for H1
MECH_ALPHA_BREAKS <- seq(0, 1, 0.1)
MECH_GAMMAS       <- P3_GAMMAS     # 0.100, 0.125, 0.150, 0.175 (as in Phase 3)
MECH_GAMMA_W      <- P3_GAMMA_W    # 0.025


# readers ----

# Reads one mechanism design run directory by run directory, keeping only the
# columns the targets need. Returns NULL while the design has no data.
#   runs : one row per simulation (key `run`), with the connectivity exclusion
#          flag and the quantities check 2 and check 3 need
#   tx   : transmissions.csv
#   ties : tie-events.csv (optional: H1 needs only transmissions)
read_mechanism <- function(design, manifest, ties = TRUE) {
  if (!design_has_data(manifest)) {
    message("mechanism ", design, ": no data under ", DESIGNS[[design]]$split)
    return(NULL)
  }
  dirs <- list.dirs(DESIGNS[[design]]$split, recursive = FALSE)
  ss_cols  <- c("sim.uid", "nb.selective", "nb.alpha", "nb.gamma", "nb.omega",
                "net.dynamic.pct.rec", "net.pathlength.pre.epidemic.av",
                "net.dynamic.ties.broken.active.epidemic", "net.dynamic.ties.out.accepted.epidemic",
                "nb.ep.structure")
  tx_cols  <- c("sim.uid", "sim.round", "infectee.id", "infector.id", "infectee.r.sigma",
                "infector.r.sigma", "tie.formed.round")
  tie_cols <- c("sim.uid", "sim.round", "event", "initiator.id", "partner.id",
                "initiator.disease.state", "partner.disease.state", "common.neighbours",
                "distance.after", "tie.formed.round")
  one <- function(d, file, cols) {
    x <- as.data.frame(data.table::fread(file.path(d, "data", "nunnerbuskens", file), sep = ";",
                                         select = cols, colClasses = list(character = "sim.uid")))
    x$run <- paste(basename(d), x$sim.uid, sep = "|")
    x
  }
  stack <- function(file, cols) do.call(rbind, lapply(dirs, one, file = file, cols = cols))
  runs <- do.call(rbind, lapply(dirs, function(d) {
    x <- one(d, "simulation-summary.csv", ss_cols)
    cfg <- readLines(file.path(d, "config.properties"))
    x$nb.N <- as.numeric(sub("^nb\\.N=", "", grep("^nb\\.N=", cfg, value = TRUE)[1]))
    x$nb.zeta <- as.numeric(sub("^nb\\.zeta=", "", grep("^nb\\.zeta=", cfg, value = TRUE)[1]))
    x
  }))
  assert_structure(runs, DESIGNS[[design]]$structure, design, type = "simulation")
  zeta <- unique(runs$nb.zeta)
  if (length(zeta) != 1 || is.na(zeta)) stop("mechanism ", design, ": no single burn-in (nb.zeta) in the configs: ",
                                             paste(zeta, collapse = ", "), call. = FALSE)
  runs$nb.selective <- factor(ifelse(runs$nb.selective %in% c("true", TRUE), "selective", "random"),
                              levels = c("random", "selective"))
  runs$connected <- runs$net.pathlength.pre.epidemic.av < 100
  runs$takeoff   <- runs$net.dynamic.pct.rec > TAKEOFF_PCT
  tx <- stack("transmissions.csv", tx_cols)
  if (any(tx$sim.round <= zeta)) stop("mechanism ", design, ": ", sum(tx$sim.round <= zeta),
                                      " transmissions in a round at or before the burn-in (zeta = ", zeta, ")",
                                      call. = FALSE)
  out <- list(design = design, zeta = zeta, runs = runs, tx = tx)
  if (ties) {
    te <- stack("tie-events.csv", tie_cols)
    # per-run event counts (check 2); keep only the protective cuts' rows (H2)
    out$tie_counts <- data.frame(
      run = runs$run,
      n_dissolve = as.vector(table(factor(te$run[te$event == "dissolve"], levels = runs$run))),
      n_form     = as.vector(table(factor(te$run[te$event == "form"], levels = runs$run))))
    s1 <- te$initiator.disease.state; s2 <- te$partner.disease.state
    out$ties <- te[te$event == "dissolve" & ((s1 == "I" & s2 == "S") | (s1 == "S" & s2 == "I")), ]
  }
  out
}


# check 2 (brief): the logs are complete, run by run ----

# dissolve events = net.dynamic.ties.broken.active.epidemic, form events =
# net.dynamic.ties.out.accepted.epidemic, transmissions + index case = number
# ever infected (pct.rec * N / 100). Returns the per-run table and a summary.
mechanism_check2 <- function(m) {
  if (is.null(m)) return(NULL)
  r <- m$runs
  r$n_tx <- as.vector(table(factor(m$tx$run, levels = r$run)))
  if (!is.null(m$tie_counts)) r <- merge(r, m$tie_counts, by = "run", sort = FALSE)
  r$ever_infected <- round(r$net.dynamic.pct.rec * r$nb.N / 100)
  ok <- r$n_tx + 1 == r$ever_infected
  if (!is.null(m$tie_counts)) {
    ok <- ok & r$n_dissolve == r$net.dynamic.ties.broken.active.epidemic &
      r$n_form == r$net.dynamic.ties.out.accepted.epidemic
  }
  r$ok <- ok
  list(design = m$design, n_runs = nrow(r), n_ok = sum(ok), all_ok = all(ok),
       tie_events_checked = !is.null(m$tie_counts), failing = head(r[!ok, ], 20))
}


# H1 seeding (M2) ----

# Per run: early transmissions (rounds zeta + 1 ... zeta + EARLY_ROUNDS), how
# many of them ran over a tie formed during the outbreak (tie.formed.round >= 0),
# and the r.sigma of the early infector-infectee pairs.
h1_per_run <- function(m) {
  early <- m$tx[m$tx$sim.round > m$zeta & m$tx$sim.round <= m$zeta + EARLY_ROUNDS, ]
  early$pair_r_sigma <- (early$infector.r.sigma + early$infectee.r.sigma) / 2
  agg <- function(v, f) tapply(v, factor(early$run, levels = m$runs$run), f)
  r <- m$runs[m$runs$connected, c("run", "nb.selective", "takeoff", "net.dynamic.pct.rec")]
  idx <- match(r$run, m$runs$run)
  fill0 <- function(v) { v <- as.vector(v)[idx]; v[is.na(v)] <- 0; v }
  r$n_early         <- fill0(agg(early$run, length))
  r$n_early_formed  <- fill0(agg(early$tie.formed.round >= 0, sum))
  r$sum_pair_rs     <- fill0(agg(early$pair_r_sigma, sum))
  r$sum_infector_rs <- fill0(agg(early$infector.r.sigma, sum))
  r$sum_infectee_rs <- fill0(agg(early$infectee.r.sigma, sum))
  r
}

H1_SUMS <- c(share_formed = "n_early_formed", pair_r_sigma = "sum_pair_rs",
             infector_r_sigma = "sum_infector_rs", infectee_r_sigma = "sum_infectee_rs")

# Pooled statistics for a set of runs (rows `i` of the per-run sums): early
# transmissions are pooled within the group (ratio estimators), so runs weigh
# by their number of early transmissions.
h1_stats <- function(sums, n_early, i = seq_along(n_early)) {
  colSums(sums[i, , drop = FALSE]) / sum(n_early[i])
}

# By condition, and within condition by take-off: the statistics, bootstrap CIs
# over runs (resampling runs within each cell), and selective - random.
mechanism_h1 <- function(m, B = MECH_BOOT, seed = 20261020) {
  if (is.null(m)) return(NULL)
  r <- h1_per_run(m)
  cells <- list(all = rep(TRUE, nrow(r)), takeoff = r$takeoff, no_takeoff = !r$takeoff)
  diff_draws <- list()
  set.seed(seed)
  res <- do.call(rbind, lapply(names(cells), function(cl) {
    boots <- lapply(c("random", "selective"), function(cond) {
      d <- r[cells[[cl]] & r$nb.selective == cond, ]
      sums <- as.matrix(d[, H1_SUMS]); colnames(sums) <- names(H1_SUMS)
      est <- h1_stats(sums, d$n_early)
      bs <- t(replicate(B, h1_stats(sums, d$n_early, sample.int(nrow(d), replace = TRUE))))
      list(cond = cond, d = d, est = est, bs = bs)
    })
    rows <- lapply(boots, function(b) {
      ci <- apply(b$bs, 2, quantile, c(0.025, 0.975), na.rm = TRUE)
      data.frame(subset = cl, nb.selective = b$cond, runs = nrow(b$d), early_tx = sum(b$d$n_early),
                 statistic = names(b$est), estimate = unname(b$est),
                 lo = ci[1, ], hi = ci[2, ], row.names = NULL)
    })
    dif <- boots[[2]]$bs - boots[[1]]$bs
    diff_draws[[cl]] <<- list(est = boots[[2]]$est - boots[[1]]$est, draws = dif)
    ci <- apply(dif, 2, quantile, c(0.025, 0.975), na.rm = TRUE)
    rows[[3]] <- data.frame(subset = cl, nb.selective = "selective - random",
                            runs = NA, early_tx = NA, statistic = names(boots[[1]]$est),
                            estimate = unname(boots[[2]]$est - boots[[1]]$est),
                            lo = ci[1, ], hi = ci[2, ], row.names = NULL)
    do.call(rbind, rows)
  }))
  # prediction 3: is selective - random larger in runs that take off? Difference
  # of the two differences, with the independent bootstrap draws of each cell.
  did <- diff_draws$takeoff$draws - diff_draws$no_takeoff$draws
  ci <- apply(did, 2, quantile, c(0.025, 0.975), na.rm = TRUE)
  did <- data.frame(statistic = names(diff_draws$takeoff$est),
                    estimate = unname(diff_draws$takeoff$est - diff_draws$no_takeoff$est),
                    lo = ci[1, ], hi = ci[2, ], row.names = NULL)
  list(design = m$design, N = unique(m$runs$nb.N), runs_connected = nrow(r),
       early_rounds = (m$zeta + 1):(m$zeta + EARLY_ROUNDS), B = B, seed = seed,
       per_run = r, results = res,
       takeoff_minus_no_takeoff = did)
}


# H2 path redundancy (M1) ----

# Protective cuts with their outcome: was the susceptible endpoint infected in
# rounds r + 1 ... r + CUT_WINDOW, by whom, and is that a detour?
#
# The brief's detour (the infector is a common neighbour of the two endpoints)
# cannot be identified from the output: tie-events.csv records the NUMBER of
# common neighbours at the cut, not who they are, and the network itself is not
# exported. `detour_chain` is a proxy: the infector of the susceptible endpoint
# was itself infected by the cut's infected endpoint (a path I -> Z -> S).
# `detour_chain_tie_before` additionally requires the Z-S tie to have existed at
# the cut (formed before the outbreak or in a round <= the cut round).
h2_cuts <- function(m) {
  t <- m$ties[m$ties$event == "dissolve", ]
  is_cut <- (t$initiator.disease.state == "I" & t$partner.disease.state == "S") |
            (t$initiator.disease.state == "S" & t$partner.disease.state == "I")
  t <- t[is_cut, ]
  cuts <- data.frame(run = t$run, round = t$sim.round,
                     infected_id = ifelse(t$initiator.disease.state == "I", t$initiator.id, t$partner.id),
                     susceptible_id = ifelse(t$initiator.disease.state == "S", t$initiator.id, t$partner.id),
                     common_neighbours = t$common.neighbours, distance_after = t$distance.after)
  # the S endpoint's infection, if any (an agent is infected at most once per run)
  tx <- m$tx
  k_s <- match(paste(cuts$run, cuts$susceptible_id), paste(tx$run, tx$infectee.id))
  cuts$infected_round <- tx$sim.round[k_s]
  cuts$infector_id    <- tx$infector.id[k_s]
  cuts$infector_tie_formed <- tx$tie.formed.round[k_s]
  cuts$infected_within <- !is.na(cuts$infected_round) &
    cuts$infected_round > cuts$round & cuts$infected_round <= cuts$round + CUT_WINDOW
  # who infected the infector?
  k_z <- match(paste(cuts$run, cuts$infector_id), paste(tx$run, tx$infectee.id))
  cuts$infector_infected_by <- tx$infector.id[k_z]
  cuts$detour_chain <- cuts$infected_within & !is.na(cuts$infector_infected_by) &
    cuts$infector_infected_by == cuts$infected_id
  cuts$detour_chain_tie_before <- cuts$detour_chain & !is.na(cuts$infector_tie_formed) &
    cuts$infector_tie_formed <= cuts$round
  # run parameters; connected runs only, like every other analysis
  r <- m$runs[m$runs$connected, c("run", "nb.selective", "nb.alpha", "nb.gamma", "nb.N")]
  cuts <- merge(cuts, r, by = "run")
  cuts$alpha_bin <- cut(cuts$nb.alpha, MECH_ALPHA_BREAKS, include.lowest = TRUE)
  cuts$gamma_band <- cut(cuts$nb.gamma, c(MECH_GAMMAS, max(MECH_GAMMAS) + MECH_GAMMA_W),
                         labels = sprintf("%.3f-%.3f", MECH_GAMMAS, MECH_GAMMAS + MECH_GAMMA_W),
                         include.lowest = TRUE, right = FALSE)
  cuts
}

binom_ci <- function(x, n) {
  if (n == 0) return(c(NA_real_, NA_real_))
  binom.test(x, n)$conf.int[1:2]
}

# By alpha bin x gamma band (and pooled over gamma): P(infected within 5 rounds
# | protective cut) with exact binomial CIs, the detour shares among those later
# infections, and the descriptive distributions at the cut.
mechanism_h2 <- function(m, B = MECH_BOOT, seed = 20261021) {
  if (is.null(m)) return(NULL)
  cuts <- h2_cuts(m)
  summarise_bins <- function(d, by) {
    do.call(rbind, lapply(split(d, d[by], drop = TRUE), function(g) {
      x <- sum(g$infected_within); n <- nrow(g)
      ci <- binom_ci(x, n)
      xd <- sum(g$detour_chain); xt <- sum(g$detour_chain_tie_before)
      cid <- binom_ci(xd, x); cit <- binom_ci(xt, x)
      cbind(g[1, by, drop = FALSE],
            data.frame(runs = length(unique(g$run)), cuts = n, infected_within = x,
                       p_infected = x / n, p_lo = ci[1], p_hi = ci[2],
                       detour_chain_share = if (x > 0) xd / x else NA, detour_lo = cid[1], detour_hi = cid[2],
                       detour_chain_tie_before_share = if (x > 0) xt / x else NA,
                       detour_tb_lo = cit[1], detour_tb_hi = cit[2],
                       common_neighbours_mean = mean(g$common_neighbours),
                       common_neighbours_median = median(g$common_neighbours),
                       share_disconnected_after = mean(g$distance_after == -1, na.rm = TRUE),
                       distance_after_median = median(g$distance_after[g$distance_after >= 0], na.rm = TRUE),
                       distance_after_mean = mean(g$distance_after[g$distance_after >= 0], na.rm = TRUE)))
    }))
  }
  by_bin  <- summarise_bins(cuts, c("gamma_band", "alpha_bin"))
  by_alpha <- summarise_bins(cuts, "alpha_bin")
  rownames(by_bin) <- NULL; rownames(by_alpha) <- NULL
  by_alpha <- cbind(by_alpha, h2_run_bootstrap(cuts, by_alpha$alpha_bin, B, seed))
  by_alpha_gamma_boot <- h2_run_bootstrap_bins(cuts, B, seed)
  distance_table <- as.data.frame.matrix(table(cuts$alpha_bin, factor(cuts$distance_after)))
  list(design = m$design, N = unique(m$runs$nb.N), window = CUT_WINDOW,
       runs_connected = sum(m$runs$connected), cuts = nrow(cuts),
       by_alpha_gamma = by_bin, by_alpha = by_alpha, distance_after_by_alpha = distance_table,
       by_alpha_gamma_boot = by_alpha_gamma_boot,
       detour_primary = "detour_chain_tie_before", detour_sensitivity = "detour_chain",
       detour_note = paste("Both detour measures are proxies (tie-events.csv counts common neighbours but",
                           "does not identify them). Primary (decision of 21 Oct 2026):",
                           "detour_chain_tie_before = the susceptible endpoint's infector Z was infected by",
                           "the cut's infected endpoint I, and the Z-S tie existed at the cut.",
                           "Sensitivity: detour_chain = the I -> Z -> S chain without the tie condition."))
}

# For the figure (task 3c-fig): P(infected within the window | cut) per alpha
# bin x gamma band with run-level bootstrap CIs (resampling runs within each
# bin x band), and the mean alpha of the runs in each cell, which is where the
# point is drawn (as in Figure 9, plot_alpha_bins_by_gamma()).
h2_run_bootstrap_bins <- function(cuts, B = MECH_BOOT, seed = 20261021) {
  set.seed(seed)
  per_run <- aggregate(cbind(n = 1, inf = infected_within) ~ run + gamma_band + alpha_bin + nb.alpha,
                       data = cuts, FUN = sum)
  cells <- split(per_run, per_run[c("gamma_band", "alpha_bin")], drop = TRUE)
  out <- do.call(rbind, lapply(cells, function(d) {
    draws <- replicate(B, { i <- sample.int(nrow(d), replace = TRUE); sum(d$inf[i]) / sum(d$n[i]) })
    ci <- quantile(draws, c(0.025, 0.975), names = FALSE)
    data.frame(gamma_band = d$gamma_band[1], alpha_bin = d$alpha_bin[1], runs = nrow(d),
               alpha = mean(d$nb.alpha), cuts = sum(d$n), p_infected = sum(d$inf) / sum(d$n),
               lo = ci[1], hi = ci[2])
  }))
  rownames(out) <- NULL
  out
}

# Cuts cluster within runs (alpha is a run parameter), so the binomial CIs in
# mechanism_h2() treat dependent cuts as independent. Run-level bootstrap per
# alpha bin, pooled over gamma: resample runs within the bin, recompute the
# pooled proportions. Columns line up with `bins`.
h2_run_bootstrap <- function(cuts, bins, B = MECH_BOOT, seed = 20261021) {
  set.seed(seed)
  per_run <- aggregate(cbind(n = 1, inf = infected_within, tb = detour_chain_tie_before, ch = detour_chain) ~
                         run + alpha_bin, data = cuts, FUN = sum)
  q <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  do.call(rbind, lapply(as.character(bins), function(b) {
    d <- per_run[per_run$alpha_bin == b, ]
    draws <- replicate(B, {
      i <- sample.int(nrow(d), replace = TRUE)
      c(p = sum(d$inf[i]) / sum(d$n[i]), tb = sum(d$tb[i]) / sum(d$inf[i]), ch = sum(d$ch[i]) / sum(d$inf[i]))
    })
    data.frame(p_boot_lo = q(draws["p", ])[1], p_boot_hi = q(draws["p", ])[2],
               detour_tb_boot_lo = q(draws["tb", ])[1], detour_tb_boot_hi = q(draws["tb", ])[2],
               detour_chain_boot_lo = q(draws["ch", ])[1], detour_chain_boot_hi = q(draws["ch", ])[2])
  }))
}


# check 3 (brief): M1 / M2 outcomes against Run A / Run B at the same N ----

# Mean final size and take-off by condition, M vs the reference design, on
# connected runs; M1 is compared with Run A restricted to M1's gamma range.
mechanism_check3 <- function(m, reference, label, gamma_range = NULL) {
  if (is.null(m)) return(NULL)
  N <- unique(m$runs$nb.N)
  mr <- m$runs[m$runs$connected, ]
  ref <- reference[reference$nb.N %in% N, ]
  if (!is.null(gamma_range)) ref <- ref[ref$nb.gamma >= gamma_range[1] & ref$nb.gamma < gamma_range[2], ]
  ref_sel <- if ("nb.isselective" %in% names(ref)) ifelse(ref$nb.isselective == 1, "selective", "random") else
    as.character(ref$nb.selective)
  do.call(rbind, lapply(c("random", "selective"), function(cond) {
    a <- mr$net.dynamic.pct.rec[mr$nb.selective == cond]
    b <- ref$net.dynamic.pct.rec[ref_sel == cond]
    tt <- t.test(a, b)
    pt <- suppressWarnings(prop.test(c(sum(a > TAKEOFF_PCT), sum(b > TAKEOFF_PCT)), c(length(a), length(b))))
    data.frame(design = m$design, reference = label, N = paste(N, collapse = ","), nb.selective = cond,
               n_m = length(a), n_ref = length(b),
               mean_m = mean(a), mean_ref = mean(b), mean_diff = mean(a) - mean(b),
               mean_diff_lo = tt$conf.int[1], mean_diff_hi = tt$conf.int[2], p_mean = tt$p.value,
               takeoff_m = mean(a > TAKEOFF_PCT), takeoff_ref = mean(b > TAKEOFF_PCT),
               p_takeoff = pt$p.value)
  }))
}


# Holm correction over all comparisons of check 3 (2 batches x 2 conditions x
# mean / take-off = 8 tests). Decision of 21 Oct 2026, taken on the check alone,
# before the H1/H2 results were read.
mechanism_check3_holm <- function(tab) {
  if (is.null(tab) || nrow(tab) == 0) return(tab)
  adj <- p.adjust(c(tab$p_mean, tab$p_takeoff), method = "holm")
  tab$p_mean_holm    <- adj[seq_len(nrow(tab))]
  tab$p_takeoff_holm <- adj[nrow(tab) + seq_len(nrow(tab))]
  tab
}

# Diagnostic added to check 3 on 21 Oct 2026 (fixed before H1/H2 were read):
# per condition, a linear model of final size (%, connected runs) on batch
# (mechanism batch vs reference) + the varying parameters, so that a batch
# difference is not just a difference in the sampled parameters. M1 vs Run A:
# gamma 0.1-0.2, N = 240, covariates gamma + alpha + omega; M2 vs Run B:
# covariate gamma (omega = 0). Stop rule: any adjusted p < .00625.
mechanism_check3_adjusted <- function(m, reference, label, covariates, gamma_range = NULL) {
  if (is.null(m)) return(NULL)
  N <- unique(m$runs$nb.N)
  mr <- m$runs[m$runs$connected, ]
  ref <- reference[reference$nb.N %in% N, ]
  if (!is.null(gamma_range)) ref <- ref[ref$nb.gamma >= gamma_range[1] & ref$nb.gamma < gamma_range[2], ]
  ref_sel <- if ("nb.isselective" %in% names(ref)) ifelse(ref$nb.isselective == 1, "selective", "random") else
    as.character(ref$nb.selective)
  cols <- c("net.dynamic.pct.rec", covariates)
  do.call(rbind, lapply(c("random", "selective"), function(cond) {
    d <- rbind(cbind(mr[mr$nb.selective == cond, cols], batch = m$design),
               cbind(ref[ref_sel == cond, cols], batch = "reference"))
    d$batch <- factor(d$batch, levels = c("reference", m$design))
    fit <- lm(reformulate(c("batch", covariates), "net.dynamic.pct.rec"), data = d)
    co <- summary(fit)$coefficients[paste0("batch", m$design), ]
    ci <- confint(fit)[paste0("batch", m$design), ]
    means <- sapply(covariates, function(v) tapply(d[[v]], d$batch, mean))
    data.frame(design = m$design, reference = label, nb.selective = cond,
               covariates = paste(covariates, collapse = " + "),
               n_m = sum(d$batch == m$design), n_ref = sum(d$batch == "reference"),
               adj_diff = unname(co[1]), adj_lo = unname(ci[1]), adj_hi = unname(ci[2]), p = unname(co[4]),
               t(setNames(as.vector(means), as.vector(outer(c("ref", "m"), covariates, function(b, v) paste0("mean_", v, "_", b))))),
               check.names = FALSE)
  }))
}

# figures ----

# H1: the two statistics by condition and take-off, with run-bootstrap CIs.
plot_mechanism_h1 <- function(h1) {
  if (is.null(h1)) return(NULL)
  d <- h1$results[h1$results$nb.selective != "selective - random" &
                    h1$results$statistic %in% c("share_formed", "pair_r_sigma"), ]
  d$subset <- factor(d$subset, levels = c("all", "takeoff", "no_takeoff"),
                     labels = c("all runs", "take-off", "no take-off"))
  d$statistic <- factor(d$statistic, levels = c("share_formed", "pair_r_sigma"),
                        labels = c("share of early transmissions over ties formed during the outbreak",
                                   "mean risk perception r.sigma of early infector-infectee pairs"))
  d$nb.selective <- factor(d$nb.selective, levels = names(CONDITION_COLORS))
  ggplot(d, aes(subset, estimate, colour = nb.selective)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, linewidth = 0.6, position = position_dodge(0.45)) +
    geom_point(size = 2.6, position = position_dodge(0.45)) +
    facet_wrap(~ statistic, scales = "free_y", ncol = 2, labeller = label_wrap_gen(36)) +
    scale_colour_manual(values = CONDITION_COLORS) +
    labs(x = NULL, y = NULL, colour = "Contact selection",
         caption = paste0("Early phase: rounds ", min(h1$early_rounds), "-", max(h1$early_rounds),
                          " of the outbreak; take-off: final size > ", TAKEOFF_PCT, " %.",
                          "\nBars: 95 % bootstrap CIs over runs.")) +
    theme_selcor(legend_position = "bottom")
}

# H2: P(infected within the window | protective cut) by alpha bin and gamma
# band. Drawn with plot_alpha_bins_by_gamma() -- the function behind Figure 9 --
# so that colours, alpha axis and the shaded exclusion region are the same and
# the two figures can be read together. Run-level bootstrap CIs; alpha bins
# with fewer than `min_runs` connected runs (pooled over gamma) are left out.
# `shade`: the shaded region of the first tie-level batch, by the rule of every
# shaded figure (shade_of(shading, "tie1"), A13b); NULL draws none.
plot_mechanism_h2 <- function(h2, shade = NULL, min_runs = 30) {
  if (is.null(h2)) return(NULL)
  keep <- as.character(h2$by_alpha$alpha_bin[h2$by_alpha$runs >= min_runs])
  dropped <- h2$by_alpha[h2$by_alpha$runs < min_runs, ]
  d <- h2$by_alpha_gamma_boot[as.character(h2$by_alpha_gamma_boot$alpha_bin) %in% keep, ]
  bins <- data.frame(alpha = d$alpha, fit = d$p_infected, lo = d$lo, hi = d$hi,
                     gamma_band = factor(d$gamma_band))
  note <- paste0("Ribbons: 95 % bootstrap CIs over runs.",
                 if (nrow(dropped) > 0) paste0(" Not shown: α ",
                   paste(sub("^[\\[(]([^,]+),([^]]+)\\]$", "\\1-\\2", dropped$alpha_bin), collapse = ", "),
                   " (", paste(dropped$runs, collapse = ", "), " connected run",
                   if (sum(dropped$runs) == 1) "" else "s", ")."))
  plot_alpha_bins_by_gamma(bins, anchored_gamma = FALSE, shade = shade) +   # the colours of Figure 6
    labs(y = paste0("P(susceptible endpoint infected\nwithin ", h2$window, " rounds | protective cut)"),
         caption = note) +
    theme(plot.caption = element_text(size = 9, colour = "grey30"))
}


# H3 new ties (M1, adapting runs) ----
#
# Decision of 26 Oct 2026 (Leonard): the new-tie explanation of the
# moderate-clustering peak goes into the paper. The criteria were fixed before
# computing (Claude Science, H3_new_ties_criteria.md, quoted in section 8 of the
# mechanism analysis report; both internal, not in the repository);
# h3_new_ties.py is the Python reference these
# functions reproduce. Definitions as for H1/H2: a transmission runs over a new
# tie if tie.formed.round >= 0; connected runs only; take-off = final size >
# 10 %; alpha bins 0.1 wide and closed on the right, as pandas' cut() in the
# reference. transmissions.csv has no row for the index case (check 2:
# transmissions + 1 = ever infected), so "index case excluded" needs no filter.

H3_ALPHA_BREAKS  <- round(seq(0, 1, 0.1), 1)
H3_ALPHA_LABELS  <- sprintf("%.1f-%.1f", head(H3_ALPHA_BREAKS, -1), H3_ALPHA_BREAKS[-1])
H3_EARLY_ROUNDS  <- 10                                  # outbreak rounds 1-10 = rounds zeta + 1 ... zeta + 10
H3_MODERATE_BINS <- c("0.3-0.4", "0.4-0.5", "0.5-0.6")  # criterion (a)
H3_LOW_BIN       <- "0.0-0.1"                           # criteria (b) and (c)
H3_HIGH_BIN      <- "0.8-0.9"                           # criterion (b)

# Transmissions with what H3 needs beyond read_mechanism(): the infectee's
# number of infected neighbours (robustness) and, for new-tie transmissions,
# the common neighbours of the pair when the tie formed -- the 'form' row of
# that pair (either direction) and round in tie-events.csv. Matched run
# directory by run directory, so the form rows (about 3 million in M1) are not
# kept. cn_at_formation is NA for old ties and for unmatched new ties.
read_mechanism_h3 <- function(design, manifest) {
  if (!design_has_data(manifest)) return(NULL)
  rd <- function(d, file, cols) {
    x <- as.data.frame(data.table::fread(file.path(d, "data", "nunnerbuskens", file), sep = ";",
                                         select = cols, colClasses = list(character = "sim.uid")))
    x$run <- paste(basename(d), x$sim.uid, sep = "|")
    x
  }
  do.call(rbind, lapply(list.dirs(DESIGNS[[design]]$split, recursive = FALSE), function(d) {
    tx <- rd(d, "transmissions.csv", c("sim.uid", "sim.round", "infectee.id", "infector.id",
                                       "tie.formed.round", "infectee.infected.neighbours"))
    te <- rd(d, "tie-events.csv", c("sim.uid", "event", "initiator.id", "partner.id",
                                    "common.neighbours", "tie.formed.round"))
    te <- te[te$event == "form", ]
    pairs <- rbind(data.frame(run = te$run, i = te$initiator.id, j = te$partner.id,
                              f = te$tie.formed.round, cn = te$common.neighbours),
                   data.frame(run = te$run, i = te$partner.id, j = te$initiator.id,
                              f = te$tie.formed.round, cn = te$common.neighbours))
    pairs <- pairs[!duplicated(pairs[c("run", "i", "j", "f")]), ]
    hit <- match(paste(tx$run, tx$infector.id, tx$infectee.id, tx$tie.formed.round),
                 paste(pairs$run, pairs$i, pairs$j, pairs$f))
    tx$cn_at_formation <- ifelse(tx$tie.formed.round >= 0, pairs$cn[hit], NA)
    tx[c("run", "sim.round", "tie.formed.round", "infectee.infected.neighbours", "cn_at_formation")]
  }))
}

# Per run: transmissions over pre-outbreak and new ties, those in outbreak
# rounds 1-10, new-tie transmissions without a common neighbour at formation,
# and the robustness counts (infectee with exactly one infected neighbour, so
# the infector is unambiguous).
h3_per_run <- function(runs, tx, zeta) {
  r <- runs[c("run", "nb.alpha", "connected", "takeoff", "net.dynamic.pct.rec")]
  r$alpha_bin <- cut(r$nb.alpha, H3_ALPHA_BREAKS, labels = H3_ALPHA_LABELS, include.lowest = TRUE)
  new    <- tx$tie.formed.round >= 0
  early  <- tx$sim.round > zeta & tx$sim.round <= zeta + H3_EARLY_ROUNDS
  bridge <- new & !is.na(tx$cn_at_formation) & tx$cn_at_formation == 0
  unamb  <- tx$infectee.infected.neighbours == 1
  f <- factor(tx$run, levels = r$run)
  cnt <- function(x) as.vector(tapply(x, f, sum, default = 0))
  r$n_tx <- as.vector(table(f)); r$n_new <- cnt(new); r$n_old <- r$n_tx - r$n_new
  r$n_early <- cnt(early); r$n_early_new <- cnt(early & new)
  r$n_new_bridge <- cnt(bridge)
  r$n_unamb <- cnt(unamb); r$n_unamb_new <- cnt(unamb & new)
  r
}

# Per alpha bin (connected runs): mean infections per run over pre-outbreak and
# new ties with run-bootstrap CIs (resampling runs within the bin), the mean
# final size, and the pooled shares in take-off runs; then criteria (a)-(c) of
# the criteria file as written, the match rate of the form rows and the
# robustness shares. A share with no transmissions to divide by is NA (the
# Python reference writes 0 there; only the 3-run bin 0.9-1.0 is affected).
mechanism_h3 <- function(m, tx, B = MECH_BOOT, seed = 20261026) {
  if (is.null(m) || is.null(tx)) return(NULL)
  r  <- h3_per_run(m$runs, tx, m$zeta)
  rc <- r[r$connected, ]
  bins <- levels(droplevels(rc$alpha_bin))
  set.seed(seed)
  boot <- setNames(lapply(bins, function(b) {
    X <- as.matrix(rc[rc$alpha_bin == b, c("n_old", "n_new", "net.dynamic.pct.rec")])
    list(est = colMeans(X),
         draws = t(replicate(B, colMeans(X[sample.int(nrow(X), replace = TRUE), , drop = FALSE]))))
  }), bins)
  q <- function(x) quantile(x, c(0.025, 0.975), names = FALSE)
  ratio <- function(x, y) if (sum(y) > 0) sum(x) / sum(y) else NA_real_
  by_alpha <- do.call(rbind, lapply(bins, function(b) {
    d <- rc[rc$alpha_bin == b, ]; to <- d[d$takeoff, ]
    e <- boot[[b]]$est; dr <- boot[[b]]$draws
    data.frame(alpha_bin = b, runs = nrow(d), takeoff_runs = nrow(to), alpha = mean(d$nb.alpha),
               mean_final_pct = e[["net.dynamic.pct.rec"]],
               mean_inf_old = e[["n_old"]], old_lo = q(dr[, "n_old"])[1], old_hi = q(dr[, "n_old"])[2],
               mean_inf_new = e[["n_new"]], new_lo = q(dr[, "n_new"])[1], new_hi = q(dr[, "n_new"])[2],
               share_new_takeoff = ratio(to$n_new, to$n_tx),
               share_new_early_takeoff = ratio(to$n_early_new, to$n_early),
               share_bridge_of_new_takeoff = ratio(to$n_new_bridge, to$n_new),
               share_unamb_takeoff = ratio(to$n_unamb, to$n_tx),
               share_new_unamb_takeoff = ratio(to$n_unamb_new, to$n_unamb),
               n_unamb_takeoff = sum(to$n_unamb))
  }))
  peak_new <- by_alpha$alpha_bin[which.max(by_alpha$mean_inf_new)]
  peak_fs  <- by_alpha$alpha_bin[which.max(by_alpha$mean_final_pct)]
  diff_new <- function(b1, b2) {
    dd <- boot[[b1]]$draws[, "n_new"] - boot[[b2]]$draws[, "n_new"]
    c(diff = boot[[b1]]$est[["n_new"]] - boot[[b2]]$est[["n_new"]], lo = q(dd)[1], hi = q(dd)[2])
  }
  d_low <- diff_new(peak_new, H3_LOW_BIN); d_high <- diff_new(peak_new, H3_HIGH_BIN)
  total <- function(b) sum(boot[[b]]$est[c("n_old", "n_new")])
  rise_total <- total(peak_fs) - total(H3_LOW_BIN)
  rise_new   <- boot[[peak_fs]]$est[["n_new"]] - boot[[H3_LOW_BIN]]$est[["n_new"]]
  crit <- list(peak_new_bin = peak_new, peak_final_size_bin = peak_fs,
               a_peak_new_moderate = peak_new %in% H3_MODERATE_BINS,
               b_diff_vs_low = d_low, b_diff_vs_high = d_high,
               b_both_ci_exclude_0 = unname(d_low["lo"] > 0 && d_high["lo"] > 0),
               c_rise_total = rise_total, c_rise_new = rise_new, c_new_share_of_rise = rise_new / rise_total)
  crit$c_more_than_half <- crit$c_new_share_of_rise > 0.5
  crit$supported <- crit$a_peak_new_moderate && crit$b_both_ci_exclude_0 && crit$c_more_than_half
  new_tx <- tx$tie.formed.round >= 0
  list(design = m$design, N = unique(m$runs$nb.N), runs_connected = nrow(rc),
       early_rounds = m$zeta + c(1, H3_EARLY_ROUNDS), B = B, seed = seed,
       by_alpha = by_alpha, criteria = crit,
       form_match_rate = mean(!is.na(tx$cn_at_formation[new_tx])), new_tie_transmissions = sum(new_tx))
}

# H3 figure, in the look of the other print figures (A7, 27 Oct): bars and
# points at each bin's mean alpha, the shaded region where the connectivity
# exclusion grows, theme_minimal at size 12 with bold axis titles, titled
# legends collected on the right (below the panels they took the panels'
# height) and colours from the viridis pair of the pp figures; no caption in
# the image (the LaTeX caption carries it, incl. that bins with fewer than
# `min_runs` connected runs, i.e. alpha 0.9-1, are left out).
# A: mean infections per run, stacked (grey: ties that existed before the
# outbreak; new ties at the bottom, with the run-bootstrap CI of that part).
# B: in take-off runs, the share of transmissions over new ties (all rounds;
# outbreak rounds 1-10) and the share of new-tie transmissions whose tie had no
# common neighbour when it formed. `shade`: as in plot_mechanism_h2().
plot_mechanism_h3 <- function(h3, shade = NULL, min_runs = 30) {
  if (is.null(h3)) return(NULL)
  d <- h3$by_alpha[h3$by_alpha$runs >= min_runs, ]
  pal <- PAL_SHARE                      # viridis(3, begin = 0.2, end = 0.65), R/00_theme.R
  shade <- if (!is.null(shade)) exclusion_shade(shade[[1]], shade[[2]])
  x_title <- labs(x = FIG_LABELS$alpha)
  x_breaks <- scale_x_continuous(breaks = seq(0, 1, 0.25))   # the same alpha ticks in (a) and (b)
  look <- theme_selcor() + theme(legend.key.height = unit(1.8, "lines"))
  ties <- c("ties existing before\nthe outbreak", "ties formed during\nthe outbreak")
  stacked <- rbind(data.frame(alpha = d$alpha, tie = ties[1], value = d$mean_inf_old),
                   data.frame(alpha = d$alpha, tie = ties[2], value = d$mean_inf_new))
  stacked$tie <- factor(stacked$tie, levels = ties)   # first level on top: new ties at the bottom
  pa <- ggplot(stacked, aes(alpha, value)) + shade +
    geom_col(aes(fill = tie), width = 0.08) +
    geom_errorbar(data = d, aes(x = alpha, ymin = new_lo, ymax = new_hi), inherit.aes = FALSE,
                  width = 0.03, linewidth = FIG_BAR_LINEWIDTH) +
    scale_fill_manual(values = setNames(unname(PAL_TIE), ties)) +
    x_breaks + x_title + labs(y = "Mean infections per run", fill = "Infections over") + look
  shares <- c("over new ties", sprintf("over new ties,\nfirst %d time steps", H3_EARLY_ROUNDS),
              "of these: no common\nneighbor at formation")
  long <- rbind(data.frame(alpha = d$alpha, what = shares[1], value = 100 * d$share_new_takeoff),
                data.frame(alpha = d$alpha, what = shares[2], value = 100 * d$share_new_early_takeoff),
                data.frame(alpha = d$alpha, what = shares[3], value = 100 * d$share_bridge_of_new_takeoff))
  long$what <- factor(long$what, levels = shares)
  pb <- ggplot(long, aes(alpha, value, colour = what, linetype = what)) + shade +
    geom_line(linewidth = FIG_LINEWIDTH) + geom_point(size = FIG_POINT_SIZE) +
    scale_colour_manual(values = setNames(pal, shares)) +
    scale_linetype_manual(values = setNames(c("solid", "dashed", "dotted"), shares)) +
    scale_y_continuous(limits = c(0, NA)) +
    x_breaks + x_title + labs(y = "Share in take-off runs (%)", colour = "Transmissions",
                   linetype = "Transmissions") + look
  # panel tags as the LaTeX subfigure labels elsewhere: (a), (b)
  (pa | pb) + plot_layout(axis_titles = "collect", guides = "collect") +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
    theme(legend.position = "right")
}

# Tie-level routes by H_G at the outbreak's start (A33, 25 Nov 2026) ----
# Claude Science's tie_mechanism.py (per_run(), contrasts()) on both tie-level
# batches, adopted by the rule of a_results_2026-11-25.md (A2): with whom new
# ties form and over which ties infections travel, selective - random, in the
# first batch (m1) by H_G bin and in the second (m2, omega = 0) overall. Per run,
# from the files read_mechanism() and read_mechanism_h3() read (summary,
# tie-events, transmissions): the share of formed ties with |delta r| > 0.2
# (delta r: absolute difference in r.sigma), the shares of transmissions over
# new ties (tie.formed.round != -1), with |delta r| > 0.2 and both, and the index
# case's risk perception (minus the population mean) and degree. Connected runs
# only (path length < 100); transmission measures in runs that take off (> 10 %).
# A42: the dissolved ties ("cuts") as in tie_mechanism.py: their mean |delta r|
# (cut_dr) and the share that leave the two agents without a common neighbour,
# i.e. local bridges (cut_bridge: distance.after == -1 or >= 3; a cut without a
# distance counts as not a bridge, as there). NA in a run without a cut.
ROUTE_CROSS <- 0.2
ROUTE_MEASURES <- data.frame(
  measure = c("takeoff", "cross_form", "cut_dr", "cut_bridge", "newtie_tr", "cross_tr", "newcross_tr", "index_r_rel",
              "index_degree"),
  subset  = c("all", "all", "all", "all", "takeoff", "takeoff", "takeoff", "all", "all"),
  label   = c("take-off, share", "share of formed ties with |Δr| > 0.2", "|Δr| of dissolved ties",
              "share of cuts leaving no common neighbour", "share of transmissions over new ties",
              "share of transmissions with |Δr| > 0.2", "share of transmissions over new ties with |Δr| > 0.2",
              "risk perception of the index case − population mean", "degree of the index case"),
  stringsAsFactors = FALSE)

# One row per run of the batch (key `run` as in read_mechanism()); a share with
# nothing to divide by (no tie formed, no transmission) is NA.
route_runs <- function(design, manifest) {
  if (!design_has_data(manifest)) return(NULL)
  rd <- function(d, file, cols) {
    x <- as.data.frame(data.table::fread(file.path(d, "data", "nunnerbuskens", file), sep = ";",
                                         select = cols, colClasses = list(character = "sim.uid")))
    x$run <- paste(basename(d), x$sim.uid, sep = "|")
    x
  }
  do.call(rbind, lapply(list.dirs(DESIGNS[[design]]$split, recursive = FALSE), function(d) {
    ss <- rd(d, "simulation-summary.csv", c("sim.uid", "nb.selective", "nb.omega", "nb.r.sigma.av",
                                            "net.pathlength.pre.epidemic.av", HG_VAR, "net.dynamic.pct.rec",
                                            "index.r.sigma", "index.degree"))
    te <- rd(d, "tie-events.csv", c("sim.uid", "event", "initiator.r.sigma", "partner.r.sigma", "distance.after"))
    cut <- te[te$event == "dissolve", ]
    te <- te[te$event == "form", ]
    tx <- rd(d, "transmissions.csv", c("sim.uid", "infectee.r.sigma", "infector.r.sigma", "tie.formed.round"))
    f_te <- factor(te$run, levels = ss$run)
    f_cut <- factor(cut$run, levels = ss$run)
    f_tx <- factor(tx$run, levels = ss$run)
    share <- function(x, f) as.vector(tapply(x, f, mean))
    dr <- abs(tx$infectee.r.sigma - tx$infector.r.sigma)
    new <- tx$tie.formed.round != -1
    data.frame(run = ss$run, selective = ss$nb.selective %in% c("true", TRUE), omega = ss$nb.omega, hg = ss[[HG_VAR]],
               connected = ss$net.pathlength.pre.epidemic.av < 100, takeoff = ss$net.dynamic.pct.rec > TAKEOFF_PCT,
               cross_form = share(abs(te$initiator.r.sigma - te$partner.r.sigma) > ROUTE_CROSS, f_te),
               cut_dr = share(abs(cut$initiator.r.sigma - cut$partner.r.sigma), f_cut),
               cut_bridge = share(!is.na(cut$distance.after) & (cut$distance.after == -1 | cut$distance.after >= 3), f_cut),
               newtie_tr = share(new, f_tx), cross_tr = share(dr > ROUTE_CROSS, f_tx),
               newcross_tr = share(new & dr > ROUTE_CROSS, f_tx),
               index_r_rel = ss$index.r.sigma - ss$nb.r.sigma.av, index_degree = ss$index.degree)
  }))
}

# Selective - random per measure, as contrasts() of tie_mechanism.py: run-level
# means, Welch standard error, +- 1.96 SE; by HG_BANDS (by_hg) or over all runs
# ("all"). se_random / se_selective: the standard errors of the two means.
route_contrasts <- function(runs, by_hg) {
  if (is.null(runs)) return(NULL)
  r <- runs[runs$connected, ]
  r$bin <- if (by_hg) HG_BAND_LABELS[findInterval(r$hg, vapply(HG_BANDS[-1], `[`, 0, 1)) + 1] else "all"
  do.call(rbind, lapply(seq_len(nrow(ROUTE_MEASURES)), function(k) {
    m <- ROUTE_MEASURES[k, ]
    d <- if (m$subset == "takeoff") r[r$takeoff, ] else r
    do.call(rbind, lapply(intersect(c(HG_BAND_LABELS, "all"), d$bin), function(b) {
      x <- d[d$bin == b, ]
      s1 <- as.numeric(x[[m$measure]][x$selective])
      s0 <- as.numeric(x[[m$measure]][!x$selective])
      s1 <- s1[!is.na(s1)]
      s0 <- s0[!is.na(s0)]
      diff <- mean(s1) - mean(s0)
      se <- sqrt(var(s1) / length(s1) + var(s0) / length(s0))
      data.frame(measure = m$measure, label = m$label, subset = m$subset, bin = b, random = mean(s0),
                 selective = mean(s1), diff = diff, lo = diff - 1.96 * se, hi = diff + 1.96 * se,
                 n_rand = length(s0), n_sel = length(s1), se_random = sd(s0) / sqrt(length(s0)),
                 se_selective = sd(s1) / sqrt(length(s1)))
    }))
  }))
}

# Both batches in one table: m1 by H_G bin, m2 overall (batch "tie1", "tie2").
mechanism_routes <- function(runs_m1, runs_m2) {
  if (is.null(runs_m1) || is.null(runs_m2)) return(NULL)
  rbind(cbind(batch = "tie1", route_contrasts(runs_m1, by_hg = TRUE)),
        cbind(batch = "tie2", route_contrasts(runs_m2, by_hg = FALSE)))
}

write_routes_csv <- function(routes, path = "reports/mech_routes.csv") {
  if (is.null(routes)) return(NULL)
  write.csv(routes, path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}

# mechanism_macros.tex keys of the routes (A33); h1 = the lowest H_G bin of the
# first batch, w0 = the second batch (omega = 0). Shares of formed ties as
# integer percent, shares of transmissions with one decimal, differences in pp
# with their interval in the style of \ppe; the index case: the largest absolute
# difference across the six bins and the second batch, and whether every
# interval includes 0 ("yes" / "no"). A42: the formed-tie shares in every bin
# (h2-h6), and per bin and in the second batch the cuts' mean |delta r| (two
# decimals) and share of local bridges (integer percent), with a summary key
# each: "yes" if selective - random has lo <= 0 in every bin and in the second
# batch (selective reduction does not cut more different or more bridging ties).
route_macro_values <- function(routes) {
  if (is.null(routes)) return(NULL)
  g <- function(measure, bin, col) routes[[col]][routes$measure == measure & routes$bin == bin]
  pct0 <- function(x) sprintf("%.0f", 100 * x)
  pct1 <- function(x) sprintf("%.1f", 100 * x)
  dec2 <- function(x) sprintf("%.2f", x)
  ppe <- function(measure, bin) sprintf("$%s$~pp [$%s$, $%s$]", fmt_pp(100 * g(measure, bin, "diff"), sign = TRUE),
                                        fmt_pp(100 * g(measure, bin, "lo")), fmt_pp(100 * g(measure, bin, "hi")))
  h1 <- HG_BAND_LABELS[1]
  idx <- routes[routes$measure %in% c("index_r_rel", "index_degree"), ]
  largest <- function(m) max(abs(idx$diff[idx$measure == m]))
  in0 <- function(m) if (all(idx$lo[idx$measure == m] <= 0 & idx$hi[idx$measure == m] >= 0)) "yes" else "no"
  bin_of <- function(k) if (k == "w0") "all" else HG_BAND_LABELS[as.integer(sub("^h", "", k))]
  by_cond <- function(prefix, measure, ks, fmt) unlist(lapply(ks, function(k)
    setNames(c(fmt(g(measure, bin_of(k), "random")), fmt(g(measure, bin_of(k), "selective"))),
             paste0(prefix, c("-r-", "-s-"), k))))
  notmore <- function(m) if (all(routes$lo[routes$measure == m] <= 0)) "yes" else "no"
  hw <- c(paste0("h", seq_along(HG_BAND_LABELS)), "w0")
  c("route-form-r-h1" = pct0(g("cross_form", h1, "random")), "route-form-s-h1" = pct0(g("cross_form", h1, "selective")),
    by_cond("route-form", "cross_form", paste0("h", seq_along(HG_BAND_LABELS)[-1]), pct0),
    "route-form-r-w0" = pct0(g("cross_form", "all", "random")), "route-form-s-w0" = pct0(g("cross_form", "all", "selective")),
    by_cond("route-cutdr", "cut_dr", hw, dec2), "route-cutdr-notmore" = notmore("cut_dr"),
    by_cond("route-cutbridge", "cut_bridge", hw, pct0), "route-cutbridge-notmore" = notmore("cut_bridge"),
    "route-newcross-r-h1" = pct1(g("newcross_tr", h1, "random")),
    "route-newcross-s-h1" = pct1(g("newcross_tr", h1, "selective")),
    "route-newcross-r-w0" = pct1(g("newcross_tr", "all", "random")),
    "route-newcross-s-w0" = pct1(g("newcross_tr", "all", "selective")),
    setNames(vapply(HG_BAND_LABELS, function(b) ppe("newtie_tr", b), ""), paste0("route-new-d-h", seq_along(HG_BAND_LABELS))),
    "route-new-d-w0" = ppe("newtie_tr", "all"),
    "route-to-d-w0" = ppe("takeoff", "all"),
    "route-idx-r" = sprintf("%.3f", largest("index_r_rel")), "route-idx-r-in0" = in0("index_r_rel"),
    "route-idx-deg" = sprintf("%.2f", largest("index_degree")), "route-idx-deg-in0" = in0("index_degree"))
}

# The small figure (140 x 60 mm): (a) share of formed ties with |delta r| > 0.2
# by condition (mean, 95 % interval of the mean), (b) selective - random in the
# share of transmissions over new ties (pp, 95 % interval); the omega = 0 batch
# at the left of each panel behind a dotted line, then the H_G bins of the first
# batch (labels and x title as Figure 2 by H_G, A32).
# The panels are about 26 mm high: what each shows is its title (set as the
# panel titles of Figures 1 and 3), the y axes carry the unit only.
ROUTE_TITLES <- c(form = "Formed ties with |Δr| > 0.2", new = "Transmissions over new ties,\nselective − random")
ROUTE_Y      <- c(form = "Share (%)", new = "Difference (pp)")
# head room above the data, so that the panel titles keep clear of the points and intervals
ROUTE_EXPAND <- expansion(mult = c(0.05, 0.15))
plot_mechanism_routes <- function(routes) {
  if (is.null(routes)) return(NULL)
  cats <- c("ω = 0", HG_BAND_DISPLAY)
  cat_of <- function(bin) factor(ifelse(bin == "all", "ω = 0", HG_BAND_DISPLAY[match(bin, HG_BAND_LABELS)]), levels = cats)
  f <- routes[routes$measure == "cross_form", ]
  lev <- rbind(data.frame(cat = cat_of(f$bin), condition = "random", value = 100 * f$random,
                          lo = 100 * (f$random - 1.96 * f$se_random), hi = 100 * (f$random + 1.96 * f$se_random)),
               data.frame(cat = cat_of(f$bin), condition = "selective", value = 100 * f$selective,
                          lo = 100 * (f$selective - 1.96 * f$se_selective), hi = 100 * (f$selective + 1.96 * f$se_selective)))
  lev$condition <- factor(lev$condition, levels = names(PAL_CONDITION))
  n <- routes[routes$measure == "newtie_tr", ]
  dif <- data.frame(cat = cat_of(n$bin), value = 100 * n$diff, lo = 100 * n$lo, hi = 100 * n$hi,
                    design = ifelse(n$batch == "tie2", "w0", "main"))
  sep <- geom_vline(xintercept = 1.5, colour = FIG_REF_COLOUR, linewidth = FIG_BAR_LINEWIDTH, linetype = "dotted")
  look <- list(scale_x_discrete(drop = FALSE), labs(x = HG_AXIS_TITLE), theme_selcor(),
               theme(axis.text.x = element_text(angle = 45, hjust = 1)))
  dodge <- position_dodge(width = 0.5)
  pa <- ggplot(lev, aes(cat, value, colour = condition)) + sep +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.3, linewidth = FIG_BAR_LINEWIDTH, position = dodge) +
    geom_point(size = FIG_ESTIMATE_SIZE * 0.8, position = dodge) +
    scale_colour_manual(values = PAL_CONDITION) +
    scale_y_continuous(limits = c(0, NA), expand = ROUTE_EXPAND) +
    look + labs(title = ROUTE_TITLES[["form"]], y = ROUTE_Y[["form"]], colour = "Type of contact reduction")
  pb <- ggplot(dif, aes(cat, value, colour = design)) + sep +
    geom_hline(yintercept = 0, colour = FIG_REF_COLOUR, linewidth = FIG_BAR_LINEWIDTH) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, linewidth = FIG_BAR_LINEWIDTH) +
    geom_point(size = FIG_ESTIMATE_SIZE * 0.8) +
    scale_colour_manual(values = c(main = PAL_DESIGN[["main"]], w0 = PAL_DESIGN[["comparison"]]), guide = "none") +
    scale_y_continuous(expand = ROUTE_EXPAND) +
    look + labs(title = ROUTE_TITLES[["new"]], y = ROUTE_Y[["new"]])
  (pa | pb) + plot_layout(axis_titles = "collect", guides = "collect") +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
    theme_selcor_panel_title() &
    theme(plot.title = element_text(margin = margin(b = 7)),   # 1 mm and more above the separator line
          legend.position = "bottom", legend.direction = "horizontal", legend.title.position = "left",
          legend.key.spacing.x = unit(4, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(1, "mm"))
}

# PDF next to the print PNG (plots/print/<name>.pdf), same size at FIG_DPI.
export_pdf_if <- function(plot, name, width, height) {
  if (is.null(plot)) return(NULL)
  dir.create("./plots/print/", recursive = TRUE, showWarnings = FALSE)
  grDevices::cairo_pdf(paste0("./plots/print/", name, ".pdf"), width = width / FIG_DPI, height = height / FIG_DPI)
  print(plot)
  grDevices::dev.off()
  invisible(NULL)
}

# reports/mechanism_macros.tex for the manuscript, in the style of
# ame_pp_macros.tex: \mech{key} prints the value; an unknown key prints ??key??
# in bold and warns. Bins: a0 = alpha 0.0-0.1, a4 = 0.4-0.5, a8 = 0.8-0.9.
# A33: the route keys after the H3 keys (route_macro_values()).
write_mechanism_macros <- function(h3, path = "reports/mechanism_macros.tex", routes = NULL) {
  if (is.null(h3)) return(NULL)
  ba <- h3$by_alpha; cr <- h3$criteria
  at <- function(col, bin) ba[[col]][ba$alpha_bin == bin]
  one <- function(x) sprintf("%.1f", x)
  pct <- function(x) sprintf("%.0f", 100 * x)
  ci  <- function(lo, hi) sprintf("[%s, %s]", one(lo), one(hi))
  bins <- c(a0 = "0.0-0.1", a4 = "0.4-0.5", a8 = "0.8-0.9")
  per_bin <- unlist(lapply(names(bins), function(k) {
    b <- bins[[k]]
    setNames(c(one(at("mean_inf_new", b)), ci(at("new_lo", b), at("new_hi", b)),
               pct(at("share_new_takeoff", b)), pct(at("share_new_early_takeoff", b)),
               pct(at("share_new_unamb_takeoff", b))),
             paste0(c("h3-newinf-", "h3-newinf-ci-", "h3-share-all-", "h3-share-early-", "h3-robust-"), k))
  }))
  vals <- c(per_bin,
            "h3-nocn-a4"    = pct(at("share_bridge_of_new_takeoff", bins[["a4"]])),
            "h3-rise-share" = pct(cr$c_new_share_of_rise),
            "h3-diff-a0"    = one(cr$b_diff_vs_low[["diff"]]),
            "h3-diff-a0-ci" = ci(cr$b_diff_vs_low[["lo"]], cr$b_diff_vs_low[["hi"]]),
            "h3-diff-a8"    = one(cr$b_diff_vs_high[["diff"]]),
            "h3-diff-a8-ci" = ci(cr$b_diff_vs_high[["lo"]], cr$b_diff_vs_high[["hi"]]),
            "h3-runs"       = sprintf("\\num{%d}", h3$runs_connected),
            route_macro_values(routes))
  lines <- c(
    "% Generated by target mechanism_macros of SelSWIDM-analysis (R/05_mechanism.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". H3 new ties, batch ", toupper(h3$design),
           ", connected runs; bins a0 = alpha 0.0-0.1, a4 = 0.4-0.5, a8 = 0.8-0.9."),
    "% Rounding: infections per run, their differences and intervals with one decimal (sprintf %.1f);",
    "% shares as integer percent without the % sign (sprintf %.0f of 100 x share); counts in \\num{}.",
    if (!is.null(routes)) paste("% route-* (A33): tie-level routes, first batch by H_G bin (h1 = lowest), second",
                                "batch (w0); see route_macro_values()."),
    "% \\mech{key}: the value. An unknown key prints ??key?? and warns.",
    paste0("\\providecommand{\\mech}[1]{\\ifcsname mech@#1\\endcsname\\csname mech@#1\\endcsname",
           "\\else\\textbf{??#1??}\\PackageWarning{mechanism_macros}{Unknown mechanism key `#1'}\\fi}"),
    "",
    sprintf("\\expandafter\\def\\csname mech@%s\\endcsname{%s}", names(vals), vals))
  writeLines(lines, path, useBytes = TRUE)
  path
}
