# Mechanism analysis (R/05_mechanism.R).   Rscript tests/test_mechanism.R
#   1. The brief's definitions on a hand-built example with known answers.
#   2. On the data under MECHANISM_DATA_ROOT (development data until task 3c):
#      check 2, run keys, the round convention, and the targets' shapes.
source("tests/setup.R")


cat("\n## definitions on a hand-built example\n")
runs <- data.frame(run = c("a|1#1#1", "a|1#2#1", "b|1#1#1"),
                   nb.selective = factor(c("selective", "random", "selective"), levels = c("random", "selective")),
                   nb.alpha = c(0.45, 0.45, 0.85), nb.gamma = c(0.11, 0.11, 0.18), nb.N = 80,
                   net.dynamic.pct.rec = c(50, 5, 40), connected = c(TRUE, TRUE, TRUE),
                   takeoff = c(TRUE, FALSE, TRUE), stringsAsFactors = FALSE)
tx <- data.frame(
  run              = c("a|1#1#1", "a|1#1#1", "a|1#1#1", "a|1#1#1", "a|1#2#1", "a|1#1#1", "a|1#1#1", "a|1#1#1"),
  sim.round        = c(11,        13,        15,        16,        12,        21,        21,        26),
  infectee.id      = c(2,         3,         4,         5,         7,         9,         11,        12),
  infector.id      = c(1,         2,         2,         4,         6,         8,         20,        8),
  infectee.r.sigma = c(0.2,       0.4,       0.6,       0.9,       0.5,       0.5,       0.5,       0.5),
  infector.r.sigma = c(0.4,       0.2,       0.2,       0.6,       0.7,       0.5,       0.5,       0.5),
  tie.formed.round = c(-1,        12,        14,        -1,        -1,        -1,        19,        -1))
m <- list(design = "toy", runs = runs, tx = tx)
p <- h1_per_run(m)
r1 <- p[p$run == "a|1#1#1", ]
check("early phase = rounds 11-15: the round-16 and later transmissions are not early", r1$n_early == 3)
check("share over outbreak-formed ties (tie.formed.round >= 0): 2 of 3", r1$n_early_formed == 2)
check("pair r.sigma summed over early pairs: (0.3 + 0.3 + 0.4)", isTRUE(all.equal(r1$sum_pair_rs, 1.0)))
check("a run without early transmissions counts 0", p$n_early[p$run == "b|1#1#1"] == 0)
h1 <- mechanism_h1(m, B = 50)
check("mechanism_h1: pooled share for selective, all runs = 2/3",
      isTRUE(all.equal(h1$results$estimate[h1$results$subset == "all" & h1$results$nb.selective == "selective" &
                                             h1$results$statistic == "share_formed"], 2 / 3)))
check("... with a selective - random row per statistic and subset",
      sum(h1$results$nb.selective == "selective - random") == 3 * length(H1_SUMS))

ties <- data.frame(
  run = "a|1#1#1",
  sim.round = c(20, 20, 20, 20, 20),
  event = c("dissolve", "dissolve", "dissolve", "dissolve", "form"),
  initiator.id = c(8, 12, 30, 13, 8), partner.id = c(9, 8, 31, 8, 40),
  initiator.disease.state = c("I", "S", "S", "S", "I"), partner.disease.state = c("S", "I", "S", "I", "S"),
  common.neighbours = c(2, 1, 0, 3, 0), distance.after = c(2, 3, 2, -1, NA), tie.formed.round = -1)
# tx: agent 9 infected in round 21 by 8 (the cut's own infected endpoint, not a detour);
# agent 12 infected in round 26 (6 rounds after the cut: outside the window);
# agent 13 never infected
m2 <- list(design = "toy", runs = runs, tx = tx, ties = ties)
cuts <- h2_cuts(m2)
check("protective cuts: dissolve with one I and one S endpoint (3 of 5 events)", nrow(cuts) == 3)
check("the S endpoint is identified whichever side initiated",
      setequal(cuts$susceptible_id, c(9, 12, 13)) && all(cuts$infected_id == 8))
check("infected within rounds r+1 ... r+5: agent 9 (round 21) yes, agent 12 (round 26) no, agent 13 no",
      identical(cuts$infected_within[order(cuts$susceptible_id)], c(TRUE, FALSE, FALSE)))
# detour proxy: S infected by Z, and Z infected by the cut's I endpoint
tx_d <- rbind(tx, data.frame(run = "a|1#1#1", sim.round = c(18, 22), infectee.id = c(50, 13),
                             infector.id = c(8, 50), infectee.r.sigma = 0.5, infector.r.sigma = 0.5,
                             tie.formed.round = c(-1, 19)))
cd <- h2_cuts(list(design = "toy", runs = runs, tx = tx_d, ties = ties))
c13 <- cd[cd$susceptible_id == 13, ]
check("detour proxy: 8 -> 50 -> 13 within the window counts as a detour chain",
      c13$infected_within && c13$detour_chain)
check("... and its Z-S tie (formed round 19 <= cut round 20) existed at the cut", c13$detour_chain_tie_before)
check("a direct re-infection by the cut's own I endpoint is not a detour", !cd$detour_chain[cd$susceptible_id == 9])
h2 <- mechanism_h2(list(design = "toy", runs = runs, tx = tx_d, ties = ties))
check("mechanism_h2: P(infected within 5 | cut) = 2/3 in the one populated bin",
      isTRUE(all.equal(h2$by_alpha$p_infected, 2 / 3)) && h2$by_alpha$cuts == 3)
check("... detour-chain share among those infections = 1/2", isTRUE(all.equal(h2$by_alpha$detour_chain_share, 1 / 2)))
check("... primary detour measure is detour_chain_tie_before, sensitivity detour_chain",
      h2$detour_primary == "detour_chain_tie_before" && h2$detour_sensitivity == "detour_chain")
check("... run-level bootstrap columns present (one run: degenerate CI at the estimate)",
      all(c("p_boot_lo", "p_boot_hi", "detour_tb_boot_lo", "detour_chain_boot_hi") %in% names(h2$by_alpha)) &&
        isTRUE(all.equal(h2$by_alpha$p_boot_lo, 2 / 3)))
check("mechanism_h1: takeoff - no_takeoff difference of (selective - random) per statistic",
      identical(h1$takeoff_minus_no_takeoff$statistic, names(H1_SUMS)))


cat("\n## data under", MECHANISM_DATA_ROOT, "\n")
for (des in c("m1", "m2")) {
  man <- design_manifest(des)
  if (!design_has_data(man)) { cat("no data for", des, "-- skipped\n"); next }
  mm <- suppressMessages(read_mechanism(des, man))
  c2 <- mechanism_check2(mm)
  check(sprintf("%s check 2: dissolve, form and transmission counts match in all %d runs", des, c2$n_runs),
        c2$all_ok && c2$tie_events_checked)
  check(sprintf("%s: every transmission and cut belongs to a run in the simulation summary", des),
        all(mm$tx$run %in% mm$runs$run) && all(mm$ties$run %in% mm$runs$run))
  check(sprintf("%s: run keys are unique", des), !anyDuplicated(mm$runs$run))
  check(sprintf("%s: no transmission before the active epidemic (round <= zeta)", des), all(mm$tx$sim.round > MECH_ZETA))
  # the active epidemic starts at zeta + 1 in every run (from the round summaries)
  rs <- do.call(rbind, lapply(list.dirs(DESIGNS[[des]]$split, recursive = FALSE), function(d) {
    x <- as.data.frame(data.table::fread(file.path(d, "data", "nunnerbuskens", "round-summary.csv"), sep = ";",
                                         select = c("sim.round", "sim.stage")))
    x$sim.cnt <- cumsum(x$sim.round == 1); x$dir <- basename(d); x
  }))
  first_active <- tapply(rs$sim.round[rs$sim.stage == "active-epidemic"],
                         paste(rs$dir, rs$sim.cnt)[rs$sim.stage == "active-epidemic"], min)
  check(sprintf("%s: the active epidemic starts at round %d in every run", des, MECH_ZETA + 1),
        all(first_active == MECH_ZETA + 1))
  cat(sprintf("   %s: %d runs (%d connected), N = %s; per run: %.1f transmissions, %.1f dissolve, %.1f form events, %.1f protective cuts\n",
              des, nrow(mm$runs), sum(mm$runs$connected), paste(unique(mm$runs$nb.N), collapse = ","),
              nrow(mm$tx) / nrow(mm$runs), mean(mm$tie_counts$n_dissolve), mean(mm$tie_counts$n_form),
              nrow(mm$ties) / nrow(mm$runs)))
  if (des == "m2") {
    h1 <- mechanism_h1(mm, B = 200)
    check("m2: mechanism_h1 gives estimates and CIs for both conditions and the difference",
          setequal(unique(h1$results$nb.selective), c("random", "selective", "selective - random")) &&
            !anyNA(h1$results$estimate[h1$results$subset == "all"]))
  } else {
    h2 <- mechanism_h2(mm)
    check("m1: mechanism_h2 bins every cut", sum(h2$by_alpha$cuts) == h2$cuts && h2$cuts > 0)
    check("m1: gamma bands are the 0.025-wide Phase 3 bands",
          all(levels(droplevels(factor(h2$by_alpha_gamma$gamma_band))) %in%
                sprintf("%.3f-%.3f", MECH_GAMMAS, MECH_GAMMAS + MECH_GAMMA_W)))
    check("m1: run-bootstrap CIs per alpha bin x gamma band contain the estimate",
          all(h2$by_alpha_gamma_boot$lo <= h2$by_alpha_gamma_boot$p_infected + 1e-12 &
                h2$by_alpha_gamma_boot$hi >= h2$by_alpha_gamma_boot$p_infected - 1e-12))
    p2 <- plot_mechanism_h2(h2)
    small <- as.character(h2$by_alpha$alpha_bin[h2$by_alpha$runs < 30])
    check("m1: the H2 figure builds and leaves out alpha bins with < 30 connected runs (noted in the caption)",
          !is.null(ggplot_build(p2)) && nrow(p2$data) == sum(!as.character(h2$by_alpha_gamma_boot$alpha_bin) %in% small) &&
            (length(small) == 0 || grepl("Not shown", p2$labels$caption)))
  }
}

done()
