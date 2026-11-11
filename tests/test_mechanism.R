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
m <- list(design = "toy", zeta = 10, runs = runs, tx = tx)
p <- h1_per_run(m)
r1 <- p[p$run == "a|1#1#1", ]
check("early phase = rounds 11-15: the round-16 and later transmissions are not early", r1$n_early == 3)
check("share over outbreak-formed ties (tie.formed.round >= 0): 2 of 3", r1$n_early_formed == 2)
check("pair r.sigma summed over early pairs: (0.3 + 0.3 + 0.4)", isTRUE(all.equal(r1$sum_pair_rs, 1.0)))
check("a run without early transmissions counts 0", p$n_early[p$run == "b|1#1#1"] == 0)
m30 <- list(design = "toy", zeta = 30, runs = runs, tx = transform(tx, sim.round = sim.round + 20,
                                                                  tie.formed.round = ifelse(tie.formed.round >= 0, tie.formed.round + 20, -1)))
check("burn-in 30 (A19 item 1): the early phase follows m$zeta, rounds 31-35, with the same counts",
      identical(h1_per_run(m30)[, c("n_early", "n_early_formed")], p[, c("n_early", "n_early_formed")]) &&
        identical(h3_per_run(runs, m30$tx[, c("run", "sim.round", "tie.formed.round")] |>
                               transform(infectee.infected.neighbours = 1, cn_at_formation = NA), 30)$n_early,
                  h3_per_run(runs, tx[, c("run", "sim.round", "tie.formed.round")] |>
                               transform(infectee.infected.neighbours = 1, cn_at_formation = NA), 10)$n_early))
# read_mechanism() on a hand-built design: the burn-in from nb.zeta, and a stop on a transmission at or before it
mk_mech <- function(root, zeta, rounds) {
  d <- file.path(root, "split", "run1", "data", "nunnerbuskens"); dir.create(d, recursive = TRUE)
  writeLines(c("nb.N=80", paste0("nb.zeta=", zeta)), file.path(root, "split", "run1", "config.properties"))
  write.table(data.frame(sim.uid = "1#1#1", nb.selective = "true", nb.alpha = 0.3, nb.gamma = 0.15, nb.omega = 0.5,
                         net.dynamic.pct.rec = 50, net.pathlength.pre.epidemic.av = 3,
                         net.dynamic.ties.broken.active.epidemic = 0, net.dynamic.ties.out.accepted.epidemic = 0,
                         nb.ep.structure = "dynamic"), file.path(d, "simulation-summary.csv"), sep = ";", row.names = FALSE, quote = FALSE)
  write.table(data.frame(sim.uid = "1#1#1", sim.round = rounds, infectee.id = seq_along(rounds), infector.id = 0,
                         infectee.r.sigma = 1, infector.r.sigma = 1, tie.formed.round = -1),
              file.path(d, "transmissions.csv"), sep = ";", row.names = FALSE, quote = FALSE)
  writeLines("sim.uid;sim.round", file.path(d, "round-summary.csv"))
}
old_designs <- DESIGNS
root <- gsub("\\", "/", tempfile("mech"), fixed = TRUE)
mk_mech(root, 30, c(31, 33)); DESIGNS$toy <- list(split = file.path(root, "split"), prefix = root, structure = "dynamic")
mt <- read_mechanism("toy", design_manifest("toy"), ties = FALSE)
check("read_mechanism(): the burn-in is the batch's nb.zeta (30 here)", mt$zeta == 30)
unlink(root, recursive = TRUE); mk_mech(root, 30, c(30, 33))
check_error("... and it stops when a transmission falls in a round at or before the burn-in",
            read_mechanism("toy", design_manifest("toy"), ties = FALSE), "at or before the burn-in")
unlink(root, recursive = TRUE); DESIGNS <- old_designs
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
  check(sprintf("%s: burn-in %g from nb.zeta (final batches: 30); no transmission before the active epidemic (round <= zeta)",
                des, mm$zeta),
        mm$zeta == 30 && all(mm$tx$sim.round > mm$zeta))
  # the active epidemic starts at zeta + 1 in every run (from the round summaries)
  rs <- do.call(rbind, lapply(list.dirs(DESIGNS[[des]]$split, recursive = FALSE), function(d) {
    x <- as.data.frame(data.table::fread(file.path(d, "data", "nunnerbuskens", "round-summary.csv"), sep = ";",
                                         select = c("sim.round", "sim.stage")))
    x$sim.cnt <- cumsum(x$sim.round == 1); x$dir <- basename(d); x
  }))
  first_active <- tapply(rs$sim.round[rs$sim.stage == "active-epidemic"],
                         paste(rs$dir, rs$sim.cnt)[rs$sim.stage == "active-epidemic"], min)
  check(sprintf("%s: the active epidemic starts at round %d in every run", des, mm$zeta + 1),
        all(first_active == mm$zeta + 1))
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


cat("\n## H3 new ties: hand-built example\n")
runs3 <- data.frame(run = c("a|1", "a|2", "b|1"), nb.alpha = c(0.05, 0.45, 0.45),
                    connected = c(TRUE, TRUE, FALSE), takeoff = c(TRUE, TRUE, TRUE),
                    net.dynamic.pct.rec = c(40, 60, 50))
tx3 <- data.frame(run = c("a|1", "a|1", "a|1", "a|2", "a|2"), sim.round = c(11, 15, 25, 12, 21),
                  tie.formed.round = c(-1, 12, -1, 11, 20), infectee.infected.neighbours = c(1, 1, 2, 1, 3),
                  cn_at_formation = c(NA, 0, NA, 2, 0))
p3r <- h3_per_run(runs3, tx3, 10)
check("per run: old/new ties, rounds 11-20 (round 21 and 25 are not), no common neighbour, unambiguous infector",
      identical(p3r$n_tx, c(3L, 2L, 0L)) && all(p3r$n_new == c(1, 2, 0)) && all(p3r$n_old == c(2, 0, 0)) &&
        all(p3r$n_early == c(2, 1, 0)) && all(p3r$n_early_new == c(1, 1, 0)) && all(p3r$n_new_bridge == c(1, 1, 0)) &&
        all(p3r$n_unamb == c(2, 1, 0)) && all(p3r$n_unamb_new == c(1, 1, 0)))
check("alpha bins are closed on the right, as in the Python reference (0.1 falls in 0.0-0.1, 0 in 0.0-0.1)",
      identical(as.character(cut(c(0, 0.1, 0.1000001, 0.45, 1), H3_ALPHA_BREAKS, labels = H3_ALPHA_LABELS,
                                 include.lowest = TRUE)), c("0.0-0.1", "0.0-0.1", "0.1-0.2", "0.4-0.5", "0.9-1.0")))


cat("\n## H3 on M1, final batch (values of A20, 10 Nov 2026)\n")
h3 <- tryCatch(tar_read(mech_h3), error = function(e) NULL)
if (is.null(h3)) {
  cat("mech_h3 not built -- skipped\n")
} else {
  # per bin: runs, mean final size, mean infections over old / new ties, shares in take-off runs
  # (all rounds, rounds 1-10 of the outbreak, no common neighbour, unambiguous infector). Until A22 the
  # reference was the Python reference of 26 Oct on the earlier batch (deck_src/h3_new_ties.py).
  ref <- data.frame(
    alpha_bin = c("0.0-0.1", "0.1-0.2", "0.2-0.3", "0.3-0.4", "0.4-0.5", "0.5-0.6", "0.6-0.7", "0.7-0.8", "0.8-0.9"),
    runs  = c(1177, 1121, 1086, 1126, 1063, 957, 465, 253, 685),
    final = c(26.686845, 32.253197, 37.916667, 44.090808, 47.391424, 42.919714, 32.868280, 28.642951, 14.482360),
    old   = c(51.785047, 53.942908, 58.992634, 64.249556, 59.461900, 68.340648, 60.608602, 57.458498, 29.880292),
    new   = c(11.263381, 22.464764, 31.007366, 40.568384, 53.277516, 33.666667, 17.275269, 10.284585, 3.877372),
    s_all = c(0.185925, 0.301246, 0.349923, 0.390669, 0.476329, 0.332943, 0.224542, 0.153415, 0.121008),
    s_early = c(0.135309, 0.220555, 0.245658, 0.254517, 0.293129, 0.195960, 0.147838, 0.103955, 0.087392),
    s_nocn  = c(0.683867, 0.393405, 0.274621, 0.215622, 0.170481, 0.191628, 0.235279, 0.319157, 0.358586),
    s_unamb = c(0.139162, 0.240200, 0.310809, 0.369886, 0.478700, 0.343576, 0.262389, 0.215381, 0.204707))
  got <- h3$by_alpha[match(ref$alpha_bin, h3$by_alpha$alpha_bin), ]
  check("H3: 7,933 connected runs, the same runs per alpha bin", h3$runs_connected == 7933 && all(got$runs == ref$runs))
  check("H3: per-bin means within 0.01 of the reference (final size, old-tie and new-tie infections per run)",
        max(abs(c(got$mean_final_pct - ref$final, got$mean_inf_old - ref$old, got$mean_inf_new - ref$new))) < 0.01)
  check("H3: per-bin shares within 0.001 (all rounds, rounds 1-10, no common neighbour, unambiguous infector)",
        max(abs(c(got$share_new_takeoff - ref$s_all, got$share_new_early_takeoff - ref$s_early,
                  got$share_bridge_of_new_takeoff - ref$s_nocn, got$share_new_unamb_takeoff - ref$s_unamb))) < 0.001)
  cr <- h3$criteria
  check("H3 criteria as in the reference: peaks 0.4-0.5 (new ties) and 0.4-0.5 (final size), share of rise 0.846",
        cr$peak_new_bin == "0.4-0.5" && cr$peak_final_size_bin == "0.4-0.5" &&
          abs(cr$c_new_share_of_rise - 0.8455081) < 1e-6 &&
          abs(cr$b_diff_vs_low[["diff"]] - 42.014135) < 1e-5 && abs(cr$b_diff_vs_high[["diff"]] - 49.400144) < 1e-5)
  check("H3: every new-tie transmission matched its 'form' row", h3$form_match_rate == 1)
  check("H3: the new-tie CIs contain the estimates", all(got$new_lo <= got$mean_inf_new & got$mean_inf_new <= got$new_hi))
  mac <- readLines(tar_read(mechanism_macros))
  keys <- sub("^\\\\expandafter\\\\def\\\\csname mech@([^\\\\]+)\\\\endcsname.*$", "\\1",
              grep("^\\\\expandafter\\\\def\\\\csname mech@", mac, value = TRUE))
  check(sprintf("mechanism_macros.tex: %d keys, each defined once; unknown keys print ??key?? and warn", length(keys)),
        length(keys) > 0 && !anyDuplicated(keys) &&
          all(c("h3-newinf-a0", "h3-newinf-a4", "h3-newinf-a8", "h3-rise-share", "h3-share-all-a4",
                "h3-share-early-a4", "h3-nocn-a4", "h3-robust-a4", "h3-runs") %in% keys) &&
          any(grepl("\\\\textbf\\{\\?\\?#1\\?\\?\\}\\\\PackageWarning", mac)))
  grDevices::pdf(NULL)   # building the grob opens a device; without this Rscript leaves Rplots.pdf behind
  check("the H3 figure builds", inherits(patchwork::patchworkGrob(tar_read(plot_mech_h3)), "gtable"))
  invisible(grDevices::dev.off())
}

done()
