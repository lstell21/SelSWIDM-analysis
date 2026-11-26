# Readers and phase helpers (R/00_data-wrangling.R) on the main / w0 designs
# and on a synthetic BOTH batch.   Rscript tests/test_readers.R
source("tests/setup.R")


cat("\n## DESIGNS\n")
check("every design names its structure",
      all(vapply(DESIGNS, function(d) d$structure %in% c("dynamic", "both"), logical(1))))
check("main and w0 are dynamic, p3 is both",
      identical(vapply(DESIGNS[c("main", "w0", "p3")], `[[`, "", "structure"),
                c(main = "dynamic", w0 = "dynamic", p3 = "both")))
check("p3 caches under its root (final data: data/rerun/paired/)",
      design_cache_path("p3", "round", TRUE) == "./data/rerun/paired/round-summary-filtered.csv")
check("main cache path unchanged",
      design_cache_path("main", "simulation", TRUE) == SS_DATA_FILTERED_PATH)


cat("\n## assert_structure()\n")
ss_dyn  <- data.frame(nb.ep.structure = c("dynamic", "dynamic"))
ss_both <- data.frame(nb.ep.structure = c("both", "both"))
rs_dyn  <- data.frame(sim.round = 1:2, nb.ep.structure = c("dynamic", "dynamic"))
rs_both <- data.frame(sim.round = 1:3, nb.ep.structure = c("static", "dynamic", "static"))
check("dynamic simulation summary passes as dynamic", identical(assert_structure(ss_dyn, "dynamic"), ss_dyn))
check("BOTH simulation summary passes as both", identical(assert_structure(ss_both, "both"), ss_both))
check("BOTH round summary (static + dynamic) passes as both", identical(assert_structure(rs_both, "both"), rs_both))
check("dynamic round summary passes as dynamic", identical(assert_structure(rs_dyn, "dynamic"), rs_dyn))
check_error("BOTH simulation summary fails as dynamic", assert_structure(ss_both, "dynamic"), "expected dynamic")
check_error("dynamic round summary fails as both", assert_structure(rs_dyn, "both"), "dynamic \\+ static")
check_error("static-only round summary fails as both",
            assert_structure(data.frame(sim.round = 1, nb.ep.structure = "static"), "both"))
check_error("NA structure is not silently accepted",
            assert_structure(data.frame(nb.ep.structure = c("dynamic", NA)), "dynamic"))
check_error("assert_dynamic_only() rejects a BOTH round summary", assert_dynamic_only(rs_both, "rs"))
check("assert_dynamic_only() accepts dynamic data", identical(assert_dynamic_only(rs_dyn), rs_dyn))
check("data without nb.ep.structure pass (older simulation output)", identical(assert_structure(data.frame(x = 1), "both"), data.frame(x = 1)))


cat("\n## readers on a synthetic BOTH batch (no directory count or name pattern)\n")
root <- file.path(tempfile("p3synth"), "split")
write_synth_split(root)
pre <- paste0(dirname(root), "/")
ss_f <- read_ss_data(paste0(pre, "simulation-summary-filtered.csv"), TRUE,  root, structure = "both")
ss_c <- read_ss_data(paste0(pre, "simulation-summary-complete.csv"), FALSE, root, structure = "both")
rs_f <- read_rs_data(paste0(pre, "round-summary-filtered.csv"), TRUE, root,
                     paste0(pre, "simulation-summary-filtered.csv"), structure = "both")
check("all 9 simulations from 3 arbitrarily named directories are read", nrow(ss_c) == 9)
check("connectivity exclusion applies unchanged (3 disconnected removed)", nrow(ss_f) == 6)
check("round summary filtered to the same simulations", setequal(unique(rs_f$sim.cnt), ss_f$sim.cnt))
check("sim.cnt agrees between the two tables (outcomes pair with their rounds)",
      all(rs_f %>% group_by(sim.cnt) %>% summarise(s = first(nb.selective)) %>%
            left_join(ss_f %>% select(sim.cnt, nb.selective), by = "sim.cnt", suffix = c(".rs", ".ss")) %>%
            with(s == nb.selective)))
cached <- read_ss_data(paste0(pre, "simulation-summary-filtered.csv"), TRUE, root, structure = "both")
check("reading the cached merge gives the same simulations and outcomes",
      identical(cached$sim.cnt, ss_f$sim.cnt) &&
        isTRUE(all.equal(cached$net.static.pct.rec, ss_f$net.static.pct.rec)))
check_error("a BOTH batch read with the default structure stops",
            read_ss_data(paste0(pre, "simulation-summary-complete.csv"), FALSE, root), "expected dynamic")
check_error("a BOTH round summary read with the default structure stops",
            read_rs_data(paste0(pre, "round-summary-filtered.csv"), TRUE, root,
                         paste0(pre, "simulation-summary-filtered.csv")), "dynamic")
check("read_*_design() pass DESIGNS$structure",
      with_synth_design(root, nrow(read_ss_data_design("p3", TRUE)) == 6 &&
                              nrow(read_rs_data_design("p3", TRUE)) == nrow(rs_f)))


cat("\n## add_phase_time() on the synthetic BOTH batch\n")
ph <- add_phase_time(rs_f)
starts <- ph %>% filter(sim.stage == "active-epidemic") %>% group_by(sim.cnt, phase) %>%
  summarise(first_t = min(t.phase), first_round = min(sim.round), .groups = "drop")
check("phases are pre / static / dynamic / post", setequal(unique(ph$phase), c("pre", "static", "dynamic", "post")))
check("both arms start at t.phase = 11", all(starts$first_t == 11))
check("the dynamic arm starts later than round 11 in sim.round", all(starts$first_round[starts$phase == "dynamic"] > 11))
check("pre-epidemic rounds keep t.phase = sim.round", with(ph[ph$phase == "pre", ], all(t.phase == sim.round)))
check("t.phase increases by 1 per round within the dynamic arm and post phase",
      all(ph %>% filter(phase %in% c("dynamic", "post")) %>% group_by(sim.cnt) %>%
            summarise(ok = all(diff(t.phase) == 1)) %>% pull(ok)))
check("stopped-epidemic rounds belong to their arm",
      all(ph$phase[ph$sim.stage == "stopped-epidemic"] %in% c("static", "dynamic")) &&
        all(table(ph$sim.cnt[ph$sim.stage == "stopped-epidemic"]) == 2))
check("columns and rows are only added, not changed",
      identical(ph[, names(rs_f)], rs_f) && identical(setdiff(names(ph), names(rs_f)), c("phase", "t.phase")))


cat("\n## select_phase()\n")
check("dynamic-only data without a phase column come back unchanged", identical(select_phase(rs_dyn), rs_dyn))
check_error("a phase on data without a phase column stops", select_phase(rs_dyn, "dynamic"), "add_phase_time")
check_error("BOTH data without a chosen phase stop", select_phase(ph), "choose phase")
sp <- select_phase(ph, "dynamic")
check("select_phase(\"dynamic\") keeps pre + dynamic rounds", setequal(unique(sp$phase), c("pre", "dynamic")))
check("... with t.phase as sim.round", identical(sp$sim.round, sp$t.phase))


cat("\n## with_static_outcome()\n")
wo <- with_static_outcome(ss_c)
check("delta.pct.rec = dynamic - static (percentage points)",
      isTRUE(all.equal(wo$delta.pct.rec, ss_c$net.dynamic.pct.rec - ss_c$net.static.pct.rec)))
check("take-off flags use TAKEOFF_PCT in each arm",
      identical(wo$takeoff.static, as.integer(ss_c$net.static.pct.rec > TAKEOFF_PCT)) &&
        identical(wo$takeoff.dynamic, as.integer(ss_c$net.dynamic.pct.rec > TAKEOFF_PCT)))
tie <- with_static_outcome(data.frame(net.dynamic.pct.rec = c(0.1 + 0.2, 0.3), net.static.pct.rec = c(0, 0)))
check("delta.pct.rec is rounded to 1e-8, so floating-point noise does not break true ties",
      (0.1 + 0.2) - 0 != 0.3 && tie$delta.pct.rec[1] == tie$delta.pct.rec[2])
check_error("all-NA static outcome stops",
            with_static_outcome(transform(ss_c, net.static.pct.rec = NA_real_)), "all NA")
check_error("missing static outcome stops",
            with_static_outcome(ss_c[, setdiff(names(ss_c), "net.static.pct.rec")]), "missing")


cat("\n## add_phase_time() on the dynamic-only designs: t.phase == sim.round\n")
for (tg in c("rs_data_w0_filtered", "rs_data_filtered")) {
  rs <- tar_read_raw(tg)
  p  <- add_phase_time(rs)
  check(sprintf("%s: t.phase == sim.round in all %d rows", tg, nrow(p)), all(p$t.phase == p$sim.round))
  check(sprintf("%s: no NA in phase or t.phase", tg), !anyNA(p$phase) && !anyNA(p$t.phase))
  check(sprintf("%s: phases are pre / dynamic / post only", tg), setequal(unique(p$phase), c("pre", "dynamic", "post")))
  check(sprintf("%s: phase 'pre' is exactly the pre-epidemic stage", tg),
        identical(p$phase == "pre", p$sim.stage == "pre-epidemic"))
  check(sprintf("%s: original columns unchanged", tg), identical(p[, names(rs)], rs))
  rm(rs, p); invisible(gc())
}


cat("\n## dynamic-only designs still pass the readers' check\n")
check("ss_data_w0_filtered passes as dynamic",
      identical(assert_structure(tar_read(ss_data_w0_filtered), "dynamic", type = "simulation"),
                tar_read(ss_data_w0_filtered)))

unlink(dirname(root), recursive = TRUE)
done()
