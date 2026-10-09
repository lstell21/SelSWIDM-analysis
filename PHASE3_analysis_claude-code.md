# Phase 3 — making the analysis pipeline design-aware (brief for Claude Code)

Written 9 Oct 2026 by Claude Science for Leonard Stellbrink. Companion to
`nidm-simulation-sel/PHASE3_claude-code.md`, which produces the data. This
brief covers the R side only: teach `SelSWIDM-analysis` to read a batch
generated with `nb.ep.structure = both`, and add the first set of Phase 3
targets. Develop against the smoke-test output (12 simulations) so everything
is ready when the full batch (60,000 simulations) arrives; the full run takes
days, so do not wait for it.

Conventions that already hold and must keep holding: `Rscript run_targets.R`
runs the pipeline (project `renv`); condition colours come from
`CONDITION_COLORS` in `R/01_analysis.R`; take-off means final size >
`TAKEOFF_PCT` = 10 %; models are quasi-binomial on the outcome as a
proportion, predictors mean-centred (`center_predictors()`), α as
`ns(nb.alpha, df = 4)` interacted with γ (`ALPHA_SPLINE`, `MAIN_TERMS`,
`STRATUM_TERMS`, `W0_TERMS` in `R/03_specification.R`). Existing targets for
the `main` and `w0` designs must produce identical objects after your changes
(`tar_outdated()` should list only new targets, or targets whose code you
intentionally touched); keep a `tar_meta()` snapshot before you start and
compare.

## 1. What a BOTH batch looks like (from the Java, verified 9 Oct 2026)

- Per simulation: burn-in of ζ = 10 rounds on the growing network; one index
  case is drawn; the epidemic runs on the **frozen** network (no tie
  decisions while an infection is active); disease states are reset; the
  epidemic runs **again from the same index case on the same network** with
  the network dynamic; then the post-epidemic phase. No post-epidemic phase
  between the two arms; `sim.round` keeps counting.
- `simulation-summary.csv`: `nb.ep.structure == "both"` in every row;
  `net.static.*` populated (`net.static.pct.rec`, `net.static.epidemic.duration`,
  `net.static.epidemic.peak.size`, `net.static.av.clustering.post`,
  `net.static.assortativity.risk.perception.post`, …) next to the usual
  `net.dynamic.*`; the `*.pre.epidemic.*` columns describe the one shared
  pre-epidemic network, so the connectivity exclusion
  (`net.pathlength.pre.epidemic.av < 100`) applies unchanged.
- `round-summary.csv`: `nb.ep.structure` is `"static"` or `"dynamic"` **per
  round**; `sim.stage` shows two `active-epidemic` stretches per `sim.cnt`
  (static first). `extend_data(type = "rs")` derives `sim.cnt` from
  `sim.round == 1`, which still holds. The dynamic outbreak does **not** start
  at round ζ + 1 = 11 but at `min(sim.round[nb.ep.structure == "dynamic" &
  sim.stage == "active-epidemic"])`.
- The static arm cannot depend on `s` (selection acts only while an infection
  is active, and the frozen network makes no tie decisions). This is a
  built-in placebo: in any model of `net.static.pct.rec`, the coefficient of
  `nb.isselective` must be indistinguishable from zero. Report it.
- Design: γ ~ U[0.1, 0.2] (narrow!), α, ω, d ~ U[0, 1], σ ~ U[1, 3],
  N ∈ {80 … 480}, φ = 16, 10,000 outbreaks per N.

Data location: unpack `p3-split.tgz` (or the smoke-test tarball) into
`data/phase3/`, giving `data/phase3/split/<run-dir>/config.properties` and
`data/phase3/split/<run-dir>/data/nunnerbuskens/*.csv`, plus
`data/phase3/batch-info.txt`. Runs A and B were produced by the chunked
Phase 2 driver (`nidm-simulation-sel/batch/run-phase2.sh`), so their layouts
hold 5 chunks × 16 shards = 80 run directories named `c<chunk>-n<N>-s<shard>`
(see `data/split/` and `data/runB/merged/`), and `data/split/.arm` is a
marker file containing `runA`. Phase 3 will arrive in whatever layout the
Phase 3 driver produces (chunked or not) — `read_and_merge_csvs()` lists
every subdirectory and needs only `config.properties` with one `nb.N=` line
plus the two CSVs in each, so do not hard-code a directory count or name
pattern, and do not require a `.arm` file. Add an integrity target
`check_layout_p3`: for every run directory, the number of rows in
`simulation-summary.csv` must equal the number of `sim.round == 1` rows in
`round-summary.csv` (a partial chunk would otherwise shift `sim.cnt` between
the two tables for every later directory), and the total must match the
count in `batch-info.txt`/`PHASE3_REPORT.md`. `data/**/*.csv` is gitignored;
keep `batch-info.txt` committed as provenance (it is small). Never put Phase 3
data under `data/split/` (Run A) or `data/runB/` (Run B).

## 2. Reader changes (`R/00_data-wrangling.R`)

1. `DESIGNS`: add `structure` to every entry and register Phase 3:
   ```r
   DESIGNS <- list(
     main = list(split = "./data/split",        prefix = "./data/",        structure = "dynamic"),
     w0   = list(split = "./data/runB/merged",  prefix = "./data/runB/",   structure = "dynamic"),
     p3   = list(split = "./data/phase3/split", prefix = "./data/phase3/", structure = "both")
   )
   ```
2. Replace `assert_dynamic_only(data, what)` by
   `assert_structure(data, expected, what)`: the simulation summary must
   contain exactly `expected`; the round summary must contain exactly
   `"dynamic"` when `expected == "dynamic"` and exactly `c("static",
   "dynamic")` (any order) when `expected == "both"`. Keep
   `assert_dynamic_only()` as a thin wrapper (`assert_structure(data,
   "dynamic", what)`) so the existing call sites in `R/01_analysis.R`
   (`plot_change_homophily`, `plot_change_clustering`) and `R/02_omega0.R`
   (`homophily_at_outbreak_end`) keep working for `main` and `w0`.
3. `read_ss_data()` / `read_rs_data()` gain an argument
   `structure = "dynamic"` and call `assert_structure()` with it;
   `read_ss_data_design()` / `read_rs_data_design()` pass
   `DESIGNS[[design]]$structure`. The four legacy wrappers
   (`read_ss_data_complete()` …) stay as they are.
4. New helper `add_phase_time(rs_data)` for round summaries: adds
   `phase` (`"pre"`, `"static"`, `"dynamic"`, `"post"` from `sim.stage` and
   the per-round `nb.ep.structure`) and `t.phase` = round index re-based so
   that the outbreak of each arm starts at ζ + 1 = 11: for the dynamic arm,
   `sim.round - min(sim.round[phase == "dynamic"]) + 11` within each
   `sim.cnt`; for a `dynamic`-only design it must return `t.phase ==
   sim.round` exactly (test this on `rs_data_w0_filtered`). Pre-epidemic
   rows keep `t.phase = sim.round`.
5. New helper `with_static_outcome(ss_data)` for simulation summaries of a
   BOTH design: adds `delta.pct.rec = net.dynamic.pct.rec -
   net.static.pct.rec` (percentage points; negative = adaptation reduced the
   outbreak), `takeoff.static`, `takeoff.dynamic` (> `TAKEOFF_PCT`), and
   stops if `net.static.pct.rec` is all `NA`.

## 3. Generalise the model helpers (`R/03_specification.R`, `R/01_analysis.R`)

The outcome column is hard-coded as `net.dynamic.pct.rec` in
`make_formula()` (has a `response` argument already — use it), `fit_quasi()`,
`as_proportion()`, `table_model()`, `screen_s_interactions()`,
`alpha_bins_by_gamma()`, `with_takeoff()`, `twopart_s()`, `takeoff_test()`,
`spline_df_check()`, and in `regression_analyses()` (`R/01_analysis.R`
lines ~380–450). Add a `response = "net.dynamic.pct.rec"` argument that
defaults to the current behaviour and is threaded through (`fit_quasi(terms,
data, response)`, `table_model(terms, data, response)`, …). Where a function
calls `glm(net.dynamic.pct.rec ~ 1, …)` for the null model, build that
formula with `make_formula(character(0), response)` or `reformulate("1",
response)`. `as_proportion()` should divide whichever outcome columns are
present (`net.dynamic.pct.rec`, `net.static.pct.rec`). Do not change any
default; the `main`/`w0` targets must be bit-identical afterwards.

`plot_change_homophily()` and `plot_change_clustering()`: accept
`phase = NULL`; when the data carry a `phase` column (added by
`add_phase_time()`), filter to `phase %in% c("pre", phase)` and plot against
`t.phase` instead of `sim.round`. With `phase = NULL` on a dynamic-only
design the output must equal the current figure. `homophily_at_outbreak_end()`
gets the same treatment: the "last active-epidemic round" is taken within
the requested phase.

## 4. Phase 3 targets (`_targets.R`, new block `# Phase 3 design (BOTH) ----`)

Name everything `*_p3`. Read targets:
`ss_data_p3_filtered`, `ss_data_p3_complete` (via `read_ss_data_design("p3", …)`,
then `with_static_outcome()`), `rs_data_p3_filtered` (via
`read_rs_data_design("p3", TRUE) %>% add_phase_time()`).

Analysis targets, in priority order — the first three are the ones the
authors need to decide the Phase 3 subsection of the manuscript:

1. `paired_p3` — the paired static/dynamic comparison. Per condition
   (`nb.selective`): mean and median of `net.static.pct.rec`,
   `net.dynamic.pct.rec`, `delta.pct.rec`; share of runs where adaptation
   reduced the outbreak (`delta < 0`), left it unchanged, increased it;
   take-off rates in both arms; Wilcoxon signed-rank test of
   `delta.pct.rec` within each condition, and a Mann–Whitney/`compare_groups()`
   of `delta.pct.rec` between conditions (selective vs random). This is the
   question Runs A/B cannot answer: does adapting contacts at all help, and
   is the selective increment on top of random adaptation positive or
   negative at low infectivity?
2. `placebo_p3` — `table_model(STRATUM_TERMS-with-s-main-effect, ss_data_p3_filtered,
   response = "net.static.pct.rec")`: the `nb.isselective` coefficient must
   be ≈ 0 (report estimate, SE, p). If it is not, something is wrong with the
   data or the readers — stop and report.
3. `alpha_bins_p3` — `alpha_bins_by_gamma()` run twice, on
   `net.static.pct.rec` and on `net.dynamic.pct.rec`, with γ sub-bands of
   width 0.025 across [0.10, 0.20]. The function currently hard-codes
   `gs <- seq(0.10, 0.35, 0.05)` and the band width 0.05 (`R/03_specification.R`
   ~263–273); give it arguments `gammas = seq(0.10, 0.35, 0.05)`,
   `width = 0.05`, `response = "net.dynamic.pct.rec"` with these defaults so
   the existing `alpha_bins` target is unchanged. This tests the
   Discussion's reading that the peak of outbreak size at moderate α is "a
   property of network cohesion itself": if it appears in the **static** arm,
   it is structural; the dynamic − static difference per bin shows what
   adaptation adds. Plot as `plot_alpha_bins_by_gamma()` with the two arms
   as line types (or two panels) — reuse the existing function, extend its
   arguments rather than copying it.
4. `model_p3` — Model 2 of Table 3 (`MAIN_TERMS`, all `s` interactions
   admitted in the main design) fitted on the dynamic arm within the γ band,
   plus the same specification on `net.static.pct.rec` without the `s` terms.
   Report both tables; note that γ now spans 0.1 units, so the γ-involving
   coefficients are not comparable in magnitude to Table 3.
5. `omega_gradient_p3` — `omega_gradient()` on the dynamic arm (effect of
   `s` within `OMEGA_BANDS`), and the same on `delta.pct.rec` as a
   Gaussian `lm` (or on the difference of empirical logits — choose one and
   say which): does the ω gradient of Figure 3 survive when each run is
   compared with its own no-adaptation counterfactual?
6. `twopart_p3` — `twopart_s()` on both arms; `takeoff_test()` on the
   dynamic arm.
7. `plot_c1_p3` — `plot_change_homophily(rs_data_p3_filtered, phase = "dynamic")`,
   exported as `p3_c1_1_change_homophily`. Sanity check in the same target
   or a `check_p3` target: during the static arm, `net.assortativity.risk.perception`
   and `net.clustering.av` must be constant within each `sim.cnt` (frozen
   network) — assert it, with a tolerance of 1e-9.

Export figures with `export_plots()` into `plots/print/` under names
prefixed `p3_`; do **not** copy anything into the manuscript's `figures/`
folder — the Phase 3 subsection does not exist yet.

## 5. Develop on the smoke test, then switch to the full batch

With the 12-run smoke test, `omega_gradient_p3`, `alpha_bins_p3` and
`model_p3` will not converge or will be meaningless; wrap them so they
`skip()`/return `NULL` with a message when `nrow(ss_data_p3_filtered) <
1000`, and make `paired_p3`, `placebo_p3` (expect a wide CI), `check_p3` and
the reader tests work on the small data. When the full tarball arrives:
delete `data/phase3/simulation-summary-*.csv` and `data/phase3/round-summary-*.csv`
(the merge caches), unpack, run `tar_make()`. The merge of a 60,000-run round
summary takes several minutes and several GB of RAM; the existing designs do
the same.

## 6. Report back

Write `PHASE3_analysis_REPORT.md` in the repository root: STATUS; the
`tar_meta()` comparison showing which pre-existing targets changed (expected:
none); the reader tests on `w0`/`main` (`t.phase == sim.round`, figures
unchanged); the smoke-test numbers for `paired_p3`, `placebo_p3`, `check_p3`;
and, once the full batch is in, the printed objects of targets 1–6 and the
exported figure names. Commit in one commit per logical step (readers;
helpers; Phase 3 targets), do not push, and do not touch the manuscript
repository.
