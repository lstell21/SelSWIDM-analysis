STATUS: stopped before the Phase 3 data — sections 2 and 3 implemented and tested on main/w0; section 4 targets implemented as stubs (they return NULL until `data/phase3/` exists); no smoke-test or full-batch numbers yet.

9 Oct 2026, Claude Code. `data/phase3/` does not exist, so, as instructed:
- readers and helpers were implemented and unit-tested on the `main` and `w0` designs and on synthetic BOTH data;
- the `*_p3` targets sit behind the guards;
- nothing was run on Phase 3 data.

Commits on `main`, pushed to `origin`:

| Commit | Step |
|---|---|
| `34b38d7` | readers (`R/00_data-wrangling.R`, `tests/setup.R`, `tests/test_readers.R`) |
| `7f12e1a` | helpers (`R/01`–`R/03`, `tests/test_helpers.R`) |
| `23ff596` | Phase 3 targets, stubbed (`_targets.R`, `R/04_phase3.R`, `tests/test_phase3.R`) |
| follow-up | `check_layout_p3` reads the real `batch-info.txt` format and the per-chunk `provenance/` files (see section 5); this brief and this report committed so they travel with the repository to the compute machine |

The manuscript repository was not touched for this task.

## 1. Existing targets: before / after

- **Snapshot:** `tar_meta()` taken before any change (170 rows; `tar_outdated()` empty). The `_targets/` store was copied as well.
- **After the changes:** `tar_outdated()` listed 89 pre-existing targets, i.e. everything downstream of the changed readers, plus 16 new ones.
- **Full rebuild:** `Rscript run_targets.R` → `ended pipeline [1h 3m 6.1s, 60 completed, 46 skipped]`, 0 errors.

| | count |
|---|---|
| pre-existing targets | 90 |
| re-executed in the rebuild | 44 |
| stored object byte-identical (`tar_meta()$data`) | **77** |
| stored object bytes changed | 13 |
| … of which content-identical | **12** (all numbers, plot data, labels) |
| … of which not comparable | 1 (`report_analysis`, see below) |

The 13 whose bytes changed:
- **models:** `test_c3`, `test_c3_w0`, `test_c3_main_reduced`;
- **ggplots:** `plot_c1_1`, `plot_c1_2`, `plot_w0_c1_1`, `plot_app_alpha_bins`, `plot_c3_me_01`–`04`, `plot_w0_c3_me_03`;
- **report:** `report_analysis`.

These are exactly the objects that store a function frame: a fitted model keeps its formula environment, and a ggplot keeps `plot_env`. Why their bytes change although nothing in them did:

1. **Source references carry the whole file.** Inside `tar_make()` the `R/` functions carry source references. The stored frames therefore contain a `srcfile` whose `lines` are the full text of the source file; a byte diff of `test_c3_main_reduced` shows this, and its size grows by about 36 KB with the edits to `R/03_specification.R`. Any edit to that file, even a comment, changes these objects' bytes. Threading `response` through `fit_quasi()`/`table_model()`, as the brief requires, therefore cannot keep them byte-identical.
2. **ggplot objects don't reproduce across runs at all.** `plot_app_alpha_bins` was invalidated and rebuilt with no code change and got a third hash (`02ad5169…` → `531be8d0…`). `test_c3_main_reduced`, rebuilt the same way, did reproduce its new hash (`394fc2a5…`).
3. **Outside targets the objects are byte-identical.** In a plain R session (no source references), the HEAD code and the new code produce byte-identical objects for:
   - `regression_analyses()` (`test_c3`), `regression_analyses_no_omega()` and `regression_main_reduced()`;
   - `plot_change_homophily()`, `plot_change_clustering()` and `plot_alpha_bins_by_gamma()`;
   - `homophily_at_outbreak_end()`.

   Getting there needed two measures, both commented in the code:
   - the new arguments are removed from the stored frames (`rm(response)` / `rm(phase)` / `on.exit()`);
   - on the default outcome, the two calls whose frame is stored (`fit_quasi(terms, dc)` in `table_model()`, Model 7 in `regression_analyses()`) are kept verbatim, because a lazy argument records its call.

Content check on the 12, backup store vs new store, with environments, srcrefs and bytecode stripped: everything is **identical**.
- **Models:** coefficients, scaled covariance, dispersion, fitted values, residuals, deviances, weights, model frame, data, call and formula.
- **Plots:** `ggplot_build()` layer data, labels and facets.

The exported figures are **byte-identical** to the copies committed in the manuscript repository before this work (manuscript `f70eca9`):
- `c1_1_change_homophily.png`, `w0_c1_1_change_homophily.png`;
- `c3_me_01_dN.png`, `c3_me_02_dgamma.png`, `c3_me_03_alphagamma.png`, `c3_me_04_omegagamma.png`, `w0_c3_me_03_alphagamma.png`;
- `appendix/b51_alpha_bins_by_gamma.png`.

`report_analysis` was re-rendered from content-identical inputs. Its HTML is gitignored and the old copy was not kept, so it was not compared byte for byte.

After the run, `tar_outdated()` lists only the 16 new `*_p3` targets. That is permanent by design: `manifest_p3` has `cue = tar_cue("always")` so that unpacking data triggers the reads, and `tar_outdated()` counts everything downstream of an always-run target. In an actual run they are skipped while the manifest is unchanged.

## 2. Reader tests (`Rscript tests/test_readers.R`, 51 checks, all pass)

- **`t.phase == sim.round`** in all 2,004,184 rows of `rs_data_w0_filtered` and all 1,873,310 rows of `rs_data_filtered`. Also on both: no NA, phases are exactly pre/dynamic/post, `phase == "pre"` ⇔ `sim.stage == "pre-epidemic"`, and the original columns are unchanged.
- **`assert_structure()`:**
  - accepts: dynamic and BOTH simulation summaries, and static+dynamic round summaries in any order;
  - rejects: the wrong structure, static-only round summaries and NA;
  - `assert_dynamic_only()` is kept as a wrapper.
- **Synthetic BOTH batch** (3 run directories with arbitrary names, no `.arm` file):
  - all simulations read, the connectivity exclusion applies, and `sim.cnt` agrees between the two tables;
  - the default `structure = "dynamic"` stops on it;
  - `read_*_design()` pass `DESIGNS$structure`.
- **`add_phase_time()` on the synthetic batch:**
  - both arms start at `t.phase = 11`, and the dynamic arm starts later in `sim.round`;
  - pre rounds keep `sim.round`, and post rounds continue the dynamic arm;
  - each arm's `stopped-epidemic` round belongs to it.
- **`with_static_outcome()`:** gives `delta.pct.rec` and take-off flags in both arms, and stops on a missing or all-NA static outcome.
- **Figures unchanged:** see section 1.

## 3. Helper tests (`Rscript tests/test_helpers.R`, all pass)

- **Defaults reproduce the stored targets bit for bit** (digest):
  - `test_takeoff_w0`, `twopart_w0`, `twopart_main`, `spline_df_main`, `alpha_bins`;
  - `screen_s_w0`, `turnover_w0`, `test_c1_w0`.

  The frame-carrying targets are covered by section 1 instead.
- **`response` selects the outcome column:** with `net.static.pct.rec` set to a copy of the dynamic outcome, results are identical for:
  - `fit_quasi()`, `fit_null()`, `table_model()` (coefficients, F-blocks, pseudo-R²);
  - `twopart_s()`, `with_takeoff()`, `takeoff_test()`, `spline_df_check()`;
  - `screen_s_interactions()`, `alpha_bins_by_gamma()`;
  - all eight models of `regression_analyses()`.
- **`alpha_bins_by_gamma()` with Phase 3 bands:** `gammas = seq(0.10, 0.175, 0.025)`, `width = 0.025` gives four bands labelled `0.100-0.125` … `0.175-0.200`. The default labels are unchanged.
- **Phase arguments, on a synthetic BOTH round summary:**
  - `plot_change_homophily()` / `plot_change_clustering()` with `phase = "dynamic"` build, keep no `phase` in `plot_env`, and stop if no phase is given;
  - `homophily_at_outbreak_end(phase = …)` takes the last active round of the requested arm.

## 4. Phase 3 targets (stubs) and smoke-test numbers

Smoke-test numbers for `paired_p3`, `placebo_p3` and `check_p3`: **none yet, because there are no data.** In the rebuild every `*_p3` target returned `NULL` with a "no Phase 3 data yet" message.

`tests/test_phase3.R` (35 checks, all pass) exercises them on synthetic data:

| Target | Function (`R/04_phase3.R`) | Small data (12 runs) | Full batch |
|---|---|---|---|
| `manifest_p3` | `design_manifest("p3")` | listing of `data/phase3/split` + `batch-info.txt`; runs every time | — |
| `check_layout_p3` | `check_layout("p3", …)` | per run directory: simulation-summary rows == `sim.round == 1` rows; total vs the provenance (`provenance/c<i>-batch-info.txt` of the chunked driver, else the top-level `batch-info.txt` of a single run); stops on a mismatch (tested: partial directory, wrong total, chunked layout) | same |
| `ss_data_p3_filtered`, `ss_data_p3_complete` | `read_ss_data_p3()` | `read_ss_data_design("p3")` + `with_static_outcome()` | same |
| `rs_data_p3_filtered` | `read_rs_data_p3()` | `read_rs_data_design("p3", TRUE)` + `add_phase_time()` | same |
| `paired_p3` | `paired_comparison()` | per condition: both arms' mean/median, delta, shares reduced/unchanged/increased, take-off in both arms, signed-rank test; Mann–Whitney selective vs random | + `compare_groups()` (needs ≥ 8 per condition for its normality test) |
| `placebo_p3` | `placebo_static_arm()` | unadjusted s coefficient on `net.static.pct.rec` (wide CI expected) | + adjusted (`STRATUM_TERMS`); warns if p < .05 |
| `alpha_bins_p3` (+ `plot_alpha_bins_p3`, export `p3_b51_alpha_bins_by_gamma`) | `alpha_bins_both_arms()` | NULL | both arms in 0.025-wide γ bands, stacked with `arm`; dynamic − static per bin; arms drawn as line types |
| `model_p3` | `model_both_arms()` | NULL | `MAIN_TERMS` on the dynamic arm; the same without s terms on the static arm |
| `omega_gradient_p3` | `omega_gradient_both_arms()` | NULL | dynamic arm via `omega_gradient()`; **main version** `delta_pp`: Gaussian `lm` of `delta.pct.rec` (pp) per ω band; **secondary** `delta_elogit`: difference of empirical logits (count = pct/100 · N, +0.5) |
| `twopart_p3` | `twopart_both_arms()` | NULL | `twopart_s()` on both arms, `takeoff_test()` on the dynamic arm |
| `check_p3` | `check_static_frozen()` | asserts static-arm assortativity and clustering constant within each `sim.cnt` (tolerance 1e-9); stops otherwise (tested) | same |
| `plot_c1_p3` (export `p3_c1_1_change_homophily`) | `plot_homophily_dynamic_arm()` | `plot_change_homophily(phase = "dynamic")` | same |

With 15,626 synthetic runs (the main design with γ < 0.2, and the "static" outcome a random permutation of the dynamic one, so independent of s by construction), every full-batch analysis runs:
- the adjusted placebo coefficient has |z| < 3;
- the dynamic-arm gradient equals `omega_gradient()` on the dynamic outcome.

Exported figure names, produced once data exist:
- `plots/print/p3_c1_1_change_homophily.png`
- `plots/print/p3_b51_alpha_bins_by_gamma.png`

Nothing goes into the manuscript's `figures/`.

## 5. Decisions and departures to review

- **Function names.** Targets and functions can't share a name in targets (a target would depend on itself). The targets keep the brief's names; the functions are `paired_comparison()`, `placebo_static_arm()`, `alpha_bins_both_arms()` and so on (table above).
- **Data detection.** `manifest_p3` (always run) is how the pipeline notices data. Without it the read targets would stay "up to date" as `NULL` after the tarball is unpacked. Following brief §5 (delete the caches, unpack, `tar_make()`) works as written.
- **Guards.** `twopart_p3` is behind the 1000-run guard too: the spline specification can't be fitted on 12 runs. `paired_p3` needs ≥ 2 runs, `placebo_p3` ≥ 4.
- **`as_proportion()`** rescales the outcome columns only when they're numeric. In `main`/`w0`, `net.static.pct.rec` is an all-NA logical column, which would otherwise turn into a double.
- **`plot_change_*(phase = …)`** follows the brief literally: pre rounds plus the requested arm, so post-epidemic rounds are not drawn for Phase 3. The dynamic-only figures still include them. Add `"post"` in `select_phase()` if the Phase 3 figure should run to round 40 like Figure 1.
- **`add_phase_time()`:**
  - post-epidemic rounds are re-based with the dynamic arm, since they follow it;
  - each arm's `stopped-epidemic` round belongs to that arm;
  - `phase` comes from `sim.stage` for pre/post rounds and from the per-round `nb.ep.structure` otherwise.
- **`batch-info.txt` count.** `run-batch.sh` (nidm-simulation-sel) records no total, only `ngrid : 80,160,…` and `reps per N : <n>`. `batch_info_count()` therefore computes length(ngrid) × reps per file and sums over the files: five chunks of 6 × 2000 give 60,000; the smoke test (`--reps 2`) gives 12.
  - **Files read:** `data/phase3/provenance/c<i>-batch-info.txt` (as `run-phase2.sh` installs them) when present, otherwise `data/phase3/batch-info.txt` (the smoke tarball).
  - **First version was wrong:** it took the first number on a line mentioning runs/simulations, and would have matched the `command : …/run-batch.sh --reps …` line. On real data `check_layout_p3` would then have stopped with a false mismatch. Fixed before any data arrived.
  - **Not found:** NA, no failure.
- **`.gitignore`** excludes all of `data/`, so the provenance (`data/phase3/provenance/`, or `batch-info.txt` for the smoke test) can't be committed until it has a re-include rule (`data/*`, `!data/phase3/`, `data/phase3/*`, `!data/phase3/provenance/`, `!data/phase3/batch-info.txt`). Not changed, because no such file exists yet.
- **`data/phase3/split/.arm`:** `run-phase2.sh` writes this marker file. The readers and `check_layout()` list directories only, so it is ignored.
- **`assert_structure()`** infers `type` from the presence of `sim.round`; the readers pass it explicitly.

## 6. When the data arrive

- **On the compute machine**, `run-phase2.sh` installs the data itself into the analysis clone next to the model (`../SelSWIDM-analysis/data/phase3/split` + `provenance/`). Before that, pull this repository there, since the clone was at `7af1e18`. Per nidm-simulation-sel `PHASE3_REPORT.md`, don't unpack the smoke test into `data/phase3/split` on that machine: the final install refuses to write into a non-empty `data/phase3/split`. Develop on the smoke test elsewhere, or under another prefix.
- **On another machine**, follow the steps below.

1. Unpack into `data/phase3/` (never `data/split/` or `data/runB/`); for the tarball, rename `merged/` to `split/`.
2. Add the `.gitignore` exception and commit `batch-info.txt`.
3. Run `Rscript run_targets.R`.

Then read, in this order:
1. `check_layout_p3`, `check_p3`, and `placebo_p3` (stop if the placebo is not ≈ 0);
2. `paired_p3`, `alpha_bins_p3`;
3. the rest.

Rerun `Rscript tests/test_readers.R` once the real round summary exists, to confirm the synthetic layout assumptions: the stage labels, `nb.ep.structure` on the pre-epidemic rounds, and one `stopped-epidemic` round per arm.
