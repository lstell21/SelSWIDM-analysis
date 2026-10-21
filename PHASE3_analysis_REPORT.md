STATUS: done — Phase 3 batch analysed (60,000 runs, 47,365 after the connectivity exclusion). All integrity checks pass; `check_p3` passes after being restricted to the static arm's infected rounds (section 4.2). The R targets agree with Claude Science's independent Python check on every number that can be compared (section 5).

Phase 3 analysis pipeline, Claude Code.
- **9 Oct 2026:** readers, helpers and stubbed targets (sections 1–3).
- **14 Oct 2026:** full-batch results (section 4) and the comparison with `reports/phase3-independent-check/` (section 5).
- **21 Oct 2026:** Δ rounded to 10⁻⁸ so that ties in the rank tests are exact (note below).

Commits on `main`, all pushed.

| Commit | Step |
|---|---|
| `34b38d7` | readers (`R/00_data-wrangling.R`, `tests/setup.R`, `tests/test_readers.R`) |
| `7f12e1a` | helpers (`R/01`–`R/03`, `tests/test_helpers.R`) |
| `23ff596` | Phase 3 targets, stubbed (`_targets.R`, `R/04_phase3.R`, `tests/test_phase3.R`) |
| `3fe3a56` | `check_layout_p3` reads the real `batch-info.txt` format and the per-chunk `provenance/` files |
| `3f099a3` | this brief and report |
| `615a3ca` | 14 Oct: `check_p3` asserts the frozen network over the static arm's active-epidemic rounds (section 4.2) |
| `a007f9a` | 14 Oct: `check_p3` reports the dynamic arm's start-network shift (section 4.2) |
| `7f8fe5a` | 14 Oct: this report with the results and the comparison; `reports/phase3-independent-check/` (Claude Science's note, three CSVs, figure) as provenance |
| `03003c6` | 14 Oct: joint placebo test and reacting-arm α bins by condition (section 4.3a) |
| this commit | 21 Oct: `delta.pct.rec` rounded to 10⁻⁸ (note below) |

The manuscript repository was not touched.

## Note, 21 Oct 2026: exact ties in the rank tests on Δ

**Change.** `with_static_outcome()` now rounds `delta.pct.rec` (dynamic − static final size, in percentage points) to 10⁻⁸. Decision: Leonard, 21 Oct 2026 (option (a) of the 3c-prep question in `HANDOVER_REPORT.md`).

**Why it was needed.**
- Δ is a multiple of 100/N, so equal differences should be exact ties.
- But Δ was computed in floating point, so equal differences could differ by about 10⁻¹⁴.
- The merge cache, written by `write.csv()` with 15 significant digits, adds similar noise.

As a result, the rank tests on Δ broke true ties, and they broke them differently depending on how the data were read:
- **straight from the simulator CSVs:** the first build on 14 Oct;
- **from the merge cache:** every rebuild after that, e.g. 20 Oct.

On the cached read, Δ differed from the raw value by up to 7 × 10⁻¹⁴ in 9,250 runs, with 2,038 distinct values against 1,903 raw. After rounding there are 1,290 distinct values, the true ones, and the result no longer depends on the read path.

**Effect on `paired_p3`** (Wilcoxon / Mann–Whitney with normal approximation; the half-values come from tied ranks):

| | 14 Oct (raw read) | 20 Oct (cache read) | 21 Oct (Δ rounded) |
|---|---|---|---|
| signed-rank V, random | 2,538,258 | 2,540,270 | 2,538,350.5 |
| signed-rank V, selective | 2,435,435 | 2,434,162 | 2,434,286.5 |
| signed-rank p, both conditions | < 10⁻³⁰⁰ | < 10⁻³⁰⁰ | < 10⁻³⁰⁰ |
| Mann–Whitney W, Δ selective vs random | 276,184,946 | 276,179,317 | 276,187,050.5 |
| Mann–Whitney p | 0.0043621 | 0.0043109 | **0.0043812** |

**What did not change:**
- every other `paired_p3` value: the means and medians of Δ, the shares reduced / unchanged / increased, and the take-off rates;
- the Gaussian models on Δ in `omega_gradient_p3$delta_pp`, which move only in the tenth decimal place;
- every other Phase 3 target. A full re-print of section 4.4 is identical apart from the five numbers above.

**Manuscript:** unchanged. The paired-batch numbers quoted in `60_results.tex` §6.5 were checked on 21 Oct: 58.0 / 59.1 pp, medians 70.3 / 71.3, both signed-rank p < .001, 89.8 % / 91.4 %, the 1.1 pp difference with Mann–Whitney **p = .004** (0.00438), and −2.5 / −3.2 pp in the two middle ω bands. Section 4 below still shows the 14 Oct values; this note supersedes the five numbers above.

**Comparison (section 5, item E):** this also explains the independent check's p = 0.0043. On noisy, cache-read data R gives 0.0043109, which rounds to 0.0043. With exact ties the R value is 0.0043812 (0.0044).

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

## 4. Phase 3 results (14 Oct 2026, full batch)

The batch was copied to this machine (`data/phase3/split`, 80 run directories; `data/phase3/provenance`, 5 chunks) and the `*_p3` targets were run with `tar_make()`. The existing `main`/`w0` targets were not touched; they are unaffected by the two `check_p3` commits.

### 4.1 Data and integrity

- **`check_layout_p3`:** passes.
  - 80 run directories, 285–2,000 simulations each.
  - In every directory, the simulation-summary rows equal the `sim.round == 1` rows of the round summary.
  - 60,000 simulations in total; the provenance states 5 chunks × 6 N levels × 2,000 reps = 60,000.
- **Design:** 10,000 runs per N (80 … 480); 29,981 random, 30,019 selective.
- **Exclusion:** 12,635 disconnected networks removed (21.1 %; random 21.3 %, selective 20.8 %), leaving 47,365 (23,587 random, 23,778 selective).
- **Round summary:** 3,188,474 rows. Two layout assumptions behind the synthetic test batch are confirmed on the real data:
  - **stages:** exactly four labels; the pre-epidemic rounds carry `nb.ep.structure = "static"`; every simulation has one `stopped-epidemic` round per arm.
  - **arm starts:** the static arm starts at round 11 in every run, the dynamic arm between round 16 and 225 (median 33); `t.phase` = 11 at the start of both arms in every run.

  `tests/test_readers.R` passes with the updated synthetic batch.
- **Provenance:** `data/phase3/split/.arm` is absent, because the data were copied, not installed by the driver; the readers don't need it. The provenance files stay out of git (decision of 14 Oct, section 6) and are read from disk by `check_layout_p3`.

### 4.2 `check_p3`: the frozen network, and the dynamic arm's starting network

**First run: failed.** The first version of `check_p3` asserted constant clustering and homophily over the whole static arm. It failed: 41,873 of 47,365 runs changed. Every change was in one round, the static arm's `stopped-epidemic` round. That is the model's behaviour, not a data or reader error:
- **Round logic:** in `Simulation.computeSingleRound()` (nidm-simulation-sel), the round in which the last infection clears first runs the disease step and marks the epidemic stopped. Then, because no infection is active any more, it runs `computeAgentDynamics()`, so agents revise ties even in the static arm (`!hasActiveInfection() || !epStatic`).
- **Dynamic arm start:** `NunnerBuskensDataGenerator` runs the dynamic arm on the same `network` object and only calls `resetDiseaseStates()`. The dynamic arm therefore starts on the pre-epidemic network plus that one round of tie revisions, not on exactly the same network.

**Now (`615a3ca`).** `check_p3` asserts the frozen network over the static arm's **active-epidemic** rounds only, which is the period the model freezes, and includes mean degree. Range over those rounds, in all 47,365 runs (tolerance 10⁻⁹):

| measure | max range |
|---|---|
| mean degree | 0 |
| clustering | 0 |
| homophily (assortativity on risk perception) | 0 |

The static arm has 4–213 active rounds (median 21).

**Start-network shift (`a007f9a`).** A diagnostic in `check_p3`'s output; it never stops the pipeline. It compares the static arm's `stopped-epidemic` round with its last active-epidemic round, not with the dynamic arm's first round, which already contains a round of reacting.

| | random | selective | test between conditions |
|---|---|---|---|
| n | 23,587 | 23,778 | |
| share of runs whose network changed | 0.884 | 0.884 | χ²(1) = 0.020, p = .89 |
| mean change in degree (mean \|change\|) | +0.0071 (0.0294) | +0.0073 (0.0294) | Welch t = −0.67, p = .50 |
| mean change in clustering (mean \|change\|) | +0.0022 (0.0044) | +0.0023 (0.0045) | t = −1.34, p = .18 |
| mean change in homophily (mean \|change\|) | +0.00012 (0.0043) | +0.00025 (0.0044) | t = −1.92, p = .055 |

The shift is small next to what happens during the reacting outbreak: mean \|change\| in homophily over the dynamic arm is 0.036 (random) and 0.171 (selective). It does not depend on the condition, which is expected, because selection acts only while an infection is active. Claude Science's note measures the same on a subset (86 %; 0.033, 0.0045/0.0046, 0.0048/0.0049).

**For the manuscript:** the dynamic arm runs "from the same index case on the same network **after one round of tie revisions**", not on the identical network.

### 4.3 Results in brief

**Placebo (`placebo_p3`).** s has no effect on the frozen outbreak:
- adjusted (`STRATUM_TERMS`): b = 0.027 (SE 0.035, p = .45);
- unadjusted: b = −0.0007 (SE 0.034, p = .98).

**Paired comparison (`paired_p3`):**

| | random | selective |
|---|---|---|
| frozen arm, mean / median % | 95.41 / 99.75 | 95.40 / 99.75 |
| reacting arm, mean / median % | 37.43 / 21.56 | 36.30 / 21.04 |
| Δ = reacting − frozen, mean / median pp | −57.97 / −70.31 | −59.10 / −71.25 |
| share Δ < 0 / = 0 / > 0 | 0.898 / 0.064 / 0.038 | 0.914 / 0.053 / 0.033 |
| take-off (> 10 %), frozen / reacting | 0.983 / 0.585 | 0.983 / 0.581 |

- **Adapting contacts at all** removes about 58 pp. Signed-rank test against 0 within each condition: p < 10⁻³⁰⁰.
- **Selective on top of random** removes a further 1.13 pp in the mean (0.94 pp in the median). Mann–Whitney on Δ: p = .0044.

**α × γ (`alpha_bins_p3`, figure `p3_b51_alpha_bins_by_gamma`):**
- **Frozen arm:** flat near the ceiling up to α 0.4 (97–100 %), then falling with α. No peak at moderate α.
- **Reacting arm:** peaks at α 0.4–0.5 in every γ band, e.g. 16.3 → 35.5 → 6.3 % at γ 0.100–0.125, and 26.3 → 57.9 → 10.8 % at γ 0.175–0.200.

**Model 2 on the reacting arm (`model_p3$dynamic`).** All three s interactions of the main design reappear with the same sign:
- b(s) = −0.093 (SE 0.013);
- s×ω = −0.314 (0.047);
- s×α = −0.378 (0.057);
- s×N = −0.00058 (0.0001);
- pseudo-R² = 0.583.

The γ coefficients are not comparable in magnitude with Table 3, because γ spans only 0.1 units here. On the frozen arm (`model_p3$static`, no s terms) the pseudo-R² is 0.399; ω (−3.13) and the α spline (F = 354) dominate, and d and σ are not significant.

**ω gradient (`omega_gradient_p3`):**
- **On the reacting arm** (log-odds): b(s) = −0.085, +0.089, +0.026, −0.145, −0.190, −0.129 across the six bands. Protective from ω ≥ 0.35, p ≤ .0002.
- **On Δ in pp (main version):** −0.68, +1.46, +0.67, −2.46, −3.15, −1.27.
  - Significant only at 0.35–0.65 and 0.65–0.85 (p < 10⁻⁷).
  - At ω ≥ 0.85: p = .08. At 0.05–0.15: p = .055, in the harmful direction.
- **On the difference of empirical logits (secondary):** the same pattern; significant at 0.35–0.65 (−0.233, p < 10⁻⁷) and 0.65–0.85 (−0.172, p = .002).
- **Pooled:** −1.20 pp (SE 0.25) on Δ; −0.125 (SE 0.024) on the empirical-logit difference.

**Two-part (`twopart_p3`, pooled over ω):**
- On the reacting arm, s does not change take-off: logit b = −0.021 (SE 0.023, p = .36; χ²(1) = 0.98, p = .32). It reduces size given take-off: b = −0.081 (SE 0.013, p < 10⁻⁹).
- On the frozen arm, neither: b = 0.022 (p = .76) and 0.033 (p = .17), as the placebo requires.

The per-band two-part estimates are in section 5 (computed there with `omega_twopart()` for the comparison).

**C1 figure (`p3_c1_1_change_homophily`):** homophily over time in the reacting arm, with the pre-epidemic rounds plus the dynamic arm on `t.phase`. Selective and random separate from round 11, as in the main design.

**Exported figures:**
- `plots/print/p3_c1_1_change_homophily.png`
- `plots/print/p3_b51_alpha_bins_by_gamma.png`

Nothing was copied into the manuscript.

### 4.3a Additions of 14 Oct (second request)

**Joint placebo test (`placebo_p3$joint`).** All four s terms of Model 2 (s, s×ω, s×α, s×N) were tested together on the frozen arm: quasi-binomial F test on the deviance difference between `MAIN_TERMS` and `MAIN_TERMS` without the s terms.

| | R (`placebo_p3$joint`) | Claude Science (Python) |
|---|---|---|
| F(4, 47344) | 0.7944 | 0.795 |
| p | 0.5286 | 0.528 |

The two agree to the printed digits. The manuscript now reports F = 0.79 (it had 0.80, rounded from Python's 0.795).

**Reacting-arm α bins by condition (`alpha_bins_p3$by_condition`).** `alpha_bins_by_gamma()` fitted separately for random and selective contact reduction, in 0.05-wide γ bands. s is constant within each fit and is dropped from the covariates through the new `covariates` argument; its default keeps the `alpha_bins` target unchanged, which re-ran with the same hash. Adjusted final size, %:

| γ band | α bin | random | selective |
|---|---|---|---|
| 0.10–0.15 | [0, 0.1] | 17.34 | 17.80 |
| 0.10–0.15 | (0.1, 0.2] | 20.77 | 23.21 |
| 0.10–0.15 | (0.2, 0.3] | 27.57 | 30.09 |
| 0.10–0.15 | (0.3, 0.4] | 36.81 | 35.38 |
| 0.10–0.15 | (0.4, 0.5] | **42.03** | **36.51** |
| 0.10–0.15 | (0.5, 0.6] | 34.85 | 30.64 |
| 0.10–0.15 | (0.6, 0.7] | 22.10 | 22.10 |
| 0.10–0.15 | (0.7, 0.8] | 15.78 | 15.61 |
| 0.10–0.15 | (0.8, 0.9] | 7.34 | 6.53 |
| 0.15–0.20 | [0, 0.1] | 21.81 | 26.15 |
| 0.15–0.20 | (0.1, 0.2] | 30.83 | 33.71 |
| 0.15–0.20 | (0.2, 0.3] | 39.11 | 39.86 |
| 0.15–0.20 | (0.3, 0.4] | 52.08 | 46.87 |
| 0.15–0.20 | (0.4, 0.5] | **58.59** | **50.79** |
| 0.15–0.20 | (0.5, 0.6] | 54.66 | 48.68 |
| 0.15–0.20 | (0.6, 0.7] | 35.95 | 34.32 |
| 0.15–0.20 | (0.7, 0.8] | 25.71 | 25.55 |
| 0.15–0.20 | (0.8, 0.9] | 10.70 | 10.25 |

The peak at α 0.4–0.5 appears under both conditions and in both bands, so it does not depend on selective sorting. At γ 0.10–0.15 the values match Claude Science's (random 17.3 / 42.0 / 7.3 %, selective 17.8 / 36.5 / 6.5 % at α < 0.1 / 0.4–0.5 / 0.8–0.9).

### 4.4 Printed objects

`check_layout_p3`, the data checks, `check_p3`, `placebo_p3`, `paired_p3`, `alpha_bins_p3`, `model_p3`, `omega_gradient_p3`, `twopart_p3`. `alpha_bins_p3$bins` is abbreviated by the printer; all 72 values are in `$difference` and in section 5.

```

### check_layout_p3 (summary)
$n_dirs
[1] 80

$total
[1] 60000

$batch_info_files
[1] "c1-batch-info.txt" "c2-batch-info.txt" "c3-batch-info.txt" "c4-batch-info.txt" "c5-batch-info.txt"

$batch_info_total
[1] 60000

$total_matches
[1] TRUE

directories failing: 0   rows per directory: 285-2000 

ss_data_p3_complete: 60000  ss_data_p3_filtered: 47365  (21.1% excluded)  rs_data_p3_filtered rows: 3188474  sims: 47365 
runs per N:
   80   160   240   320   400   480 
10000 10000 10000 10000 10000 10000 
sim.stage x phase:
                  
                   dynamic    post     pre  static
  active-epidemic   985516       0       0 1160928
  post-epidemic          0  473650       0       0
  pre-epidemic           0       0  473650       0
  stopped-epidemic   47365       0       0   47365
nb.ep.structure on pre-epidemic rounds:
static 
473650 
stopped-epidemic rounds per sim:
    2 
47365 
first active round by arm (sim.round):
$dynamic
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   16.0    28.0    33.0    36.5    40.0   225.0 

$static
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
     11      11      11      11      11      11 

first active t.phase by arm:
$dynamic
[1] 11 11

$static
[1] 11 11


### check_p3
$n_sims
[1] 47365

$static_active_rounds
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    4.0    16.0    21.0    24.5    28.0   213.0 

$max_range_degree
[1] 0

$max_range_clustering
[1] 0

$max_range_assortativity
[1] 0

$tolerance
[1] 1e-09

$start_network_shift
$start_network_shift$compared
[1] "static stopped-epidemic round vs last static active-epidemic round"

$start_network_shift$n_sims
[1] 47365

$start_network_shift$share_changed
[1] 0.88405

$start_network_shift$by_condition
  nb.selective     n share_changed mean_d_degree mean_abs_d_degree mean_d_clustering mean_abs_d_clustering mean_d_homophily mean_abs_d_homophily
1       random 23587       0.88426     0.0070551          0.029423         0.0022460             0.0043894       0.00011966            0.0043285
2    selective 23778       0.88384     0.0073344          0.029419         0.0023466             0.0044957       0.00025479            0.0044131

$start_network_shift$tests
        measure        t    df        p    chisq
1 share_changed       NA     1 0.887544 0.019997
2      d_degree -0.67465 47359 0.499902       NA
3  d_clustering -1.33927 47340 0.180490       NA
4   d_homophily -1.92182 47357 0.054634       NA



### placebo_p3
$n
[1] 47365

$unadjusted
     estimate       se       p     ci_lo    ci_hi
1 -0.00068984 0.033795 0.98371 -0.066928 0.065549

$adjusted
  estimate       se       p     ci_lo  ci_hi
1 0.026717 0.035246 0.44844 -0.042365 0.0958


### paired_p3
$by_condition
  nb.selective     n static_mean static_median dynamic_mean dynamic_median delta_mean delta_median share_reduced share_unchanged share_increased takeoff_static takeoff_dynamic
1       random 23587      95.405         99.75       37.434         21.562    -57.971      -70.312       0.89812        0.064146        0.037733        0.98270         0.58503
2    selective 23778      95.402         99.75       36.305         21.042    -59.098      -71.250       0.91358        0.053285        0.033140        0.98272         0.58054

$signed_rank
          nb.selective       V p
random          random 2538258 0
selective    selective 2435435 0

$selective_vs_random
          W         p delta_mean_diff delta_median_diff
1 276184946 0.0043621         -1.1265           -0.9375

$compare_groups
$compare_groups$method
[1] "Wilcoxon rank sum test with continuity correction"

$compare_groups$p
[1] 0.0043621

$compare_groups$selective
    min     max    mean      sd  median     iqr 
-99.792  99.792 -59.098  38.595 -71.250  73.250 

$compare_groups$random
    min     max    mean      sd  median     iqr 
-99.792  99.750 -57.971  39.352 -70.312  77.500 



### alpha_bins_p3$bins
# A tibble: 72 ├ù 8
   gamma_band  ab         alpha     n   fit    lo    hi arm   
   <chr>       <fct>      <dbl> <int> <dbl> <dbl> <dbl> <chr> 
 1 0.100-0.125 [0,0.1]   0.0510  1531  98.0  97.4  98.4 static
 2 0.100-0.125 (0.1,0.2] 0.150   1515  98.1  97.6  98.6 static
 3 0.100-0.125 (0.2,0.3] 0.250   1410  97.8  97.2  98.3 static
 4 0.100-0.125 (0.3,0.4] 0.351   1519  97.2  96.5  97.7 static
 5 0.100-0.125 (0.4,0.5] 0.451   1541  95.2  94.4  96.0 static
 6 0.100-0.125 (0.5,0.6] 0.549   1482  89.4  88.1  90.5 static
 7 0.100-0.125 (0.6,0.7] 0.644   1106  81.3  79.3  83.1 static
 8 0.100-0.125 (0.7,0.8] 0.747    794  77.2  74.5  79.7 static
 9 0.100-0.125 (0.8,0.9] 0.851   1005  69.8  67.3  72.1 static
10 0.125-0.150 [0,0.1]   0.0515  1502  99.4  99.1  99.7 static
# Ôä╣ 62 more rows

### alpha_bins_p3$difference
    gamma_band        ab static dynamic dynamic_minus_static
1  0.100-0.125   [0,0.1] 97.969 16.2923              -81.677
2  0.100-0.125 (0.1,0.2] 98.148 20.1834              -77.964
3  0.100-0.125 (0.2,0.3] 97.822 26.6013              -71.221
4  0.100-0.125 (0.3,0.4] 97.168 32.9521              -64.216
5  0.100-0.125 (0.4,0.5] 95.222 35.5169              -59.705
6  0.100-0.125 (0.5,0.6] 89.374 27.7684              -61.605
7  0.100-0.125 (0.6,0.7] 81.268 18.4683              -62.799
8  0.100-0.125 (0.7,0.8] 77.209 13.1948              -64.014
9  0.100-0.125 (0.8,0.9] 69.752  6.3479              -63.404
10 0.125-0.150   [0,0.1] 99.450 18.9940              -80.456
11 0.125-0.150 (0.1,0.2] 99.387 24.0872              -75.300
12 0.125-0.150 (0.2,0.3] 99.510 31.4818              -68.029
13 0.125-0.150 (0.3,0.4] 99.100 39.3690              -59.731
14 0.125-0.150 (0.4,0.5] 98.571 43.2553              -55.316
15 0.125-0.150 (0.5,0.6] 96.217 38.2251              -57.992
16 0.125-0.150 (0.6,0.7] 91.044 26.3879              -64.656
17 0.125-0.150 (0.7,0.8] 87.291 18.6495              -68.642
18 0.125-0.150 (0.8,0.9] 83.377  7.6397              -75.737
19 0.150-0.175   [0,0.1] 99.765 21.9392              -77.826
20 0.150-0.175 (0.1,0.2] 99.773 30.5538              -69.219
21 0.150-0.175 (0.2,0.3] 99.714 36.5493              -63.164
22 0.150-0.175 (0.3,0.4] 99.641 48.1311              -51.510
23 0.150-0.175 (0.4,0.5] 99.495 51.3561              -48.139
24 0.150-0.175 (0.5,0.6] 98.287 47.2639              -51.023
25 0.150-0.175 (0.6,0.7] 95.071 31.2921              -63.779
26 0.150-0.175 (0.7,0.8] 92.398 23.1184              -69.280
27 0.150-0.175 (0.8,0.9] 91.821 10.2436              -81.577
28 0.175-0.200   [0,0.1] 99.947 26.2993              -73.648
29 0.175-0.200 (0.1,0.2] 99.949 34.0043              -65.945
30 0.175-0.200 (0.2,0.3] 99.912 42.5332              -57.378
31 0.175-0.200 (0.3,0.4] 99.964 50.5682              -49.396
32 0.175-0.200 (0.4,0.5] 99.812 57.8927              -41.920
33 0.175-0.200 (0.5,0.6] 99.231 56.0532              -43.178
34 0.175-0.200 (0.6,0.7] 97.279 39.0685              -58.210
35 0.175-0.200 (0.7,0.8] 95.425 28.3786              -67.046
36 0.175-0.200 (0.8,0.9] 94.674 10.8441              -83.830

### model_p3$dynamic
$coefficients
                                           term    estimate         se         t           p
(Intercept)                         (Intercept) -1.48767089 2.7891e-02  -53.3384  0.0000e+00
nb.isselective                   nb.isselective -0.09268901 1.3406e-02   -6.9137  4.7799e-12
nb.N                                       nb.N -0.00164401 5.1685e-05  -31.8080 1.0455e-219
nb.d                                       nb.d -5.23055901 2.9340e-02 -178.2732  0.0000e+00
nb.omega                               nb.omega -1.02008488 2.3776e-02  -42.9038  0.0000e+00
nb.gamma                               nb.gamma  8.66124875 9.5220e-01    9.0960  9.7230e-20
nb.sigma                               nb.sigma -1.25461332 1.2397e-02 -101.2044  0.0000e+00
nb.N:nb.d                             nb.N:nb.d -0.00372298 1.9670e-04  -18.9271  1.3437e-79
nb.d:nb.gamma                     nb.d:nb.gamma -3.27285946 9.5491e-01   -3.4274  6.0987e-04
nb.omega:nb.gamma             nb.omega:nb.gamma -3.90139798 8.2083e-01   -4.7530  2.0102e-06
nb.isselective:nb.omega nb.isselective:nb.omega -0.31375062 4.6923e-02   -6.6864  2.3119e-11
nb.isselective:nb.alpha nb.isselective:nb.alpha -0.37819528 5.6592e-02   -6.6828  2.3704e-11
nb.isselective:nb.N         nb.isselective:nb.N -0.00057988 9.7807e-05   -5.9288  3.0724e-09

$blocks
                                          block df df_resid        F         p   log10_p
1 alpha (spline and its interaction with gamma)  8    47344 1097.004 0.000e+00 -1738.320
2                        alpha x gamma (spline)  4    47344   26.869 2.665e-22   -21.574

$pseudo_r2
[1] 0.5834

$n
[1] 47365


### model_p3$static
$coefficients
                               term    estimate         se         t           p
(Intercept)             (Intercept)  5.8906e+00 0.32948614  17.87808  2.9996e-71
nb.N                           nb.N -3.2613e-04 0.00017386  -1.87583  6.0685e-02
nb.d                           nb.d  2.6840e-02 0.10008254   0.26818  7.8856e-01
nb.omega                   nb.omega -3.1272e+00 0.11320294 -27.62512 1.1736e-166
nb.gamma                   nb.gamma  5.4437e+01 9.45053789   5.76022  8.4521e-09
nb.sigma                   nb.sigma -4.2527e-02 0.04082976  -1.04158  2.9761e-01
nb.N:nb.d                 nb.N:nb.d -6.7123e-04 0.00059579  -1.12663  2.5990e-01
nb.d:nb.gamma         nb.d:nb.gamma  2.1308e+00 3.22075483   0.66158  5.0825e-01
nb.omega:nb.gamma nb.omega:nb.gamma -2.1027e+01 3.54622335  -5.92942  3.0611e-09

$blocks
                                          block df df_resid       F          p  log10_p
1 alpha (spline and its interaction with gamma)  8    47348 354.189 0.0000e+00 -588.980
2                        alpha x gamma (spline)  4    47348  15.469 1.1921e-12  -11.924

$pseudo_r2
[1] 0.39935

$n
[1] 47365

gamma ~ U[0.10, 0.20]: gamma coefficients not comparable in magnitude with Table 3 

### omega_gradient_p3$dynamic
$bands
               band     n  estimate       se          p    share
Estimate     < 0.05  2455 -0.084835 0.063229 1.7981e-01 0.051832
Estimate1 0.05-0.15  5232  0.088618 0.043979 4.3958e-02 0.110461
Estimate2 0.15-0.35 10335  0.025707 0.030003 3.9156e-01 0.218199
Estimate3 0.35-0.65 14172 -0.145010 0.023616 8.4541e-10 0.299208
Estimate4 0.65-0.85  8760 -0.190462 0.029435 1.0286e-10 0.184947
Estimate5    > 0.85  6411 -0.129259 0.035002 2.2352e-04 0.135353

$pooled
[1] -0.073239

$weighted_sum
[1] -0.085108

$share_above_015
[1] 0.83771


### omega_gradient_p3$delta_pp (main version)
$bands
       band     n estimate      se          p    share
1    < 0.05  2455 -0.68210 1.10915 5.3863e-01 0.051832
2 0.05-0.15  5232  1.46246 0.76298 5.5321e-02 0.110461
3 0.15-0.35 10335  0.66954 0.51786 1.9608e-01 0.218199
4 0.35-0.65 14172 -2.45557 0.44279 2.9799e-08 0.299208
5 0.65-0.85  8760 -3.15217 0.58785 8.4327e-08 0.184947
6    > 0.85  6411 -1.26582 0.72547 8.1063e-02 0.135353

$pooled
[1] -1.196

$pooled_se
[1] 0.25415


### omega_gradient_p3$delta_elogit (secondary)
$bands
       band     n  estimate       se          p    share
1    < 0.05  2455 -0.165028 0.104373 1.1398e-01 0.051832
2 0.05-0.15  5232  0.046732 0.071556 5.1373e-01 0.110461
3 0.15-0.35 10335 -0.047735 0.048952 3.2952e-01 0.218199
4 0.35-0.65 14172 -0.233137 0.042168 3.2820e-08 0.299208
5 0.65-0.85  8760 -0.172176 0.055226 1.8287e-03 0.184947
6    > 0.85  6411 -0.048585 0.067301 4.7038e-01 0.135353

$pooled
[1] -0.12537

$pooled_se
[1] 0.023827


### twopart_p3
$dynamic
             n n_takeoff p_takeoff_random p_takeoff_selective size_given_takeoff_random size_given_takeoff_selective     b_all   se_all      p_all    b_take  se_take  p_take    b_cond se_cond     p_cond
Estimate 47365     27603          0.58503             0.58054                    62.129                       60.647 -0.073239 0.013437 5.0492e-08 -0.021011 0.022807 0.35691 -0.080573 0.01284 3.5493e-10

$static
             n n_takeoff p_takeoff_random p_takeoff_selective size_given_takeoff_random size_given_takeoff_selective    b_all   se_all   p_all   b_take  se_take  p_take   b_cond  se_cond  p_cond
Estimate 47365     46546           0.9827             0.98272                    97.031                        97.03 0.026717 0.035246 0.44844 0.021697 0.071893 0.76281 0.032811 0.023998 0.17156

$takeoff_dynamic
$takeoff_dynamic$table
         takeoff
selective     0     1
        0  9788 13799
        1  9974 13804

$takeoff_dynamic$chisq
[1] 0.98134

$takeoff_dynamic$df
[1] 1

$takeoff_dynamic$p
[1] 0.32187

$takeoff_dynamic$p_takeoff_random
[1] 0.58503

$takeoff_dynamic$p_takeoff_selective
[1] 0.58054

$takeoff_dynamic$diff_pp
[1] -0.4489



### exported figures
                                            size               mtime
plots/print/p3_b51_alpha_bins_by_gamma.png 49422 2026-10-14 13:45:11
plots/print/p3_c1_1_change_homophily.png   31812 2026-10-14 13:45:07
```

## 5. Comparison with Claude Science's independent check

`reports/phase3-independent-check/p3_independent_check.md` (14 Oct 2026, committed with this report as provenance) re-computes Phase 3 in Python (pandas/statsmodels) from the same `data/phase3/`.

**How the comparison was made**
- **CSV values:** every number in its three CSVs (`p3_paired_comparison.csv`, `p3_omega_gradient.csv`, `p3_alpha_bins_both_arms.csv`) is compared at full precision with the corresponding R value.
- **Text-only values:** numbers that appear only in the note's text (placebo, Model 2, the pooled estimates, one p-value) are compared at the precision printed there.
- **Derived CSV columns:** the CSVs' `reduction_pp` and `dyn_over_static` are functions of the two arms' values, so they're not listed separately.
- **Where the R values come from:**
  - mostly from the `*_p3` targets;
  - per-band take-off / size-given-take-off: `omega_twopart()` on the reacting arm, because `twopart_p3` is pooled over ω;
  - Run A restricted to γ 0.1–0.2: `omega_gradient()` on `ss_data_filtered` with 0.1 ≤ γ < 0.2, 15,626 runs as in the note.

  These two were computed for this comparison with the pipeline's own functions; they are not targets.

**Result: 242 numbers compared, no unexplained difference.**

| verdict | numbers | meaning |
|---|---|---|
| identical | 192 | \|difference\| ≤ 10⁻⁹ (relative to the value, at least 1) |
| rounding | 10 | text value equals the R value rounded to the printed digits (all of Model 2) |
| ≈ convergence (A) | 22 | relative difference ≤ 10⁻⁴: SEs, one α bin, take-off p-values |
| p: t vs normal (B) | 12 | p-values of quasi-binomial models |
| differs (C) | 3 | placebo: different covariate set |
| differs (D) | 2 | pooled estimates: different covariate set |
| differs (E) | 1 | Mann–Whitney p in the note's text |

| section | numbers | identical | rounding | A | B | C | D | E |
|---|---|---|---|---|---|---|---|---|
| `paired_p3` | 25 | 24 | | | | | | 1 |
| `placebo_p3` | 3 | | | | | 3 | | |
| `model_p3` | 10 | | 10 | | | | | |
| `omega_gradient_p3` | 43 | 33 | | 5 | 4 | | 1 | |
| two-part by band (`omega_twopart()`) | 36 | 18 | | 10 | 8 | | | |
| `twopart_p3` (take-off rates) | 4 | 4 | | | | | | |
| Run A, γ 0.1–0.2 (`omega_gradient()`) | 13 | 6 | | 6 | | | 1 | |
| `alpha_bins_p3` | 108 | 107 | | 1 | | | | |
| **total** | **242** | **192** | **10** | **22** | **12** | **3** | **2** | **1** |

**Explanations**

- **(A) Convergence tolerance.** Coefficients agree to about 10⁻⁹ or better. SEs differ from the seventh significant digit on, and one α-bin prediction by 1.8 × 10⁻⁸ pp. Both implementations stop the IRLS iterations at a tolerance, and the quasi-binomial dispersion (Pearson χ² / residual df in both) inherits the last iteration's fitted values. The binomial take-off p-values follow their SEs.
- **(B) t versus normal reference distribution.** For quasi-binomial models, R's `summary.glm` computes p from a t distribution with the residual degrees of freedom; statsmodels uses the normal distribution. The estimates and SEs are the same, so R's p is slightly larger, e.g. 0.17981 vs 0.17968 at ω < 0.05 with 2,439 residual df. Where both use the same distribution, the p-values agree: to 10⁻¹⁴ for the Gaussian `lm` on Δ, and to the convergence tolerance (A) for the binomial take-off model.
- **(C) Placebo specification.** The note's b(s) = −0.0059 (SE 0.0472, p = .90) is reproduced exactly by Model 2's terms without the s interactions, i.e. with ω and ω × γ: −0.00594 (SE 0.04723, p = .900). `placebo_p3` follows the brief (`STRATUM_TERMS`, no ω terms) and gives 0.0267 (SE 0.0352, p = .45). Both are ≈ 0 by a wide margin.

  | placebo specification, static arm | b(s) | SE | p |
  |---|---|---|---|
  | `STRATUM_TERMS` (target, as the brief specifies) | 0.02672 | 0.03525 | 0.448 |
  | Model 2 terms without s interactions (the note's) | −0.00594 | 0.04723 | 0.900 |
  | Model 2 terms with s interactions | −0.01840 | 0.07381 | 0.803 |
  | s only (target, `unadjusted`) | −0.00069 | 0.03380 | 0.984 |

- **(D) Pooled estimates.** `omega_gradient()`'s pooled estimate uses the within-band specification (`STRATUM_TERMS`, no ω terms), so that it stays comparable with the band estimates and their run-weighted average. The note's pooled values include ω.

  | | note | `STRATUM_TERMS` (target) | `STRATUM_TERMS` + ω | + ω + ω × γ |
  |---|---|---|---|---|
  | reacting arm, b(s) (SE) | −0.082 (0.013) | −0.0732 (0.0134) | −0.0821 (0.0134) | −0.0824 (0.0134) |
  | Run A, γ 0.1–0.2, b(s) (SE) | −0.116 (0.023) | −0.1116 (0.0234) | −0.1162 (0.0233) | −0.1161 (0.0233) |

  With ω, R reproduces the note.
- **(E) Mann–Whitney p for Δ, selective vs random.** The note's text says p = 0.0043. R gives 0.0043621, with or without continuity correction, which rounds to 0.0044. The value isn't in the note's CSVs, so the cause can't be pinned down; it is most likely truncated rather than rounded. Not material either way. *Update, 21 Oct:* most likely explained by floating-point noise in Δ breaking ties; on cache-read data R gives 0.0043109. With Δ rounded to 10⁻⁸, R gives 0.0043812 (see the note at the top of this report).

The **start-network shift** in the note's section 3 is measured on a subset (one shard per N and chunk, 31,113 runs), so it isn't compared row by row. It agrees with the full-data diagnostic in section 4.2. The note's **section 7 (C1 in the reacting arm)** has no Phase 3 target and isn't compared.

### 5.1 Row-by-row tables

Values are printed to 7 significant digits; the difference is R − Claude Science at full precision.

#### paired

| quantity | Claude Science | R target | difference | verdict | note |
|---|---|---|---|---|---|
| n, random |    23587 |    23587 | 0 | identical |  |
| n, selective |    23778 |    23778 | 0 | identical |  |
| static_mean, random | 95.40547 | 95.40547 | 0 | identical |  |
| static_mean, selective | 95.40244 | 95.40244 | -1.4e-14 | identical |  |
| static_mdn, random |    99.75 |    99.75 | 0 | identical |  |
| static_mdn, selective |    99.75 |    99.75 | 0 | identical |  |
| dyn_mean, random | 37.43436 | 37.43436 | 0 | identical |  |
| dyn_mean, selective | 36.30488 | 36.30488 | 0 | identical |  |
| dyn_mdn, random |  21.5625 |  21.5625 | 0 | identical |  |
| dyn_mdn, selective | 21.04167 | 21.04167 | 0 | identical |  |
| delta_mean, random | -57.97111 | -57.97111 | 7.1e-15 | identical |  |
| delta_mean, selective | -59.09757 | -59.09757 | 0 | identical |  |
| delta_mdn, random | -70.3125 | -70.3125 | 0 | identical |  |
| delta_mdn, selective |   -71.25 |   -71.25 | 0 | identical |  |
| share_lower, random | 0.8981218 | 0.8981218 | 0 | identical |  |
| share_lower, selective | 0.9135756 | 0.9135756 | 0 | identical |  |
| share_equal, random | 0.0641455 | 0.0641455 | 0 | identical |  |
| share_equal, selective | 0.05328455 | 0.05328455 | 0 | identical |  |
| share_higher, random | 0.03773265 | 0.03773265 | 0 | identical |  |
| share_higher, selective | 0.03313988 | 0.03313988 | 0 | identical |  |
| takeoff_static, random | 0.9827023 | 0.9827023 | 0 | identical |  |
| takeoff_static, selective | 0.9827151 | 0.9827151 | 0 | identical |  |
| takeoff_dyn, random | 0.5850256 | 0.5850256 | 0 | identical |  |
| takeoff_dyn, selective | 0.5805366 | 0.5805366 | 0 | identical |  |
| Δ selective vs random, Mann–Whitney p |   0.0043 | 0.004362139 | 6.2e-05 | differs (E) | note text, rounded |

#### placebo

| quantity | Claude Science | R target | difference | verdict | note |
|---|---|---|---|---|---|
| b(s) on static size |  -0.0059 | 0.02671741 | 0.033 | differs (C) | note text, rounded; R: STRATUM_TERMS |
| SE |   0.0472 | 0.03524633 | -0.012 | differs (C) | note text, rounded |
| p |      0.9 | 0.4484429 | -0.45 | differs (C) | note text, rounded |

#### model

| quantity | Claude Science | R target | difference | verdict | note |
|---|---|---|---|---|---|
| b(s) |   -0.093 | -0.09268901 | 0.00031 | rounding | note text, rounded |
| SE b(s) |    0.013 | 0.01340649 | 0.00041 | rounding | note text, rounded |
| s×ω |   -0.314 | -0.3137506 | 0.00025 | rounding | note text, rounded |
| SE s×ω |    0.047 | 0.04692337 | -7.7e-05 | rounding | note text, rounded |
| s×α |   -0.378 | -0.3781953 | -0.0002 | rounding | note text, rounded |
| SE s×α |    0.057 | 0.05659247 | -0.00041 | rounding | note text, rounded |
| s×N |  -0.0006 | -0.000579879 | 2e-05 | rounding | note text, rounded |
| SE s×N |   0.0001 | 9.78069e-05 | -2.2e-06 | rounding | note text, rounded |
| d×N |  -0.0037 | -0.003722978 | -2.3e-05 | rounding | note text, rounded |
| pseudo-R² |    0.583 | 0.5833964 | 0.0004 | rounding | note text, rounded |

#### ω gradient

| quantity | Claude Science | R target | difference | verdict | note |
|---|---|---|---|---|---|
| <0.05: n |     2455 |     2455 | 0 | identical |  |
| <0.05: b(s), reacting arm | -0.08483545 | -0.08483545 | 2.2e-14 | identical |  |
| <0.05: SE | 0.06322854 | 0.06322854 | 5.4e-10 | identical |  |
| <0.05: p | 0.1796844 | 0.1798093 | 0.00012 | p: t vs normal (B) |  |
| <0.05: b(s) on Δ (pp) | -0.6820986 | -0.6820986 | 2e-14 | identical |  |
| <0.05: SE | 1.109151 | 1.109151 | -2e-14 | identical |  |
| <0.05: p | 0.5386296 | 0.5386296 | 4.2e-15 | identical |  |
| 0.05-0.15: n |     5232 |     5232 | 0 | identical |  |
| 0.05-0.15: b(s), reacting arm | 0.08861784 | 0.08861784 | -1.2e-10 | identical |  |
| 0.05-0.15: SE | 0.04397896 | 0.04397946 | 5e-07 | ≈ convergence (A) |  |
| 0.05-0.15: p | 0.04390406 | 0.04395767 | 5.4e-05 | p: t vs normal (B) |  |
| 0.05-0.15: b(s) on Δ (pp) | 1.462463 | 1.462463 | 1.4e-14 | identical |  |
| 0.05-0.15: SE | 0.7629821 | 0.7629821 | 3.8e-15 | identical |  |
| 0.05-0.15: p | 0.05532145 | 0.05532145 | -1.2e-15 | identical |  |
| 0.15-0.35: n |    10335 |    10335 | 0 | identical |  |
| 0.15-0.35: b(s), reacting arm | 0.02570691 | 0.02570691 | 4.7e-11 | identical |  |
| 0.15-0.35: SE | 0.03000246 | 0.03000271 | 2.5e-07 | ≈ convergence (A) |  |
| 0.15-0.35: p | 0.3915406 | 0.3915645 | 2.4e-05 | p: t vs normal (B) |  |
| 0.15-0.35: b(s) on Δ (pp) | 0.6695358 | 0.6695358 | 4.4e-14 | identical |  |
| 0.15-0.35: SE | 0.5178596 | 0.5178596 | 6.4e-15 | identical |  |
| 0.15-0.35: p | 0.1960779 | 0.1960779 | -2.3e-14 | identical |  |
| 0.35-0.65: n |    14172 |    14172 | 0 | identical |  |
| 0.35-0.65: b(s), reacting arm | -0.1450102 | -0.1450102 | 7.2e-12 | identical |  |
| 0.35-0.65: SE | 0.02361591 | 0.02361595 | 4e-08 | ≈ convergence (A) |  |
| 0.35-0.65: p | 8.233444e-10 | 8.454054e-10 | 2.2e-11 | identical |  |
| 0.35-0.65: b(s) on Δ (pp) | -2.455569 | -2.455569 | -6.5e-13 | identical |  |
| 0.35-0.65: SE | 0.4427864 | 0.4427864 | 5.2e-14 | identical |  |
| 0.35-0.65: p | 2.979907e-08 | 2.979907e-08 | -1.4e-19 | identical |  |
| 0.65-0.85: n |     8760 |     8760 | 0 | identical |  |
| 0.65-0.85: b(s), reacting arm | -0.1904616 | -0.1904616 | 5.1e-11 | identical |  |
| 0.65-0.85: SE | 0.0294348 | 0.02943491 | 1.1e-07 | ≈ convergence (A) |  |
| 0.65-0.85: p | 9.759808e-11 | 1.02857e-10 | 5.3e-12 | identical |  |
| 0.65-0.85: b(s) on Δ (pp) | -3.152167 | -3.152167 | 3e-13 | identical |  |
| 0.65-0.85: SE | 0.5878529 | 0.5878529 | -3.2e-14 | identical |  |
| 0.65-0.85: p | 8.432735e-08 | 8.432735e-08 | 1e-19 | identical |  |
| >=0.85: n |     6411 |     6411 | 0 | identical |  |
| >=0.85: b(s), reacting arm | -0.1292591 | -0.1292591 | 1.1e-10 | identical |  |
| >=0.85: SE | 0.03500139 | 0.03500167 | 2.8e-07 | ≈ convergence (A) |  |
| >=0.85: p | 0.0002216507 | 0.0002235244 | 1.9e-06 | p: t vs normal (B) |  |
| >=0.85: b(s) on Δ (pp) | -1.265823 | -1.265823 | 5.2e-14 | identical |  |
| >=0.85: SE | 0.725472 | 0.725472 | -1.9e-14 | identical |  |
| >=0.85: p | 0.08106312 | 0.08106312 | 4.6e-15 | identical |  |
| pooled b(s), reacting arm |   -0.082 | -0.07323898 | 0.0088 | differs (D) | note text, rounded |

#### two-part by band

| quantity | Claude Science | R target | difference | verdict | note |
|---|---|---|---|---|---|
| <0.05: take-off logit b(s) | 0.2325568 | 0.2325568 | -5.3e-11 | identical | R: omega_twopart() |
| <0.05: SE | 0.1114873 | 0.1114867 | -6.5e-07 | ≈ convergence (A) |  |
| <0.05: p | 0.03698332 | 0.03698223 | -1.1e-06 | p: t vs normal (B) |  |
| <0.05: size given take-off b(s) | -0.133972 | -0.133972 | 2.5e-12 | identical |  |
| <0.05: SE | 0.05978317 | 0.05978324 | 6.9e-08 | ≈ convergence (A) |  |
| <0.05: p | 0.02502828 | 0.02518765 | 0.00016 | p: t vs normal (B) |  |
| 0.05-0.15: take-off logit b(s) | 0.3053253 | 0.3053253 | 2.3e-15 | identical | R: omega_twopart() |
| 0.05-0.15: SE | 0.0723078 | 0.0723078 | -3.7e-16 | identical |  |
| 0.05-0.15: p | 2.415235e-05 | 2.415235e-05 | -5.7e-18 | identical |  |
| 0.05-0.15: size given take-off b(s) | -0.07171792 | -0.07171792 | 8.6e-13 | identical |  |
| 0.05-0.15: SE | 0.03902496 | 0.03902498 | 2.5e-08 | ≈ convergence (A) |  |
| 0.05-0.15: p | 0.06610001 | 0.06620042 | 0.0001 | p: t vs normal (B) |  |
| 0.15-0.35: take-off logit b(s) | 0.1419324 | 0.1419324 | -2.6e-12 | identical | R: omega_twopart() |
| 0.15-0.35: SE | 0.0512542 | 0.05125414 | -6.6e-08 | ≈ convergence (A) |  |
| 0.15-0.35: p | 0.005619659 | 0.005619598 | -6.1e-08 | p: t vs normal (B) |  |
| 0.15-0.35: size given take-off b(s) | -0.01897602 | -0.01897602 | 9.8e-14 | identical |  |
| 0.15-0.35: SE | 0.025501 | 0.025501 | 6e-09 | ≈ convergence (A) |  |
| 0.15-0.35: p | 0.4567988 | 0.4568276 | 2.9e-05 | p: t vs normal (B) |  |
| 0.35-0.65: take-off logit b(s) | -0.1437754 | -0.1437754 | 9.8e-15 | identical | R: omega_twopart() |
| 0.35-0.65: SE | 0.04158418 | 0.04158418 | -6.7e-16 | identical |  |
| 0.35-0.65: p | 0.0005453019 | 0.0005453019 | 3.6e-16 | identical |  |
| 0.35-0.65: size given take-off b(s) | -0.1150372 | -0.1150372 | 4.2e-15 | identical |  |
| 0.35-0.65: SE | 0.02047151 | 0.02047151 | 1e-10 | identical |  |
| 0.35-0.65: p | 1.916437e-08 | 1.976114e-08 | 6e-10 | identical |  |
| 0.65-0.85: take-off logit b(s) | -0.1620555 | -0.1620555 | 1.1e-09 | ≈ convergence (A) | R: omega_twopart() |
| 0.65-0.85: SE | 0.05164811 | 0.05164687 | -1.2e-06 | ≈ convergence (A) |  |
| 0.65-0.85: p | 0.001702873 | 0.001702435 | -4.4e-07 | p: t vs normal (B) |  |
| 0.65-0.85: size given take-off b(s) | -0.1634314 | -0.1634314 | 3.1e-10 | identical |  |
| 0.65-0.85: SE | 0.02746136 | 0.02746152 | 1.6e-07 | ≈ convergence (A) |  |
| 0.65-0.85: p | 2.659869e-09 | 2.841809e-09 | 1.8e-10 | identical |  |
| >=0.85: take-off logit b(s) | -0.1342749 | -0.1342749 | 2.2e-10 | identical | R: omega_twopart() |
| >=0.85: SE | 0.0597853 | 0.05978459 | -7.2e-07 | ≈ convergence (A) |  |
| >=0.85: p | 0.02470708 | 0.02470535 | -1.7e-06 | p: t vs normal (B) |  |
| >=0.85: size given take-off b(s) | -0.1282204 | -0.1282204 | 7.8e-11 | identical |  |
| >=0.85: SE | 0.03374799 | 0.03374811 | 1.3e-07 | ≈ convergence (A) |  |
| >=0.85: p | 0.0001450761 | 0.0001475712 | 2.5e-06 | p: t vs normal (B) |  |

#### Run A, γ 0.1–0.2

| quantity | Claude Science | R target | difference | verdict | note |
|---|---|---|---|---|---|
| <0.05: b(s) | 0.1542542 | 0.1542542 | 1.6e-14 | identical | R: omega_gradient() |
| <0.05: SE | 0.1080824 | 0.1080824 | 1.4e-09 | ≈ convergence (A) |  |
| 0.05-0.15: b(s) | 0.2138018 | 0.2138018 | -5.5e-10 | identical | R: omega_gradient() |
| 0.05-0.15: SE | 0.07633692 | 0.07633848 | 1.6e-06 | ≈ convergence (A) |  |
| 0.15-0.35: b(s) | -0.03349311 | -0.0334931 | 2.8e-10 | identical | R: omega_gradient() |
| 0.15-0.35: SE | 0.05034395 | 0.05034462 | 6.7e-07 | ≈ convergence (A) |  |
| 0.35-0.65: b(s) | -0.2358831 | -0.2358831 | 1.1e-11 | identical | R: omega_gradient() |
| 0.35-0.65: SE | 0.04256118 | 0.04256125 | 6.6e-08 | ≈ convergence (A) |  |
| 0.65-0.85: b(s) | -0.2565096 | -0.2565096 | 5e-11 | identical | R: omega_gradient() |
| 0.65-0.85: SE | 0.0518783 | 0.05187852 | 2.2e-07 | ≈ convergence (A) |  |
| >=0.85: b(s) | -0.1311925 | -0.1311925 | -2.4e-12 | identical | R: omega_gradient() |
| >=0.85: SE | 0.0593985 | 0.05939905 | 5.5e-07 | ≈ convergence (A) |  |
| pooled b(s) |   -0.116 | -0.1116227 | 0.0044 | differs (D) | note text, rounded |

#### twopart_p3

| quantity | Claude Science | R target | difference | verdict | note |
|---|---|---|---|---|---|
| take-off rate, frozen arm, random | 0.9827023 | 0.9827023 | 0 | identical |  |
| take-off rate, reacting arm, random | 0.5850256 | 0.5850256 | 0 | identical |  |
| take-off rate, frozen arm, selective | 0.9827151 | 0.9827151 | 0 | identical |  |
| take-off rate, reacting arm, selective | 0.5805366 | 0.5805366 | 0 | identical |  |

#### α bins

| quantity | Claude Science | R target | difference | verdict | note |
|---|---|---|---|---|---|
| γ 0.100-0.125, α (-0.001, 0.1]: n |     1531 |     1531 | 0 | identical |  |
| γ 0.100-0.125, α (-0.001, 0.1]: frozen % | 97.96896 | 97.96896 | -1.5e-09 | identical |  |
| γ 0.100-0.125, α (-0.001, 0.1]: reacting % | 16.29226 | 16.29226 | 7.5e-09 | identical |  |
| γ 0.100-0.125, α (0.1, 0.2]: n |     1515 |     1515 | 0 | identical |  |
| γ 0.100-0.125, α (0.1, 0.2]: frozen % | 98.14775 | 98.14775 | -5.3e-09 | identical |  |
| γ 0.100-0.125, α (0.1, 0.2]: reacting % | 20.18338 | 20.18338 | 7.8e-09 | identical |  |
| γ 0.100-0.125, α (0.2, 0.3]: n |     1410 |     1410 | 0 | identical |  |
| γ 0.100-0.125, α (0.2, 0.3]: frozen % | 97.82209 | 97.82209 | -4.6e-10 | identical |  |
| γ 0.100-0.125, α (0.2, 0.3]: reacting % |  26.6013 |  26.6013 | 7e-09 | identical |  |
| γ 0.100-0.125, α (0.3, 0.4]: n |     1519 |     1519 | 0 | identical |  |
| γ 0.100-0.125, α (0.3, 0.4]: frozen % | 97.16825 | 97.16825 | -6.9e-11 | identical |  |
| γ 0.100-0.125, α (0.3, 0.4]: reacting % | 32.95207 | 32.95207 | 5.5e-09 | identical |  |
| γ 0.100-0.125, α (0.4, 0.5]: n |     1541 |     1541 | 0 | identical |  |
| γ 0.100-0.125, α (0.4, 0.5]: frozen % | 95.22206 | 95.22206 | -6.4e-11 | identical |  |
| γ 0.100-0.125, α (0.4, 0.5]: reacting % | 35.51694 | 35.51694 | 4.6e-09 | identical |  |
| γ 0.100-0.125, α (0.5, 0.6]: n |     1482 |     1482 | 0 | identical |  |
| γ 0.100-0.125, α (0.5, 0.6]: frozen % | 89.37367 | 89.37367 | -1.1e-10 | identical |  |
| γ 0.100-0.125, α (0.5, 0.6]: reacting % | 27.76835 | 27.76835 | 6.4e-09 | identical |  |
| γ 0.100-0.125, α (0.6, 0.7]: n |     1106 |     1106 | 0 | identical |  |
| γ 0.100-0.125, α (0.6, 0.7]: frozen % | 81.26773 | 81.26773 | -8.5e-11 | identical |  |
| γ 0.100-0.125, α (0.6, 0.7]: reacting % | 18.46834 | 18.46834 | 8.3e-09 | identical |  |
| γ 0.100-0.125, α (0.7, 0.8]: n |      794 |      794 | 0 | identical |  |
| γ 0.100-0.125, α (0.7, 0.8]: frozen % | 77.20858 | 77.20858 | 1.5e-11 | identical |  |
| γ 0.100-0.125, α (0.7, 0.8]: reacting % | 13.19484 | 13.19484 | 7.7e-09 | identical |  |
| γ 0.100-0.125, α (0.8, 0.9]: n |     1005 |     1005 | 0 | identical |  |
| γ 0.100-0.125, α (0.8, 0.9]: frozen % | 69.75241 | 69.75241 | -2.7e-11 | identical |  |
| γ 0.100-0.125, α (0.8, 0.9]: reacting % | 6.347928 | 6.347928 | 8.4e-09 | ≈ convergence (A) |  |
| γ 0.125-0.150, α (-0.001, 0.1]: n |     1502 |     1502 | 0 | identical |  |
| γ 0.125-0.150, α (-0.001, 0.1]: frozen % | 99.44996 | 99.44996 | -1e-08 | identical |  |
| γ 0.125-0.150, α (-0.001, 0.1]: reacting % | 18.99399 | 18.99399 | 2.8e-09 | identical |  |
| γ 0.125-0.150, α (0.1, 0.2]: n |     1445 |     1445 | 0 | identical |  |
| γ 0.125-0.150, α (0.1, 0.2]: frozen % | 99.38742 | 99.38742 | -3.2e-09 | identical |  |
| γ 0.125-0.150, α (0.1, 0.2]: reacting % | 24.08723 | 24.08723 | 2.4e-09 | identical |  |
| γ 0.125-0.150, α (0.2, 0.3]: n |     1564 |     1564 | 0 | identical |  |
| γ 0.125-0.150, α (0.2, 0.3]: frozen % | 99.51032 | 99.51032 | -1.8e-08 | identical |  |
| γ 0.125-0.150, α (0.2, 0.3]: reacting % | 31.48177 | 31.48177 | 2e-09 | identical |  |
| γ 0.125-0.150, α (0.3, 0.4]: n |     1479 |     1479 | 0 | identical |  |
| γ 0.125-0.150, α (0.3, 0.4]: frozen % | 99.09987 | 99.09987 | -5.1e-11 | identical |  |
| γ 0.125-0.150, α (0.3, 0.4]: reacting % | 39.36898 | 39.36898 | 1.1e-09 | identical |  |
| γ 0.125-0.150, α (0.4, 0.5]: n |     1471 |     1471 | 0 | identical |  |
| γ 0.125-0.150, α (0.4, 0.5]: frozen % | 98.57136 | 98.57136 | -5.4e-11 | identical |  |
| γ 0.125-0.150, α (0.4, 0.5]: reacting % |  43.2553 |  43.2553 | 9.8e-10 | identical |  |
| γ 0.125-0.150, α (0.5, 0.6]: n |     1451 |     1451 | 0 | identical |  |
| γ 0.125-0.150, α (0.5, 0.6]: frozen % | 96.21688 | 96.21688 | -1.3e-10 | identical |  |
| γ 0.125-0.150, α (0.5, 0.6]: reacting % | 38.22512 | 38.22512 | 1.5e-09 | identical |  |
| γ 0.125-0.150, α (0.6, 0.7]: n |     1086 |     1086 | 0 | identical |  |
| γ 0.125-0.150, α (0.6, 0.7]: frozen % | 91.04412 | 91.04412 | -1.8e-10 | identical |  |
| γ 0.125-0.150, α (0.6, 0.7]: reacting % | 26.38787 | 26.38787 | 2.6e-09 | identical |  |
| γ 0.125-0.150, α (0.7, 0.8]: n |      782 |      782 | 0 | identical |  |
| γ 0.125-0.150, α (0.7, 0.8]: frozen % | 87.29138 | 87.29138 | -4.8e-11 | identical |  |
| γ 0.125-0.150, α (0.7, 0.8]: reacting % | 18.64945 | 18.64945 | 2.8e-09 | identical |  |
| γ 0.125-0.150, α (0.8, 0.9]: n |     1049 |     1049 | 0 | identical |  |
| γ 0.125-0.150, α (0.8, 0.9]: frozen % | 83.37718 | 83.37718 | -1.9e-10 | identical |  |
| γ 0.125-0.150, α (0.8, 0.9]: reacting % | 7.639722 | 7.639722 | 3e-09 | identical |  |
| γ 0.150-0.175, α (-0.001, 0.1]: n |     1553 |     1553 | 0 | identical |  |
| γ 0.150-0.175, α (-0.001, 0.1]: frozen % |  99.7649 |  99.7649 | -2.8e-10 | identical |  |
| γ 0.150-0.175, α (-0.001, 0.1]: reacting % | 21.93916 | 21.93916 | 7.9e-10 | identical |  |
| γ 0.150-0.175, α (0.1, 0.2]: n |     1495 |     1495 | 0 | identical |  |
| γ 0.150-0.175, α (0.1, 0.2]: frozen % | 99.77299 | 99.77299 | -1.9e-10 | identical |  |
| γ 0.150-0.175, α (0.1, 0.2]: reacting % | 30.55379 | 30.55379 | 6.8e-10 | identical |  |
| γ 0.150-0.175, α (0.2, 0.3]: n |     1437 |     1437 | 0 | identical |  |
| γ 0.150-0.175, α (0.2, 0.3]: frozen % | 99.71373 | 99.71373 | -9.5e-12 | identical |  |
| γ 0.150-0.175, α (0.2, 0.3]: reacting % | 36.54932 | 36.54932 | 4.4e-10 | identical |  |
| γ 0.150-0.175, α (0.3, 0.4]: n |     1420 |     1420 | 0 | identical |  |
| γ 0.150-0.175, α (0.3, 0.4]: frozen % | 99.64128 | 99.64128 | -3.3e-13 | identical |  |
| γ 0.150-0.175, α (0.3, 0.4]: reacting % | 48.13108 | 48.13108 | 1.5e-10 | identical |  |
| γ 0.150-0.175, α (0.4, 0.5]: n |     1461 |     1461 | 0 | identical |  |
| γ 0.150-0.175, α (0.4, 0.5]: frozen % |  99.4952 |  99.4952 | -1.3e-13 | identical |  |
| γ 0.150-0.175, α (0.4, 0.5]: reacting % | 51.35607 | 51.35607 | -1.9e-11 | identical |  |
| γ 0.150-0.175, α (0.5, 0.6]: n |     1431 |     1431 | 0 | identical |  |
| γ 0.150-0.175, α (0.5, 0.6]: frozen % | 98.28694 | 98.28694 | -5e-13 | identical |  |
| γ 0.150-0.175, α (0.5, 0.6]: reacting % |  47.2639 |  47.2639 | 1e-10 | identical |  |
| γ 0.150-0.175, α (0.6, 0.7]: n |     1071 |     1071 | 0 | identical |  |
| γ 0.150-0.175, α (0.6, 0.7]: frozen % |  95.0706 |  95.0706 | -6.8e-13 | identical |  |
| γ 0.150-0.175, α (0.6, 0.7]: reacting % | 31.29207 | 31.29207 | 6.2e-10 | identical |  |
| γ 0.150-0.175, α (0.7, 0.8]: n |      770 |      770 | 0 | identical |  |
| γ 0.150-0.175, α (0.7, 0.8]: frozen % | 92.39834 | 92.39834 | 2.6e-13 | identical |  |
| γ 0.150-0.175, α (0.7, 0.8]: reacting % | 23.11837 | 23.11837 | 8.1e-10 | identical |  |
| γ 0.150-0.175, α (0.8, 0.9]: n |     1073 |     1073 | 0 | identical |  |
| γ 0.150-0.175, α (0.8, 0.9]: frozen % | 91.82063 | 91.82063 | -6.1e-13 | identical |  |
| γ 0.150-0.175, α (0.8, 0.9]: reacting % | 10.24362 | 10.24362 | 1.1e-09 | identical |  |
| γ 0.175-0.200, α (-0.001, 0.1]: n |     1548 |     1548 | 0 | identical |  |
| γ 0.175-0.200, α (-0.001, 0.1]: frozen % | 99.94693 | 99.94693 | 0 | identical |  |
| γ 0.175-0.200, α (-0.001, 0.1]: reacting % | 26.29932 | 26.29932 | 5.3e-10 | identical |  |
| γ 0.175-0.200, α (0.1, 0.2]: n |     1552 |     1552 | 0 | identical |  |
| γ 0.175-0.200, α (0.1, 0.2]: frozen % | 99.94902 | 99.94902 | 0 | identical |  |
| γ 0.175-0.200, α (0.1, 0.2]: reacting % |  34.0043 |  34.0043 | 4e-10 | identical |  |
| γ 0.175-0.200, α (0.2, 0.3]: n |     1525 |     1525 | 0 | identical |  |
| γ 0.175-0.200, α (0.2, 0.3]: frozen % | 99.91167 | 99.91167 | 2.8e-14 | identical |  |
| γ 0.175-0.200, α (0.2, 0.3]: reacting % | 42.53319 | 42.53319 | 2.2e-10 | identical |  |
| γ 0.175-0.200, α (0.3, 0.4]: n |     1391 |     1391 | 0 | identical |  |
| γ 0.175-0.200, α (0.3, 0.4]: frozen % |  99.9638 |  99.9638 | -5.5e-13 | identical |  |
| γ 0.175-0.200, α (0.3, 0.4]: reacting % | 50.56822 | 50.56822 | -2.1e-11 | identical |  |
| γ 0.175-0.200, α (0.4, 0.5]: n |     1500 |     1500 | 0 | identical |  |
| γ 0.175-0.200, α (0.4, 0.5]: frozen % | 99.81237 | 99.81237 | 2.8e-14 | identical |  |
| γ 0.175-0.200, α (0.4, 0.5]: reacting % | 57.89274 | 57.89274 | -2.5e-10 | identical |  |
| γ 0.175-0.200, α (0.5, 0.6]: n |     1471 |     1471 | 0 | identical |  |
| γ 0.175-0.200, α (0.5, 0.6]: frozen % | 99.23076 | 99.23076 | 1.1e-13 | identical |  |
| γ 0.175-0.200, α (0.5, 0.6]: reacting % |  56.0532 |  56.0532 | -9.7e-11 | identical |  |
| γ 0.175-0.200, α (0.6, 0.7]: n |     1095 |     1095 | 0 | identical |  |
| γ 0.175-0.200, α (0.6, 0.7]: frozen % | 97.27861 | 97.27861 | 4.4e-13 | identical |  |
| γ 0.175-0.200, α (0.6, 0.7]: reacting % | 39.06848 | 39.06848 | 3.1e-10 | identical |  |
| γ 0.175-0.200, α (0.7, 0.8]: n |      744 |      744 | 0 | identical |  |
| γ 0.175-0.200, α (0.7, 0.8]: frozen % | 95.42497 | 95.42497 | 7.2e-13 | identical |  |
| γ 0.175-0.200, α (0.7, 0.8]: reacting % | 28.37865 | 28.37865 | 5e-10 | identical |  |
| γ 0.175-0.200, α (0.8, 0.9]: n |     1054 |     1054 | 0 | identical |  |
| γ 0.175-0.200, α (0.8, 0.9]: frozen % | 94.67388 | 94.67388 | 8.5e-13 | identical |  |
| γ 0.175-0.200, α (0.8, 0.9]: reacting % | 10.84414 | 10.84414 | 6.6e-10 | identical |  |


## 6. Decisions and departures to review

- **Function names.** Targets and functions can't share a name in targets (a target would depend on itself). The targets keep the brief's names; the functions are `paired_comparison()`, `placebo_static_arm()`, `alpha_bins_both_arms()` and so on.
- **Data detection.** `manifest_p3` (always run) is how the pipeline notices data. Without it the read targets would stay "up to date" as `NULL` after the data are unpacked.
- **Guards.** `twopart_p3` is behind the 1000-run guard too, because the spline specification can't be fitted on 12 runs. `paired_p3` needs ≥ 2 runs, `placebo_p3` ≥ 4.
- **`check_p3` scope (14 Oct).** It asserts the frozen network over the static arm's active-epidemic rounds, not its stopped round (section 4.2). The start-network shift is reported, not asserted.
- **Placebo and pooled specifications.** `placebo_p3` (adjusted) and the pooled estimate of `omega_gradient()` use `STRATUM_TERMS`, without ω terms, as the brief specifies for the within-band models. Claude Science's note adds ω. Both versions are in section 5 (C, D). For the manuscript, choose one and state it.
- **`as_proportion()`** rescales the outcome columns only when they're numeric. In `main`/`w0`, `net.static.pct.rec` is an all-NA logical column, which would otherwise turn into a double.
- **`plot_change_*(phase = …)`** follows the brief literally: the pre rounds plus the requested arm, so post-epidemic rounds are not drawn for Phase 3. The curves still reach round 40 because the last value is carried forward. Add `"post"` in `select_phase()` to draw the post-epidemic rounds themselves.
- **`add_phase_time()`:**
  - post-epidemic rounds are re-based with the dynamic arm, since they follow it;
  - each arm's `stopped-epidemic` round belongs to that arm.

  With the model's round logic, the static arm's stopped round therefore already contains the first tie revisions after the frozen outbreak (section 4.2).
- **`batch-info.txt` count.** `run-batch.sh` records no total, only `ngrid` and `reps per N`. `batch_info_count()` computes length(ngrid) × reps per file and sums over the chunk files (5 × 6 × 2,000 = 60,000).
- **Provenance not in git (14 Oct).** `data/phase3/provenance/` (batch-info, shard lists, source configs) stays gitignored together with the rest of `data/`. Its command lines contain the compute machine's user path, and it belongs with the data in the planned deposit. `check_layout_p3` reads it from disk. `reports/phase3-independent-check/` **is** committed, as provenance for section 5.
- **Rebuilding.** `Rscript run_targets.R` builds everything. `tar_make(names = tidyselect::ends_with("_p3"))` misses `ss_data_p3_complete`: its name doesn't end in `_p3`, and no other target needs it, so it stays `NULL` (this happened on 14 Oct and was fixed by building it by name).

## 7. For the authors

1. **Pairing wording.** The dynamic arm starts after one round of tie revisions following the frozen outbreak, not on the identical network (section 4.2). The shift is small and doesn't depend on the condition.
2. **The α peak is not in the frozen network.** Both implementations give the same 72 values (section 5): flat near 100 % up to α 0.4, then falling, in the frozen arm; the peak at α 0.4–0.5 appears only in the reacting arm. The note draws the manuscript consequence for §6.4.3 and the Discussion's percolation reading.
3. **Selective vs random adaptation.** Adapting at all removes about 58 pp at γ 0.1–0.2. Choosing whom to cut removes about 1.1 pp more (p = .0044). On Δ, the ω gradient is protective only at 0.35 ≤ ω < 0.85.
4. **Specification choice for the placebo and pooled estimates:** with or without ω (section 6).
