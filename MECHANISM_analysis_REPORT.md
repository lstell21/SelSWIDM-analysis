STATUS: done — check 3 passes with the Holm correction and the adjusted test (decision of 21 Oct, taken before H1/H2 were read). Verdicts by the criteria fixed in §2: **H1 not supported** (P1 fails, P2 holds, P3 fails); **H2 not supported** (P1 narrowly missed as fixed, P2 fails).

# Mechanism runs M1 / M2: analysis report

Claude Code, 21 Oct 2026, task 3c of `HANDOVER_claude-code.md`. Brief: `reports/memo/mechanism_run_brief.md` (v3, 20 Oct 2026). Code: `R/05_mechanism.R`, targets `mech_*` in `_targets.R`, tests in `tests/test_mechanism.R`.

## 1. Predictions (copied from the brief, unchanged)

**H1 Seeding (Discussion §7, lines 24–30; Result 3).** At low baseline homophily, selective
contact reduction raises the probability that an outbreak takes off (Run B: 74.4 % vs 70.9 %).
Proposed mechanism: during the outbreak, agents with low risk perception become each other's
neighbours, so early transmission runs through ties among them.
Predictions at ω = 0, selective vs random:
1. A larger share of early transmissions (first 5 rounds of the active epidemic) runs over ties
   formed during the outbreak.
2. Early infector–infectee pairs have lower risk perception (r.sigma).
3. Both differences are larger in runs that take off (final size > 10 %).

**H2 Path redundancy (Discussion, percolation paragraph replacement; Result 8 / Figure 9).**
Adaptation is least effective at moderate clustering (adapting/frozen ratio 0.17, 0.37, 0.09 at
α < 0.1, 0.4–0.5, 0.8–0.9, γ 0.100–0.125). Proposed mechanism: a dissolved tie between an infected
and a susceptible agent often leaves a detour via shared neighbours, while long-range ties still
link groups.
Predictions in adapting runs, for *protective cuts* (a tie between an infected and a susceptible
agent dissolved while an infection is active):
1. P(the susceptible endpoint is infected within 5 rounds after the cut) peaks at α 0.4–0.5.
2. Among those later infections, the share whose infector is a common neighbour of the two
   endpoints (the detour) is highest at moderate α.
3. Descriptive: common neighbours at the time of the cut and distance between the endpoints after
   the cut, by α bin.

## 2. Definitions and criteria, fixed before the M1/M2 results were computed

The brief's definitions (fixed 20 Oct):
- **Early phase:** the first 5 rounds of the active epidemic, i.e. rounds 11–15 (ζ = 10).
- **Protective cut:** a tie between an infected (I) and a susceptible (S) agent dissolved while an infection is active.
- **"Infected within 5 rounds after the cut":** an infection of the S endpoint in rounds r + 1 … r + 5 after a cut in round r. Within a round the model runs disease dynamics before tie decisions.
- **Take-off:** final size > 10 %.

Decisions of 21 Oct 2026 (Claude Science, recorded in `HANDOVER_claude-code.md` before any M1/M2 result was seen):
- **H2 prediction 2, detour: proxies.** `tie-events.csv` records the *number* of common neighbours at a cut, not who they are, and the network itself is not exported. So "the infector is a common neighbour of the two endpoints" cannot be measured directly.
  - **Primary:** `detour_chain_tie_before`. The S endpoint's infector Z was itself infected by the cut's infected endpoint I, and the Z–S tie existed at the cut.
  - **Sensitivity:** `detour_chain`, the I → Z → S chain without the tie condition.
  - The infector of each transmission is attributed at random among the infectee's infected neighbours (separate random stream in the simulator), which adds noise to both proxies.
- **No rerun of M1.**

Implementation choices (from task 3c-prep, stated in `HANDOVER_REPORT.md` on 20 Oct):
- **Runs used:** connected runs only, as in every other analysis.
- **H1 statistics:** early transmissions are pooled within each condition × take-off cell (a ratio estimator). The bootstrap resamples runs within the cell (B = 2000).
- **Mean r.sigma of an early pair:** (infector + infectee) / 2.
- **H2 bins:** α in 0.1 bins × γ bands of width 0.025. Exact binomial CIs per bin, as the brief asks.

Added on 21 Oct, before the results:
- a **run-level bootstrap CI per α bin**, pooled over γ, because cuts cluster within runs;
- for H1 prediction 3, a **bootstrap CI for the difference of differences** (selective − random in runs that take off, minus the same in runs that do not).

**Verdict criteria** (Claude Code, 21 Oct, before the results). "CI" means the 95 % bootstrap CI over runs.
- **H1 (M2, connected runs).**
  - **P1:** selective − random in the share of early transmissions over ties formed during the outbreak is > 0, and its CI excludes 0.
  - **P2:** selective − random in the mean r.sigma of early pairs is < 0, and its CI excludes 0.
  - **P3:** the take-off − no-take-off difference of (selective − random) has the predicted sign (share > 0; r.sigma < 0), and its CI excludes 0. Checked for each statistic.
  - **Verdict:** H1 is *supported* if P1 and P2 hold, and *not supported* if either fails. P3 is reported as a secondary test that qualifies the verdict.
- **H2 (M1, connected runs, pooled over γ unless stated).**
  - **P1:** the α bin with the highest P(infected within 5 rounds | protective cut) is 0.4–0.5, and its run-bootstrap CI lies entirely above the run-bootstrap CIs of the lowest (0–0.1) and the highest populated α bin. The highest bin per γ band is reported too.
  - **P2:** the primary detour share is highest in a *moderate* α bin, defined here as 0.3–0.6 (the brief does not define "moderate"; this is my operationalisation, with 0.4–0.5 at its centre). That bin's run-bootstrap CI must lie above those of the lowest and the highest populated bin. The sensitivity measure is reported the same way but does not decide the verdict.
  - **P3:** descriptive only.
  - **Verdict:** H2 is *supported* if P1 and P2 hold, *partly supported* if only P1 holds, and *not supported* if P1 fails.
- **Checks before analysis (brief: all must pass).**
  - **Check 2:** every run's counts match.
  - **Check 3:** for each batch and condition, the mean final size (Welch t) and the take-off rate (`prop.test`) are not distinguishable from Run A (γ 0.1–0.2) or Run B at N = 240, at p > .05.
  - If a check fails, the analysis stops and the report waits for Leonard.

## 3. Data and checks (21 Oct 2026)

**Data.**
- **Files:** `data/mechanism/m1.tgz` and `m2.tgz`, verified with `sha256sum -c` (both `OK`) and unpacked into `data/mechanism/m1` and `m2` (`split/`, 16 run directories each, plus `batch-info.txt`).
- **Provenance** (`batch-info.txt`): branch `mechanism-output`, commit `a0777de`, `git dirty : 0`; N = 240, 5,000 runs each, 16 shards, `--no-centralities --tie-events`, dynamic epidemic structure.
  - **M1:** γ 0.1–0.2, ω random, α 0–1; ran 20 Oct 17:06–18:35.
  - **M2:** γ 0.1–0.4, ω = 0, α from the config (0–1); ran 20 Oct 18:35–20:01.

| | runs | connected (analysed) | transmissions | protective cuts | tie events dissolve / form |
|---|---|---|---|---|---|
| M1 | 5,000 (2,496 random, 2,504 selective) | 3,961 (20.8 % excluded) | 369,818 | 577,537 | 3,172,279 / 3,149,760 |
| M2 | 5,000 (2,508 random, 2,492 selective) | 4,340 (13.2 % excluded) | 615,155 | 990,307 | 3,341,197 / 3,302,651 |

The exclusion rates match Run A (20.6 %) and Run B (13.3 %).

**Check 1** (flag on vs off, Kolmogorov–Smirnov) was run on the sim machine and is not repeated here; see `MECHANISM_REPORT.md` on branch `mechanism-output` of nidm-simulation-sel.

**Check 2 (logs complete): passes.** In 5,000 / 5,000 runs of each batch:
- dissolve events = `net.dynamic.ties.broken.active.epidemic`;
- form events = `net.dynamic.ties.out.accepted.epidemic`;
- transmissions + 1 = number ever infected.

**Check 3 (outcomes vs Run A / Run B at N = 240): fails the fixed criterion in one of 8 comparisons.** Connected runs; Welch t for the mean final size, `prop.test` for take-off.

| batch vs reference | condition | n (M / ref) | mean final size M / ref (%) | difference [95 % CI] | p | take-off M / ref | p |
|---|---|---|---|---|---|---|---|
| M1 vs Run A, γ 0.1–0.2 | random | 1,973 / 1,283 | 38.58 / 35.74 | +2.84 [0.18, 5.50] | **.036** | 0.581 / 0.557 | .19 |
| M1 vs Run A, γ 0.1–0.2 | selective | 1,988 / 1,273 | 34.07 / 34.90 | −0.84 [−3.39, 1.72] | .52 | 0.558 / 0.557 | .99 |
| M2 vs Run B | random | 2,160 / 4,300 | 56.51 / 56.40 | +0.11 [−2.09, 2.31] | .92 | 0.696 / 0.700 | .75 |
| M2 vs Run B | selective | 2,180 / 4,394 | 57.59 / 57.81 | −0.22 [−2.33, 1.89] | .84 | 0.735 / 0.734 | .95 |

Section 2 fixed "not distinguishable at p > .05" for each of the 8 comparisons, without a correction for multiple tests. One comparison misses it: M1 random, mean final size, +2.8 pp, p = .036. Two things put that in context:
- With 8 independent tests at α = .05, at least one p < .05 occurs by chance with probability about 1 − 0.95⁸ ≈ 0.34.
- With a Holm or Bonferroni correction (.05 / 8 = .00625), all 8 pass.

Take-off, the quantity H1 builds on, agrees in all four comparisons. The analysis stopped here as fixed in section 2, and the decision went to Leonard. H1 and H2 had been computed by the pipeline but not printed or read.

**Check 3, revisited (decision of 21 Oct 2026, task 3c-b, taken on the check alone before H1/H2 were read).** The uncorrected per-test criterion in §2 was too strict for 8 tests. The decision was to apply the Holm correction over the 8 tests and add one adjusted test with a fixed stop rule: stop if any adjusted batch difference has p < .00625, Holm's smallest threshold for 8 tests.

Check 3 with Holm (target `mech_check3`):

| batch vs reference | condition | p mean final size (uncorrected / Holm) | p take-off (uncorrected / Holm) |
|---|---|---|---|
| M1 vs Run A, γ 0.1–0.2 | random | .036 / .29 | .19 / 1 |
| M1 vs Run A, γ 0.1–0.2 | selective | .52 / 1 | .99 / 1 |
| M2 vs Run B | random | .92 / 1 | .75 / 1 |
| M2 vs Run B | selective | .84 / 1 | .95 / 1 |

Adjusted batch difference in final size (percentage points), per condition (target `mech_check3_adjusted`). A linear model on connected runs at N = 240:
- M1 vs Run A (γ 0.1–0.2): final size ~ batch + γ + α + ω;
- M2 vs Run B: final size ~ batch + γ.

| batch vs reference | condition | n (M / ref) | adjusted difference [95 % CI] | p | mean γ ref / M | mean α ref / M | mean ω ref / M |
|---|---|---|---|---|---|---|---|
| M1 vs Run A | random | 1,973 / 1,283 | +2.51 [−0.12, 5.14] | .062 | 0.1493 / 0.1510 | 0.416 / 0.410 | 0.469 / 0.474 |
| M1 vs Run A | selective | 1,988 / 1,273 | −0.86 [−3.36, 1.64] | .50 | 0.1503 / 0.1506 | 0.414 / 0.413 | 0.478 / 0.480 |
| M2 vs Run B | random | 2,160 / 4,300 | +0.25 [−1.80, 2.30] | .81 | 0.2491 / 0.2484 | – | – |
| M2 vs Run B | selective | 2,180 / 4,394 | −0.02 [−1.96, 1.93] | .99 | 0.2499 / 0.2488 | – | – |

No adjusted p is below .00625, and every Holm-corrected p is ≥ .29, so **check 3 passes**. The batches sampled the parameters alike, so the M1 random condition's +2.8 pp is not a difference in parameter mix. After adjustment it is +2.5 pp (p = .062).

## 4. Results: H1 seeding (M2, ω = 0)

M2 reproduces the take-off difference that H1 explains: 73.5 % of connected runs take off under selective and 69.6 % under random contact reduction (Run B: 73.4 % vs 70.0 % at N = 240).

The table shows connected runs, with early transmissions in rounds 11–15 pooled within each cell; 95 % bootstrap CIs over runs (B = 2000) in brackets. "Share" is the share of early transmissions over ties formed during the outbreak; "r.sigma" is the mean risk perception of early infector–infectee pairs.

| subset | condition | runs | early transmissions | share [CI] | r.sigma [CI] |
|---|---|---|---|---|---|
| all runs | random | 2,160 | 107,447 | 0.1769 [0.1727, 0.1811] | 1.2057 [1.2029, 1.2084] |
| all runs | selective | 2,180 | 106,746 | 0.1792 [0.1743, 0.1840] | 1.1897 [1.1860, 1.1933] |
| all runs | **selective − random** | | | **+0.0023 [−0.0042, +0.0084]** | **−0.0160 [−0.0206, −0.0115]** |
| take-off | random | 1,504 | 103,858 | 0.1803 [0.1760, 0.1844] | 1.2062 [1.2035, 1.2090] |
| take-off | selective | 1,602 | 103,740 | 0.1821 [0.1771, 0.1870] | 1.1905 [1.1867, 1.1941] |
| take-off | selective − random | | | +0.0018 [−0.0047, +0.0083] | −0.0157 [−0.0201, −0.0112] |
| no take-off | random | 656 | 3,589 | 0.0794 [0.0701, 0.0890] | 1.1920 [1.1790, 1.2053] |
| no take-off | selective | 578 | 3,006 | 0.0812 [0.0704, 0.0927] | 1.1635 [1.1459, 1.1815] |
| no take-off | selective − random | | | +0.0018 [−0.0123, +0.0157] | −0.0285 [−0.0509, −0.0057] |
| **take-off − no take-off of (selective − random)** | | | | **−0.00000 [−0.0158, +0.0155]** | **+0.0129 [−0.0111, +0.0350]** |

The r.sigma difference (selective − random, all runs) separates by side: infector −0.0183 [−0.0241, −0.0129], infectee −0.0136 [−0.0177, −0.0096]. Infectors are attributed at random among the infectee's infected neighbours.

- **P1: does not hold.** Early transmissions run over outbreak-formed ties in 17.9 % of cases under selective reduction and 17.7 % under random. The difference, +0.2 pp, has a CI that includes 0. In both conditions most early transmission runs over ties that existed before the outbreak.
- **P2: holds.** Early infector–infectee pairs have lower risk perception under selective reduction. The difference is −0.016 in r.sigma, about 1.3 % of the mean, and its CI excludes 0. It holds for infectors and infectees separately.
- **P3: does not hold, for either statistic.** The share difference is the same in runs that take off and runs that do not. The r.sigma difference is, if anything, smaller in runs that take off (−0.016 vs −0.029; difference +0.013, CI includes 0), the opposite of the predicted sign.

## 5. Results: H2 path redundancy (M1)

The table shows connected runs (3,961) and 552,514 protective cuts, pooled over γ. Two CIs are given:
- **binomial:** exact binomial, as the brief asks; it treats cuts as independent;
- **run boot.:** a run-level bootstrap (B = 2000). Cuts cluster within runs, so this is the CI to read.

The detour shares are among the S endpoints infected within the window. Both are proxies (§2): **primary** `detour_chain_tie_before`, **sensitivity** `detour_chain`.

| α bin | runs | cuts | P(infected ≤ 5 rounds) | binomial CI | run-boot. CI | detour, primary [run boot.] | detour, sensitivity [run boot.] | common neighbours, mean | disconnected after cut | median distance after cut |
|---|---|---|---|---|---|---|---|---|---|---|
| 0–0.1 | 483 | 77,137 | 0.329 | [0.326, 0.332] | [0.297, 0.362] | 0.024 [0.022, 0.027] | 0.028 [0.025, 0.031] | 0.20 | 0.14 % | 3 |
| 0.1–0.2 | 486 | 83,073 | 0.403 | [0.399, 0.406] | [0.372, 0.433] | 0.048 [0.045, 0.051] | 0.054 [0.050, 0.057] | 0.54 | 0.13 % | 3 |
| 0.2–0.3 | 505 | 86,754 | 0.484 | [0.480, 0.487] | [0.456, 0.510] | 0.075 [0.071, 0.078] | 0.083 [0.079, 0.087] | 1.00 | 0.13 % | 2 |
| 0.3–0.4 | 518 | 95,259 | 0.553 | [0.550, 0.557] | [0.530, 0.577] | 0.099 [0.096, 0.103] | 0.111 [0.107, 0.115] | 1.49 | 0.14 % | 2 |
| **0.4–0.5** | 510 | 88,455 | **0.568** | [0.565, 0.572] | [0.545, 0.592] | 0.125 [0.122, 0.129] | 0.140 [0.136, 0.144] | 1.92 | 0.13 % | 2 |
| **0.5–0.6** | 462 | 59,840 | **0.571** | [0.567, 0.575] | [0.547, 0.593] | 0.152 [0.148, 0.157] | 0.169 [0.165, 0.174] | 2.29 | 0.25 % | 2 |
| 0.6–0.7 | 361 | 31,538 | 0.518 | [0.512, 0.523] | [0.492, 0.543] | 0.190 [0.184, 0.198] | 0.207 [0.200, 0.215] | 2.51 | 0.59 % | 2 |
| 0.7–0.8 | 264 | 19,015 | 0.439 | [0.432, 0.446] | [0.416, 0.462] | 0.236 [0.226, 0.247] | 0.252 [0.242, 0.264] | 2.57 | 0.88 % | 2 |
| 0.8–0.9 | 360 | 11,419 | 0.383 | [0.374, 0.392] | [0.355, 0.410] | 0.247 [0.231, 0.262] | 0.258 [0.243, 0.273] | 2.35 | 2.23 % | 2 |
| 0.9–1 | 3 | 24 | 0.208 | [0.071, 0.422] | [0.000, 1.000] | 0.000 [–] | 0.000 [–] | 2.04 | 4.17 % | 2 |

The α 0.9–1 bin rests on 3 runs: almost every network at α > 0.9 is disconnected and excluded. The brief sets no minimum bin size, so the bin is kept but carries no information.

The highest P(infected ≤ 5 rounds) per γ band (`mech_h2$by_alpha_gamma`, 0.025-wide bands):

| γ band | highest bin | value |
|---|---|---|
| 0.100–0.125 | α 0.4–0.5 | 0.483 |
| 0.125–0.150 | α 0.3–0.4 | 0.555 |
| 0.150–0.175 | α 0.4–0.5 | 0.599 |
| 0.175–0.200 | α 0.5–0.6 | 0.648 |

Distances after a cut are not capped (maximum 51); the full distribution by α bin is in `mech_h2$distance_after_by_alpha`.

- **P1: not met as fixed.** P(the cut's susceptible endpoint is infected within 5 rounds) rises from 0.33 at α < 0.1 to a broad maximum at α 0.4–0.6 and falls to 0.38 at α 0.8–0.9. This is the same rise-and-fall as outbreak size (Figure 9). But the highest bin is 0.5–0.6 (0.571), not 0.4–0.5 (0.568). The two differ by 0.002, with run-bootstrap CIs that overlap almost completely. Per γ band the maximum lies at α 0.3–0.6.

  The second half of the criterion (above the CI of the highest *populated* bin) cannot be met by any bin, because the α 0.9–1 bin holds 3 runs and its bootstrap CI is [0, 1]. That is a flaw in my criterion, recorded here, not changed. Against α 0.8–0.9, the last bin with substantial data, the 0.4–0.5 bin's CI [0.545, 0.592] lies well above [0.355, 0.410]. Against α 0–0.1 it lies above [0.297, 0.362]. The verdict does not depend on this point: P1 already fails on the location of the maximum.
- **P2: does not hold.** The primary detour share rises monotonically with α: 0.024 at α < 0.1, 0.125 at α 0.4–0.5, 0.247 at α 0.8–0.9. It is highest at strong clustering, not at moderate α, and the sensitivity proxy behaves the same.
- **P3 (descriptive).** Common neighbours of the two endpoints at the cut rise with α, from 0.2 to about 2.5 and then level off. The median distance between the endpoints after the cut is 3 at α < 0.2 and 2 above, so a cut rarely lengthens the path by more than one step. A cut disconnects the endpoints in 0.13 % of cases at low α and 2.2 % at α 0.8–0.9.

## 6. Verdicts

**H1 seeding: not supported.**
- **What the data show:** at ω = 0, selective contact reduction raises take-off (73.5 % vs 69.6 %). But the early transmissions do not run more often over ties formed during the outbreak: 17.9 % vs 17.7 %, a difference of +0.2 pp [−0.4, +0.8].
- **What does hold:** early infector–infectee pairs have slightly lower risk perception under selective reduction (−0.016 in r.sigma, CI excludes 0).
- **What fails:** neither difference is larger in runs that take off. The r.sigma difference is, if anything, smaller there.
- **Conclusion:** the proposed mechanism, low-risk-perception agents becoming each other's neighbours during the outbreak so that early transmission runs through those new ties, is not what distinguishes the conditions at the tie level. The higher take-off under selective reduction is not explained by this test. By the criteria in §2 (P1 and P2 both required), H1 is not supported.

**H2 path redundancy: not supported.**
- **What the data show:** after a protective cut, the susceptible endpoint is infected within 5 rounds most often at moderate clustering. The probability peaks broadly at α 0.4–0.6 (0.57, against 0.33 at α < 0.1 and 0.38 at α 0.8–0.9), matching the shape of outbreak size.
- **Near-miss on P1:** the highest bin is 0.5–0.6, not the predicted 0.4–0.5, by 0.002, which is well within the CIs. By the fixed criterion P1 is not met.
- **What fails clearly:** the detour proxy does not peak at moderate α. The share of those infections that run through an I → Z → S chain rises steadily with clustering, to about 25 % at α 0.8–0.9, where re-infection after a cut is less likely, not more.
- **Conclusion:** cuts are least effective at moderate clustering, but, as far as the proxy can tell, not because detours via shared neighbours are most common there. By the criteria in §2, H2 is not supported. If P1's near-miss were counted as met, the verdict would be "partly supported", since P2 fails either way.
- **Caveat:** both detour measures are proxies (§2). The output records how many common neighbours the endpoints have, not who they are, and infectors are attributed at random among infected neighbours.

## 7. Figures and targets

Both figures were polished on 21 Oct (task 3c-fig); the results and verdicts are unchanged. Both are 1800 × 1000 px, the size of Figure 9 (`p3_b51_alpha_bins_by_gamma.png`).
- `plots/print/mech_h1_seeding.png` (target `plot_mech_h1`): the share of early transmissions over ties formed during the outbreak, and the mean risk perception r.sigma of early infector–infectee pairs. Shown by condition (fixed condition colours) for all runs, runs that take off and runs that don't, with 95 % bootstrap CIs over runs.
- `plots/print/mech_h2_protective_cuts.png` (target `plot_mech_h2`): P(susceptible endpoint infected within 5 rounds | protective cut) by α bin and γ band.
  - **Same layout as Figure 9:** drawn with the same function (`plot_alpha_bins_by_gamma()`), so the γ colours, the α axis (points at each cell's mean α) and the shaded exclusion region match.
  - **CIs:** run-level 95 % bootstrap CIs per α bin × γ band (`mech_h2$by_alpha_gamma_boot`, B = 2000).
  - **Omitted:** α bins with fewer than 30 connected runs, i.e. α 0.9–1 with 3 runs; the figure's note says so.
- Targets: `mech_m1`, `mech_m2`, `mech_check2_m1`, `mech_check2_m2`, `mech_check3`, `mech_check3_adjusted`, `mech_h1`, `mech_h2`.
