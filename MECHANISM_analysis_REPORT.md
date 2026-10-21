STATUS: stopped at the checks (waiting for Leonard). Check 2 passes. Check 3 fails the criterion fixed in section 2 in one of 8 comparisons (p = .036). H1 and H2 have been computed by the pipeline but **not looked at**; no verdicts yet.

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

Take-off, the quantity H1 builds on, agrees in all four comparisons. The analysis stops here as fixed in section 2; the decision is in `HANDOVER_REPORT.md`. H1 and H2 have been computed by the pipeline (`mech_h1`, `mech_h2` and the two figures), but their results have not been printed or read.
