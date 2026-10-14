# Phase 3 — independent verification (Claude Science, 14 Oct 2026)

Computed directly from `SelSWIDM-analysis/data/phase3/` in Python (pandas/statsmodels), independently of the R pipeline
Claude Code is running, as a second implementation to compare against the `*_p3` targets. Specifications mirror
`R/03_specification.R`: quasi-binomial (dispersion from Pearson χ²), centred predictors, α as a centred natural cubic
regression spline with 4 df.

## 1. Data and integrity
- 80 run directories (5 chunks × 16 shards), 10,000 outbreaks per N, 60,000 total; every config `nb.ep.structure=both`, γ ∈ [0.1, 0.2], ω random, φ = 16/(N−1).
- Provenance: all chunks from commit `8d23c5c`, `git dirty: 0`, Java 1.8.0_504, 16 shards, 2,000 reps/N/chunk. Chunks 1–3 ran 9–11 Oct, chunks 4–5 ran 12–13 Oct after a ~29 h pause; no partial chunk.
- Simulation counts in round and simulation summaries match in all 80 directories; every simulation runs static → dynamic.
- Frozen arm: assortativity and clustering exactly constant during every static active stretch; ties broken/formed during the static epidemic are 0 in every run.
- Exclusion: 12,635 of 60,000 removed (21.1 %; random 21.3 %, selective 20.8 %), leaving 47,365.
- `data/phase3/split/.arm` is absent although the driver was described as writing it; the readers do not need it.

## 2. Placebo — frozen arm does not depend on s
b(s) on `net.static.pct.rec` = -0.0059 (SE 0.0472, p = 0.90); Mann–Whitney on static size by condition p = 0.37. Passes.

## 3. Paired comparison (same index case; reacting arm starts after one tie-revision round)
The reacting arm does not start on exactly the frozen network: in the round in which the frozen outbreak ends, agents
revise ties once with no infection present (`Simulation.java:296-302`). Measured on one shard per N and chunk
(31,113 kept runs): the starting network changed in 86 % of runs; mean |Δ| degree 0.033 (random) vs 0.033 (selective),
clustering 0.0045 vs 0.0046, assortativity 0.0048 vs 0.0049 (Mann–Whitney p = .81, .59, .32). Small and independent of s,
consistent with Claude Code's full-data figures (88 %; 0.029, 0.0044, 0.0043).
| | random | selective |
|---|---|---|
| n | 23587 | 23778 |
| frozen arm, mean / median % | 95.405 / 99.75 | 95.402 / 99.75 |
| reacting arm, mean / median % | 37.434 / 21.562 | 36.305 / 21.042 |
| Δ = reacting − frozen, mean / median pp | -57.971 / -70.312 | -59.098 / -71.25 |
| share Δ < 0 / = 0 / > 0 | 0.898 / 0.064 / 0.038 | 0.914 / 0.053 / 0.033 |
| take-off (> 10 %), frozen / reacting | 0.983 / 0.585 | 0.983 / 0.581 |

Wilcoxon signed-rank on Δ within each condition: p < 1e-300. Δ, selective vs random (Mann–Whitney): p = 0.0043.
At γ 0.1–0.2 almost every outbreak in a frozen network takes off (98 %) and infects ~95 %; adaptation itself removes ~58 pp; choosing whom to cut adds ~1.1 pp.

## 4. Table 3 Model 2 specification on the reacting arm
b(s) = -0.093 (SE 0.013); s×ω = -0.314 (0.047); s×α = -0.378 (0.057); s×N = -0.0006 (0.0001); d×N = -0.0037; pseudo-R² = 0.583. All three s interactions of the main design reappear with the same sign (γ-involving coefficients are not comparable in magnitude: γ spans 0.1 units).

## 5. ω gradient (within-band s effect)
| band      |     n |   b_dyn |   se_dyn |   p_dyn |   b_runA_sameband |   se_runA_sameband |   b_delta_pp |   se_delta |   p_delta |   b_takeoff |   se_to |   b_size_to |   se_sz |
|:----------|------:|--------:|---------:|--------:|------------------:|-------------------:|-------------:|-----------:|----------:|------------:|--------:|------------:|--------:|
| <0.05     |  2455 |  -0.085 |    0.063 |   0.18  |             0.154 |              0.108 |       -0.682 |      1.109 |     0.539 |       0.233 |   0.111 |      -0.134 |   0.06  |
| 0.05-0.15 |  5232 |   0.089 |    0.044 |   0.044 |             0.214 |              0.076 |        1.462 |      0.763 |     0.055 |       0.305 |   0.072 |      -0.072 |   0.039 |
| 0.15-0.35 | 10335 |   0.026 |    0.03  |   0.392 |            -0.033 |              0.05  |        0.67  |      0.518 |     0.196 |       0.142 |   0.051 |      -0.019 |   0.026 |
| 0.35-0.65 | 14172 |  -0.145 |    0.024 |   0     |            -0.236 |              0.043 |       -2.456 |      0.443 |     0     |      -0.144 |   0.042 |      -0.115 |   0.02  |
| 0.65-0.85 |  8760 |  -0.19  |    0.029 |   0     |            -0.257 |              0.052 |       -3.152 |      0.588 |     0     |      -0.162 |   0.052 |      -0.163 |   0.027 |
| >=0.85    |  6411 |  -0.129 |    0.035 |   0     |            -0.131 |              0.059 |       -1.266 |      0.725 |     0.081 |      -0.134 |   0.06  |      -0.128 |   0.034 |

`b_runA_sameband`: Run A restricted to γ 0.1–0.2 (15,626 runs), same specification. `b_delta_pp`: OLS on Δ in percentage points (negative = selective reduces the outbreak more relative to its own frozen counterfactual). Pooled reacting-arm b(s) = -0.082 (SE 0.013); Run A same band −0.116 (SE 0.023).

From ω ≥ 0.35 the protective effect on final size replicates in every band (p ≤ .001). On Δ it is significant in the two middle bands (0.35–0.65 and 0.65–0.85, p < .001) and in the same direction but not significant at ω ≥ 0.85 (−1.27 pp, SE 0.73, p = .08). For weak diseases the harmful end is weaker than in Run A over the full γ range: take-off is still raised at ω < 0.35 (logit b 0.14–0.31, p ≤ .04), while size given take-off is lower only in the lowest band (−0.134, p = .025; −0.072, p = .07 and −0.019, p = .46 in the next two), so the net effect is ≈ 0 at ω < 0.05 and small at 0.05–0.15. This matches the ω = 0 design's s × γ interaction (harm negligible at γ = 0.10). Phase 3 and Run A same-band estimates in the two lowest bands differ by z ≈ 1.9 and 1.4.

## 6. α × γ in both arms — the key new result
Frozen arm, adjusted outbreak size %:

| ab            |   0.100-0.125 |   0.125-0.150 |   0.150-0.175 |   0.175-0.200 |
|:--------------|--------------:|--------------:|--------------:|--------------:|
| (-0.001, 0.1] |          98   |          99.4 |          99.8 |          99.9 |
| (0.1, 0.2]    |          98.1 |          99.4 |          99.8 |          99.9 |
| (0.2, 0.3]    |          97.8 |          99.5 |          99.7 |          99.9 |
| (0.3, 0.4]    |          97.2 |          99.1 |          99.6 |         100   |
| (0.4, 0.5]    |          95.2 |          98.6 |          99.5 |          99.8 |
| (0.5, 0.6]    |          89.4 |          96.2 |          98.3 |          99.2 |
| (0.6, 0.7]    |          81.3 |          91   |          95.1 |          97.3 |
| (0.7, 0.8]    |          77.2 |          87.3 |          92.4 |          95.4 |
| (0.8, 0.9]    |          69.8 |          83.4 |          91.8 |          94.7 |

Reacting arm:

| ab            |   0.100-0.125 |   0.125-0.150 |   0.150-0.175 |   0.175-0.200 |
|:--------------|--------------:|--------------:|--------------:|--------------:|
| (-0.001, 0.1] |          16.3 |          19   |          21.9 |          26.3 |
| (0.1, 0.2]    |          20.2 |          24.1 |          30.6 |          34   |
| (0.2, 0.3]    |          26.6 |          31.5 |          36.5 |          42.5 |
| (0.3, 0.4]    |          33   |          39.4 |          48.1 |          50.6 |
| (0.4, 0.5]    |          35.5 |          43.3 |          51.4 |          57.9 |
| (0.5, 0.6]    |          27.8 |          38.2 |          47.3 |          56.1 |
| (0.6, 0.7]    |          18.5 |          26.4 |          31.3 |          39.1 |
| (0.7, 0.8]    |          13.2 |          18.6 |          23.1 |          28.4 |
| (0.8, 0.9]    |           6.3 |           7.6 |          10.2 |          10.8 |

- Frozen network: flat near the ceiling at low α (the four bins up to α 0.4 span 1.0 pp at γ 0.100–0.125 — 98.0, 98.1, 97.8, 97.2 — and at most 0.4 pp at higher γ), then falling with α; no peak at moderate α. At γ ≥ 0.175 it stays within 0.2 pp of 100 % up to α 0.5. The ceiling means a structural rise could not show at low α here; what the frozen arm rules out is a peak at α 0.4–0.5 for the reacting curve to inherit.
- The α 0.4–0.5 peak appears only in the reacting arm, in both conditions (random 17.3 → 42.0 → 7.3 %, selective 17.8 → 36.5 → 6.5 % at γ 0.10–0.15), so it is not a by-product of selective sorting.
- Reacting/frozen ratio at γ 0.100–0.125: 0.17 (α < 0.1), 0.37 (α 0.4–0.5), 0.09 (α 0.8–0.9): adaptation is least effective at moderate clustering.
- The reacting arm reproduces Run A's binned curve (γ 0.10–0.15: 17.6 / 39.2 / 6.9 % vs 17.0 / 37.6 / 7.0 %).

Manuscript consequence: §6.4.3 ("a property of network cohesion itself rather than a by-product of behavioral sorting") and the Discussion's percolation hypothesis treat the peak as structural. In the frozen network it is absent; it arises from the interaction of clustering with the adaptive tie dynamics that all agents perform.

## 7. C1 in the reacting arm
End-of-outbreak homophily: selective M = 0.77, Mdn = 0.903; random M = 0.628, Mdn = 0.741; Welch t (Fisher z) = 54.3, d(z) = 0.50 (main design 0.81 vs 0.62, d = 0.66).
