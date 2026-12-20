# 4C.4e.1 · Observation and scoring audit

**All 132 saved assignments reproduced the archived IoUs within 1e−10.** Changing the objective affected 51 spatial and 51 angular scores, with maximum absolute changes .0141 and .0154. Neither measure reversed a within-case method comparison or changed the winners. No propagation was rerun.

## Correspondence

For each true piece and predicted component, calculate sampled intersection and union by summing physical cell volumes. Maximize the sum of spatial IoU times analytic true piece volume V, then divide by total V. Use the same pairs and unions for the angular score, restricting the intersection to cells within .10° of the correct signature. Thus angular ≤ spatial term by term. Unmatched and unsampled pieces score zero, including their weights. Zero total weight is undefined. Count extra predictions separately. Background spill increases the matched union. Ties use first spatial occurrence.

[Historical B](sudoku-benchmarks.md) optimized the sum of count IoUs for its unweighted piece mean. It separately maximized unweighted sums of physical IoUs and angular IoUs before volume averaging. In the 90/10 example the component has 20 correct A and 10 incorrect B samples. Spatial IoUs .20 and .3333 favor B, giving mean .1667 and post-weighted .0333. The independent angular optimum selects A and scores .18. The corrected objective chooses A (18 versus 3.333), giving .18 on both measures. The historical runner and historical_* columns preserve the old definitions.

| Empirical 4×4 hybrid 6σ | Old spatial | Revised spatial | Shared angular |
|---|---:|---:|---:|
| Cylinder | .176 | .176 | .176 |
| Full | .224 | .231 | .216 |
| Inclined staggered | .319 | .330 | .268 |
| 8 µm spheres | .185 | .185 | .185 |
| Slab | .526 | .526 | .526 |

## Integrated intensity and missingness

[Diagnostic figure](../../results/synthetic/4c4e1-v1/evidence.png) · [All cohorts](../../results/synthetic/4c4e1-v1/cohorts.csv) · [Strata](../../results/synthetic/4c4e1-v1/strata.csv) · [Detection](../../results/synthetic/4c4e1-v1/detection.csv)

All 22 grid/noise combinations use **every ray**. Signed integrals use eligible 6σ centers and exclusive .45° apertures, omitting equidistant cells. Reproduced the archived subsamples exactly. Lower support requires unique domain overlap both ways, including ineligible domains as in B. Truth enters only in scoring by nearest eligible observation within .10°, closest per ray and parent. A requires positive measurements and identical lower-domain association across four estimators. B keeps every high match. C includes every contributing parent above 1e−8 µm. Pairs are all unordered same-ray pairs in each cohort. Errors use measured minus true length (44.14445 counts/µm), fractional errors and natural log estimated/true ratios. Missing estimates stay missing. Spreads are empirical, conditional on detection.

| Empirical slab | A | B | C |
|---|---:|---:|---:|
| Parent sites / pairs | 2218 / 712 | 2220 / 712 | 2288 / 780 |
| Extended / fallback | 2218 / 0 | 2220 / 0 | 2220 / 0 |
| Undefined ratios, high discovery | 0 | 0 | 68 |
| Missing 3σ measurements / undefined ratios | 0 / 0 | 2 / 0 | 53 / 51 |

On the 712 shared pairs mean absolute log error was .2067 (6/6), .0749 (3/3 and 6/3), **.0183 signed** (P10–90 −.0204 to .0288). 3/3 alone recovered 729 pairs at .0861. At 6σ, 23 maxima failed eligibility, none remained unmatched. At 3σ, 2275 failed and one eligible remained unmatched. Across all matched high observations no mergers, splits, fallback or nonpositive signed sums occurred. Five lower extensions were ineligible. A unique domain can change angular match. Retain the original, extension and flags.

| Empirical staggered, cohort B | Sites / all | 6/6 MAE | 6/3 MAE | Signed MAE | Signed P10–90 µm |
|---|---:|---:|---:|---:|---:|
| 4×4 | 8558 / 10516 | 3.34 | 1.52 | .35 | −.62 to .37 |
| 1×1 | 92098 / 157109 | 11.85 | 5.36 | 1.19 | −1.65 to 2.01 |
| 4×4 below 5 µm | 209 / 2080 | 3.19 | 1.48 | .31 | −.43 to .59 |
| 4×4 terminating | 182 / 1388 | 3.22 | 1.48 | .38 | −.55 to .48 |
| 1×1 terminating | 14 / 5566 | 8.92 | 3.91 | 3.35 | .58 to 6.93 |

Native 6σ missed all 21,934 short contributions. Of its B matches, 101 failed common association and 89 had no 3σ match. Below .4° separation, signed median bias reached +13% (60 coarse) and +25% (929 native). Use signed estimates for isolated, resolved profiles as a sensitivity check. Retain unique lower integration with uncertainty, guard close peaks and avoid universal correction.

Stratum indices start at zero, cut points inclusive on the right-hand bin. Length cuts are 5/15/30 µm, noiseless apex 10/30/60 counts, SNR 3/6/12/25, strongest competitor/self .25/1/4, nearest separation .4/.7/1°/infinity. Also separate contributor counts, isolated and multiple, and ends (lost face neighbor inside the field). Alpha proximity means some sampled β on that ray within 2 µm of an α intercept. Exterior means within 5 µm of a directional silhouette edge. Both are ray proxies.

## Seed evidence

[Seed census](../../results/synthetic/4c4e1-v1/seeds.csv) uses β-bearing center rays. Historical seeds require envelope span ≤ positive first quartile, one run of ≥2 cells, one eligible peak and an accepted link. The constant slab selects all 1508 spans (94.64 µm along ray), yielding 796 seeds including 68 mixed rays. Its image edges are crops. A short envelope and short total β are separately tested at ≤20 µm. The cylinder edges use the actual silhouette at fixed companion coordinate, v = H cos β − D sin β, hence high v is top/front. Bands can overlap.

In coarse empirical staggered plates all 250 seeds matched the dominant angle across six signatures, yet 53 hid other contributors. Left, right, top/front and bottom/back had 36, 24, 82 and 72 seeds with 13, 3, 9 and 5 mixed. Of 157 interior rays shortened by α to ≤20 µm, 131 looked single, 61 of those were mixed. Requiring one substantial run and linkage left 63, still 26 mixed. At ≤5 µm total β, median strongest SNR was 5.34 and 87/109 lacked eligible peaks. At 10–20 µm it was 24.69 with zero misses but 109/274 apparently single rays were mixed. Clean versus noisy seed counts were 242 versus 250 (coarse 6σ), 3007 versus 3170 (native 3σ). Use physical path, interval structure, directional provenance and visibility separately as provisional evidence.

[Revised manifest](../../results/synthetic/4c4e1-v1/suite.json) marks the mirror as a depth ambiguity control and weak as an exact central crop. Signed observations agree exactly for both noise conditions. The earlier manifests, morphology reserves and unused 462502 draw are preserved.

## Replay

Use the [development environment](../DEVELOPMENT.md), Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0, darling-pypi 2.0.0. Use fresh names. The audit verifies the B digest and saves signed values and association flags by high catalog ID. All 118 practical tests passed.

```powershell
$py = '.\.venv-darling\Scripts\python.exe'
& $py -I -B experiments/observation_audit.py 4c4e1-v1
& $py -I -B experiments/review_observation_audit.py 4c4e1-v1
& $py -B -m unittest discover -s tests
```
