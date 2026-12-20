# Stage 4C.4c · Correcting PCT edge scores

The sparse graph penalized a voxel for touching multiple cores of the same phase. Correcting that behavior changed 69,956 S05 voxel classifications at threshold 0.50, almost all near a candidate α–β interface. Net candidate β volume changed by −0.32%. Fixed-seed propagation was nearly unchanged. Reselecting seeds could change reach substantially. P05 remained unresolved.

[Section 45 and interface detail](../../results/s05-4c4c-v3/review-v2/section45.png) · [Inclined ray](../../results/s05-4c4c-v3/review-v2/inclined-ray.png) · [Minimal example and sensitivity curves](../../results/s05-4c4c-v3/review-v2/propagation.png) · [Reproduction](../../experiments/README.md#stage-4c4c)

## Defect and verification

Each uncertain voxel can have several face neighbors of a phase. Those edges share one virtual source per phase. SciPy's coordinate-to-CSR constructor summed repeated source-to-voxel weights. With grayscale step 1 and width 1.375, one neighboring core gives distance 1.529. Adding an identical neighbor previously gave 3.058. With steps 1 and 2, the old path cost was 4.645. The corrected cost is 1.529 in all three examples, for either phase.

The source-to-voxel edge now has cost minᵢ[1 + (ΔIᵢ/1.375)²] over adjacent cores of that phase. Ordinary uncertain-to-uncertain edges retain their original weights. C-contiguous padding aligns the strides with C-order voxel indices. Transposed inputs had exposed an indexing error in the original implementation. Core ranges, validity, face adjacency, saturation at 12, logistic transform, suppression near 17.25 and inaccessible-voxel behavior are unchanged.

The independent heap search starts from every physical core voxel at zero distance. It checks single, identical, cheaper and more expensive alternatives for both phases, competition, boundaries, exclusions, saturation, 60 randomized arrays and their transposed and reflected equivalents. Score agreement tolerance was 8×10⁻⁸ absolute. The original suite passed 86 tests, and the corrected suite passed 89.

## Baseline and measurement units

Replayed the exact 4C.4a scorer from the tagged checkpoint. The source digest matched the archived manifest. The Stage 4C ray and 4B section manifests identified the same tomo3 and model C registration, including the empirical corrections. The audit read the saved 4×4 TF57 scan 8.1 projection, DARLING eligibility and links on S05 rows 88–112 and the saved PCT section 45. Geometry and angular inputs were reused.

The archived edge scores agreed with the original-code replay within 2.42×10⁻⁷, and soft scores agreed within 1.62×10⁻⁷. The audit used archived scores for exact downstream replay. Original binary, soft, edge and blend bin scores reproduced exactly. Both reselected assignment methods reproduced the saved candidates, costs and assignments exactly. The fixed-source direct runs reproduced the original candidate sets at all archived levels. Population-first fixed-source results extend the earlier audit. The soft control uses the archived scores in both versions.

S05 has 9,349,766 unique native PCT voxel centers at 0.65 µm isotropic pitch. Section 45 has 100,701 resampled positions with registered steps of 0.440 µm across columns and 1.366 µm along depth rows, and area 0.602 µm² per sample. Section distances use the norms of the two registered axes. Area uses their cross product. The distance-to-feature proxies on that section use the two axis pitches. Ray interval lengths integrate model C center ray arc length between native depth-bin edges, accounting for the fractional-layer knots and native crop. They are lengths of bin runs, with the interpretation bounded by the finite detector footprint and sampled crop.

## Phase scores and morphology

A score change exceeds 3×10⁻⁷ in magnitude. Threshold comparisons use the full saved precision. The median over all samples is zero. The median among changed edge scores is 0.074 on section 45 and 0.050 in S05. The equal-weight blend changes by half the edge difference. Neither score is a calibrated phase probability. The candidate contrast range is (17.25, 52.75].

| Edge score | Section 45 | S05 |
|---|---:|---:|
| Changed, all positions | 10,184 (10.1%) | 618,610 (6.6%) |
| Changed, candidate contrast range | 22.4% | 26.1% |
| Increases / decreases | 4,943 / 5,241 | 273,110 / 345,500 |
| Mean signed change | +0.000624 | −0.000448 |
| Mean absolute change | 0.01470 | 0.00689 |
| 90th / 95th / 99th percentile absolute change | 0.00056 / 0.0754 / 0.408 | <0.00001 / 0.0117 / 0.220 |
| Maximum absolute change | 0.996 | 0.996 |

The defect is mathematically symmetric between the two sources. Its effect is asymmetric in this specimen. In S05 the mean change just below 42 (41.5–42) was +0.0149 and just above (42–42.5) was −0.0251. Across the wider candidate contrast range the mean was −0.00177. The original score therefore had a small net β bias in S05, even though local effects were large. This describes the numerical change and does not establish which phase is physically present.

At threshold 0.50, 69,843 of 69,956 S05 flips lie within 2 µm of a hard-band α–β face transition. Within 3 µm of boundary-connected exterior-band samples there were 769 flips. That surface proxy can miss surfaces separated from exterior by a strong artifact band. The local thin-β proxy had 5,183 flips among 118,437 positions and gained 2,731 candidates net. It uses a small local distance to the hard-mask boundary and includes isolated islands, so these counts do not establish changes in particular fingers. The section detail shows both trimmed and filled regions along lamellae. PCT artifacts, partial volume, sampling and true phase boundaries still contribute to the observed contrast.

The radial audit uses in-band slice centroids and slices with at least 80% of peak sampled in-band area. At 0.50, the edge method moved from 382,239 to 383,627 candidates at radii 40–60 µm and from 140,973 to 137,712 at 60–80 µm. The [score distributions](../../results/s05-4c4c-v3/scores.csv), [threshold and radial counts](../../results/s05-4c4c-v3/classifications.csv) and [components](../../results/s05-4c4c-v3/components.csv) include all models, thresholds and strata. Strata may overlap.

| Threshold 0.50 | Original edge | Corrected edge | Original blend | Corrected blend |
|---|---:|---:|---:|---:|
| Section 45 candidate area, µm² | 12,436 | 12,497 | 12,456 | 12,500 |
| Section 45 classification changes, gained / lost | — | 855 / 753 | — | 588 / 515 |
| S05 candidate voxels | 1,055,364 | 1,051,980 | 1,053,722 | 1,052,221 |
| S05 classification changes, gained / lost | — | 33,286 / 36,670 | — | 20,272 / 21,773 |
| S05 candidate volume, µm³ | 289,829 | 288,900 | 289,378 | 288,966 |
| S05 face-connected components | 4,170 | 3,986 | 4,245 | 4,061 |
| S05 binned candidate runs, reselected | 7,938 | 7,877 | 7,941 | 7,906 |
| Summed run length across rays, µm | 92,245 | 91,910 | 91,979 | 91,828 |

The original and corrected edge models both have 165 section components. Section area and volume use the unbinned scores. The control binary model has 1,079,170 S05 voxels (296,367 µm³) and 8,155 binned runs at median 7.97 µm. For both edge versions, run length P10 / median / P90 remain 2.66 / 7.97 / 23.90 µm. Pixel (134, 89) illustrates a reduction from seven runs to four as some interruptions close and some isolated bins drop below 0.50. The [interval table](../../results/s05-4c4c-v3/intervals.csv) includes lengths for the eligible-ray subset and both seed policies.

## Propagation

Fixed seeds keep the original nine eligible identities as possible sources and intersect their source rays with the old support, as in 4C.4a. A source becomes inactive if no bin survives. Reselection applies the original one-peak, one-interval and short-path criteria to each material mask. Both assignment algorithms preserve all reachable candidates.

| Direct reach across thresholds | .30 | .40 | .50 | .60 | .70 |
|---|---:|---:|---:|---:|---:|
| Soft, fixed | 161 | 156 | 145 | 137 | 76 |
| Original edge, fixed | 161 | 153 | 146 | 143 | 130 |
| Corrected edge, fixed | 160 | 153 | 147 | 142 | 129 |
| Corrected blend, fixed | 161 | 154 | 145 | 141 | 128 |
| Soft, reselected | 102 | 156 | 145 | 38 | 38 |
| Original edge, reselected | 102 | 153 | 146 | 143 | 37 |
| Corrected edge, reselected | 160 | 153 | 147 | 97 | 37 |
| Corrected blend, reselected | 102 | 154 | 145 | 95 | 37 |

The binary control reaches 150 observations with either policy. With fixed sources, both corrections change reach by at most one observation at any threshold. At .60 the edge correction changes fixed reach by −1 and reselected reach by −46, with one fewer eligible seed and one fewer distinct seeded population. The difference of the changes is −45. At .30 fixed reach changes by −1 while reselected reach changes by +58, with an additional seed and seeded population. Seed placement and the support criteria explain these changes more directly than connectivity alone. The fixed-source edge and blend curves remain flatter than soft. Under reselection the corrected edge spans 37–160, comparable to soft at 38–156. This limits any general claim of lower threshold sensitivity.

| Direct, reselected at .50 | Original edge | Corrected edge |
|---|---:|---:|
| Seed pixels / populations | 9 / 4 | 9 / 4 |
| Reached observations / pixels | 146 / 114 | 147 / 114 |
| Depth bins with single / competing / no parent | 394 / 86 / 34,261 | 387 / 87 / 34,141 |
| Single reachable voxel candidates | 10,870 | 10,712 |
| Competing voxel candidates | 2,339 | 2,383 |
| Unresolved voxel candidates, full region | 1,042,155 | 1,038,885 |

The corrected single / competing / unresolved fractions are 1.018% / 0.227% / 98.755% of all 1,051,980 native candidates. Among 1,048,246 candidates on eligible diffraction rays, they are 1.022% / 0.227% / 98.751%. To count, first classify each unique native voxel at the chosen threshold, then associate it with its one archived bin. A voxel in a rejected bin stays unresolved. A third denominator in the [propagation table](../../results/s05-4c4c-v3/propagation.csv) counts only candidates in passing bins, with all seed, population, pixel and assignment metrics for both methods and policies. A single reachable parent is a conditional hypothesis. Neither coverage nor connectivity checks validate its depth or the phase score.

## Conclusions and next review

Carry the historical binary and soft models as controls and the corrected edge score as an interface-sensitive alternative. Keep the blend for sensitivity comparisons. The fixed-source edge benefit reported in 4C.4a survives, while a general robustness claim under seed reselection needs qualification. P05 remained unresolved for every tested case. The conclusion from 4C.4b about poor multipeak localization with perfect β support is unaffected.

For 4C.4d, retain the 100 µm cube control and clip its 15-grain geometry to the agreed 100 µm by 100 µm cylinder. Quantify clipped volumes, grain retention and the sampling of tangent chords before comparing recovery. Keep matched angular and noise inputs where rays coincide, and report how much changes when a seed is lost, when a ray is mixed and when β supports are disconnected. An open question is whether short tangent chords yield seeds with clean angular support at the existing spatial sampling. Check this before making any assignment rule changes. Owner review precedes execution.
