# 4C.4a and 4C.4b · PCT contrast and partitioned β grains

**Correction notice.** The archived 4C.4a edge and blend scores summed parallel costs at phase-core sources. Use the [4C.4c report](phase-path-correction.md) for corrected quantitative results and threshold sensitivity. This page retains the original analysis. The separate 4C.4b experiment used perfect β support and is unaffected.

**One accessible angular population can fill the wrong depth interval.** Even with perfect synthetic β support, a single reachable label proved poor evidence of unique depth on multipeak rays. Keep all candidates and abstentions. No production segmentation, layer validation or experimental subgrain statistics were adopted.

[Phase figure](../../results/s05-4c4a-v1/phase.png) · [Partition figure](../../results/synthetic/4c4b-review-v1/partitions.png) · [Audit](../../results/synthetic/4c4b-review-v1/audit.csv) · [Commands and schemas](../../experiments/README.md#phase-and-partition-challenges)

## 4C.4a · Grayscale and edges

I reused the [25-row scan 8.1 projection](s05-inclined.md), fixed model C registration, all 9,349,766 mapped PCT centers and the [section 45 PCT image](s05-populations.md). No layer peak evidence entered the analysis. The owner's five visual bands gave the following counts. Exact −12.5 is included with exterior, 17.25 with β in the descriptive table, 42 and 52.75 with α. Propagation retains the historical open lower bound.

| Region | Low tail | Exterior | β candidate | α candidate | High tail |
|---|---:|---:|---:|---:|---:|
| S05 | 379,156 | 6,236,320 | 1,079,170 | 1,291,402 | 363,718 |
| Section 45 | 4,934 | 44,783 | 21,188 | 24,192 | 5,604 |

Modes in half-unit bins were 39.25 and 44.75 in S05 and 38.75 and 45.25 on section 45. In S05 72,677 voxels lie from 41.5 to 42 and 76,050 from 42 to 42.5. The section has 1,493 and 1,432 samples there. The overlap is appreciable. Grayscale alone gives no independent phase labels.

[Approximate radial profiles](../../results/s05-4c4a-v1/radius.csv) use the in-band centroid at each tomo3 z and exclude sections with ≤80% of the largest sampled in-band area. The 60–80 µm annulus contains 454,774 extreme samples versus 645 at 40–60 µm. Both tails cluster near the surface. Beyond 80 µm the modes approach 42 and support is sparse. Ring-like contrast and partial volume can still imitate β inside the accepted range. Beam hardening remains a possible explanation. These are uncorrected profiles on a limited strip, with no independent artifact calibration.

### Four material models

- Historical binary window 17.25 < I < 42. The archived seeds, support and both assignment arrays were reproduced exactly.
- Soft score σ((I−17.25)/w) σ((42−I)/w), with logistic σ and exploratory w = 1.375, one quarter of the measured mode separation.
- Edge score from shortest paths to β cores [34,40] and α cores [44,50]. Each face step costs 1 + (ΔI/w)². Distances saturate at 12. Outside cores use σ((dα−dβ)/2), excluding sites with neither core accessible within that budget. Multiply by the same lower-edge factor. Search within the sampled 3D PCT strip, or separately in 2D for the displayed section. The plots use native crop indices and stretch the axes.
- Equal mean of soft and edge scores. All three refinements exclude I ≤ 17.25 and I > 52.75, with both tails flagged separately. Excluded samples contribute zero to the mean over all voxel centers in a ray-depth bin. Scores are comparative evidence, without probability calibration.

[Propagation](../../results/s05-4c4a-v1/propagation.csv) used the existing outer spans and angular links. The first three columns below compare thresholds on the mean bin score, selecting seeds again each time. The last column holds the original seed identities fixed and restricts each source ray to the overlap with its original support. For this check each candidate retains its highest accessible threshold over 0.3–0.7. Weak links therefore reduce path confidence.

| Model | Direct peaks at .4 | At .5 | At .6 | Fixed seeds at .7 |
|---|---:|---:|---:|---:|
| Soft | 156 | 145 | 38 | 76 |
| Edge | 153 | 146 | 143 | 130 |
| Equal blend | 153 | 146 | 142 | 129 |

Historical direct reach was 150 of 8,832 eligible observations. At .5 the edge model gives 7,938 intervals versus 8,155 historical and retains 384 of 393 single-parent bins. No reselection variant reaches P05. At .3, reselecting seeds reduces direct reach to 102 in all three refinements while fixed sources reach 161. A more permissive mask can create extra runs and disqualify seeds. **Keep the edge score alongside the historical mask** for sensitivity analysis. Greater reach cannot validate phase identity.

## 4C.4b · Blind partition test

I tested the [original β-only 15-grain cube](grain-cube.md) first. Then I placed parallel α plates normal to incident depth D across the entire U–H section. Within the ±50 µm cube, α occupies 2jw ≤ D < (2j+1)w for integer j, with clear β spacing w and pitch 2w. All partitioned cases have 50% α. Increasing the cut count requires decreasing w. The β-only comparison also changes the phase fraction.

Each surviving convex β piece has a distinct parent and band key. Counts below require β on both sides of a complete cut. I checked every parent against its analytic depth bounds. [Per-piece limits and sampling](../../results/synthetic/4c4b-review-v1/pieces.csv)

| α thickness = β spacing (µm) | Cuts per parent | β pieces | Intersect rays | Sampled at depth centers |
|---|---:|---:|---:|---:|
| β only | 0 | 15 | 15 | 15 |
| 10 | 1–4 | 46 | 46 | 44 |
| 6.25 | 2–6 | 69 | 69 | 69 |
| 3.125 | 4–13 | 137 | 135 | 135 |

Two tiny pieces at 10 µm contribute signal between depth centers. Two at 3.125 µm miss the ray grid. They remain in the analytic denominator. Each child is internally constant in φ and μ. One control inherits the parent's exact angles. Separate trials impose adjacent steps of 0.12° or 0.40° in the φ–μ plane. The offsets rotate by 137.5° per band with radius step / (2 sin 68.75°) and parent phase ID × π/7. This keeps the step fixed without a cumulative drift. The perturbations are illustrative and do not simulate precipitation mechanics. A geometric fragment can share its parent's angular signature.

### What the algorithm could see

At β = 18.01727°, trace exact chords through the cube and each plate. Use 49 U positions from −48 to 48 µm, 63 v positions from −62 to 62 µm, both at 2 µm pitch. Score on 160 depth centers with 0.625 µm pitch in D. The grid has constant volume per interior sample. Report sampled β fractions. This one plate normal gives an especially restrictive test of propagation between disconnected bands.

Project the existing 0.34° FWHM unit-area Gaussians on the actual 41 × 40 grid with equal yield per µm and full acceptance. Scale a 20 µm G0 chord to 35σ peak height. Apply the 6σ cut both without added background and with one paired resampling of the 320 [3C](s05-blind.md) signed S05 backgrounds in σ units. Draw per detector site with replacement using seed 4404. This preserves within-profile noise and rare outliers. It omits between-pixel noise correlation, signal-dependent noise and real PCT uncertainty. No replicate confidence intervals.

The estimator receives thresholded angular profiles, measured coordinates, outer envelope and perfect β support. Parent boundaries within β, angles, piece identities and lengths are withheld. Use [4C rules](s05-inclined.md) for DARLING eligibility, edge seeds, population and direct propagation. The hybrid retains unique direct labels. On a contested bin it takes a sole population-first candidate only if its direct path costs at least two units less than every competitor. Preserve all alternatives. Group predictions by face connectivity and the observed population ID for spatial scoring. The prior geometry and DARLING references are [Poulsen et al.](../literature/Poulsen2021JApplCryst.pdf), PDF pp. 3–4 and [Henningsson et al.](../literature/Henningsson2026Riso.pdf), PDF pp. 6–7.

### Recovery with empirical noise

The figure uses the 0.12° challenge for the partitioned examples. Angular agreement means Euclidean error ≤0.10° at the correct sampled depth. The compatible column tests whether any eligible peak on that ray meets the angular criterion, even if incorrectly localized. Matching a spatial piece requires one-to-one assignment maximizing total intersection over union (IoU) and an individual IoU ≥0.50. Angular agreement and spatial IoU are separate tests.

| Width | Seeds | Compatible | Hybrid coverage | Correct among assigned | Correct among all β | Spatial matches |
|---|---:|---:|---:|---:|---:|---:|
| β only | 450 | 98.9% | 83.2% | 40.8% | 33.9% | 0/15 |
| 10 µm | 235 | 97.6% | 17.4% | 70.3% | 12.2% | 4/46 |
| 6.25 µm | 102 | 97.6% | 13.4% | 65.5% | 8.8% | 4/69 |
| 3.125 µm | 0 | 96.6% | 0% | undefined | 0% | 0/137 |

- **β only.** All three methods agreed. They missed every one of 4,829 sampled true depth interfaces with assignments on both sides. Only four groups were seeded. Of 450 seed pixels, 69 have multiple true contributors. Assigned single-eligible-peak rays achieved 17,450/17,681 correct versus 109,078/292,484 on multipeak rays. Without added noise, conditional precision was still only 40.9%. An isolated observation cannot establish dominance throughout a mixed ray.
- **Partitioned.** At 3.125 µm only 49 of the 784 short rays have one β run. None has exactly one eligible peak in the noisy 0.12° case. In the inherited-angle noisy control just one seed survived and 0.97% of all β samples were correct. For all four displayed geometries the G0/G9 example at U = 8, v = 0 has five contributing parents, four eligible peaks and no hybrid depth path.
- **Method choice.** At 6.25 µm and a 0.40° step, empirical population-first, direct and hybrid cover 9.88%, 6.29% and 10.88%. Correct fractions of all β are 3.14%, 1.26% and 3.19% respectively. The hybrid produces 41 connected components with 15 merges under the 5% rule. Splitting signal between angular peaks can push shorter contributions below threshold. No method consistently resolves the interior.

**Recommendation for discussion.** Keep competing paths. Require evidence that a candidate can account for its proposed share of a ray before assigning its full depth. Use the equal-yield synthetic case to test any such constraint before transferring it to experimental data. The owner reserved 4C.5 and 4C.6 for discussion.

The [β-only scores](../../results/synthetic/4c4b-beta-v1/scores.csv) and [partition scores](../../results/synthetic/4c4b-plates-v2/scores.csv) retain all 60 method/case combinations. Checks reproduced the original central chords within 1e−8 µm and profiles within 1e−9, verified total path integrals, angular mass and cut counts, and independently checked assignment locations and angular fractions. All 86 tests passed.
