# Stage 4C.1–4C.4 · Edge propagation through S05

**Detector-row continuity helps near the edges. The center remains underdetermined.** With nine conditional seeds, paths along columns alone reached 31 of 8,832 eligible projection observations. Adding adjacent rows reached 148 via tracked populations and 150 via direct assignment. Both reached the same 116 of 2,053 occupied pixels. The evidence supports carrying alternatives forward, with no claim of unique depth or complete subgrains.

[Coverage and row 111 example](../../results/s05-4c-v2/review-v1/reach.png) · [Sensitivity table](../../results/s05-4c-v2/checks.csv) · [Verification](../../results/s05-4c-v2/review-v1/review.json) · [Reproduction](../../experiments/README.md#stage-4c14c4)

## 4C.1 · Where can a peak originate?

For a fixed reflection and ray direction, the perpendicular coordinate is v = H cos β − D sin β with sheet height H, incident-beam depth D and full angle β. Holding the detector row fixed trades height against depth. At fixed H, increasing D moves down the saved detector. A pixel spans a finite bundle. We used the [registered map](tf57-registration.md) at nominal direction for all peaks. See [Poulsen et al.](../literature/Poulsen2021JApplCryst.pdf), PDF pp. 3–4.

- Project full tomo3 voxel centers into 4×4 detector columns 2–253 and rows 88–112 inclusive, zero-based, TF57 redo scan 8.1 at ccmth 5.973240°. Use the [2D.2 correction, pose and scales](stack-without-shear.md) and interpolate the measured motor displacement at fractional height within the native crop and stack. Permit material between sheets. Historical registration used layers. This stage used no layer peak evidence or scores.
- Use nearest detector pixel and group by two native depth rows per bin, about 2.97 µm nominal D. This is a coarse 3D grid in column, detector row and depth. Each candidate keeps the mapping to actual PCT voxel IDs. Limit assignments to those in the open 17.25–42 grayscale window, in bins with at least half their sampled voxels in that window. Each continuous run is a candidate interval. This contrast proxy gives 8,155 intervals on 1,978 rays. No phase labels are inferred. Voxel centers approximate the pixel footprint. We did not model optical blur, local angle-dependent ray shifts or aperture transmission.
- Of 6,300 detector sites, 3,218 have mapped voxel centers within the registered crop. All 2,053 sites with eligible observations have a positive outer span. Of the 8,832 eligible observations, 251 have no qualifying window and 8,102 see several intervals. Preserve them all. Changing the contrast window or using the wider affine tests assumptions, without defining a confidence interval.

## 4C.2 · Edge seeds and angular continuity

Use one archived projection processing history across the 25 rows. The [historical preprocessing](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57/signal.py) used rounded block averages, two sampled medians and a fixed 12-count cut. Below-cut samples are censored. Use DARLING domains on the actual 41 × 40 φ–μ grid. Of 13,881 domains, 8,832 have at least three cells and avoid the angular border. Keep every assignment and secondary observation. See [Henningsson et al.](../literature/Henningsson2026Riso.pdf), PDF pp. 6–7, and [native support](s05-interface.md).

Rows 98–102 reproduce all 2,658 archived domains, 1,705 eligible and 550,707.375 total assigned counts. The [4B](s05-populations.md) D20 processing with side medians and 6σ gave 2,674, 1,752 and 554,884.1875 respectively. Keep the 4B fits separate. These rows include the previously scored reserve. The 25 rows constitute a development strip.

Use reciprocal nearest neighbors with center separation ≤0.10° and profile cosine ≥0.30, forbidding two visits to one pixel in a population. There were 775 groups including singletons. Median accepted steps were .0320° across columns and .0297° across rows, with 6,065 and 6,102 links respectively. A row step is evidence of angular continuity in projection. Its physical height interpretation depends on depth.

The short-path test used the outer span of bins with at least half the voxels above 17.25, without the 4B centerline run filter. The lowest quarter of positive spans including ties ended at 35 bins. Among occupied rays, 383 short rays averaged 3.33 eligible peaks and 1,670 longer ones averaged 4.53. Seed a short ray only with one eligible, linked peak and one contrast run at least two bins wide. Nine pixels in six rows seeded four groups containing 234 observations. **All nine have two to four total detections.** Requiring a single detection of any kind would leave zero seeds.

## 4C.3 and 4C.4 · Two ways to propagate

Population first connects intervals sharing a depth bin across accepted group links. Direct assignment starts with every eligible local peak at each qualifying depth bin. It connects consecutive bins on a ray for the same peak and adjacent pixels at matching nominal depth using the angular and cosine gates, allowing nonreciprocal competitors. It uses the same seeds without requiring a group label for propagation. Neither jumps an empty depth gap along a ray. Both can go around gaps through other pixels. Coarse adjacency does not establish physical contact.

Save all reachable candidates and shortest costs. A step across pixels costs 1 + angular gap / 0.10° + (1 − cosine), a direct step along depth costs 1. No cost threshold or winner by distance. Mark a bin only if one parent is reachable. Unseeded alternatives remain possible. The column-only control removes vertical edges after fixing seeds and links.

| Model C, upper cut 42 | Population first | Direct |
|---|---:|---:|
| Observations reached beyond short rays | 16 | 17 |
| Observations reaching multiple intervals | 10 | 10 |
| Bins with one reachable peak | 405 | 393 |
| Bins with competing peaks | 76 | 88 |
| Bins without a path among 34,972 with window and eligible signal | 34,491 | 34,491 |
| Single-parent bins on pixels with several eligible peaks | 382 | 370 |
| In-window voxel centers with one reachable parent | 11,110 | 10,733 |

Agreement on all 393 shared single-parent bins follows from the nested link rules. This is an internal check. Direct propagation admitted competitors in 12 more bins. In row 111, column 95, a path to group 608 at (φ, μ) = (2.3469°, 12.3793°) competes with one to group 703 at (2.4870°, 12.5077°) across 11 bins. That pixel has six eligible observations and two intervals. At P05 (125, 100), nine eligible peaks and seven intervals admit no seed path. There is no basis for a one-to-one pairing or for interpreting missing paths as absent material.

| Alternative | Seeds | Reached, population / direct | Same single parent as baseline, population / direct |
|---|---:|---:|---:|
| C, upper cut 40 | 5 | 38 / 38 | 27 / 27 |
| C, upper cut 44 | 9 | 160 / 163 | 405 / 393 |
| Wider affine, upper cut 42 | 8 | 142 / 143 | 374 / 363 |

Only 26 bins per method retain the same single parent across every variant at the same detector pixel and nominal depth. The corresponding baseline voxels need not coincide under a different transform. Contrast affects both seeds and connectivity. A common parent across models still cannot establish thickness, intensity allocation or a unique source.

**Review boundary.** Freeze these hypotheses. For future review, compare competing depth ranges with several independently measured sheets through their actual footprints, allowing missed sheets and projection-only contributions. Report coverage separately from agreement. No layer scoring, subgrain statistics, synthetic polycrystal work or production changes here.

Checks reproduced archived angular assignments exactly and centers within 1e−10°. Geometry round trips were within 3.5e−13 in the tested coordinates. An independent inversion of the earlier reslicer recovered pixel and depth bin for 4,096 sampled voxel centers per transform. The targeted 33 tests passed. These checks establish numerical consistency only.
