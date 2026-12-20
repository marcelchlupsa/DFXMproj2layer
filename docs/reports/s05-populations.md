# Stage 4B · From peaks to candidate subgrains

**Track native secondary peaks first.** In the S05 reserve, keeping multiple domains increased coverage of the projected layer catalog from 36 to 132 of 315 population–site observations. Splitting raised this to 134, with the same 11 unique population correspondences. Keep decomposition as a hypothesis on individual domains. Equal-site and intensity weighting answer different questions and neither consistently improves angular agreement.

[Lamellar PCT section and angular populations](../../results/s05-4b-v1/review-v2/lamella.png) · [Superposition at one detector pixel](../../results/s05-4b-v1/review-v2/superposition.png) · [Edge and population comparisons](../../results/s05-4b-v1/review-v2/comparison.png) · [Reproduction and schema](../../experiments/README.md#stage-4b)

## 1 · Depth order within one illuminated sheet

The example is zero-based layer 45, column 145, in a lamellar region. This sheet projects mainly above S05. The matched projection example is in S02. Comparing S05 row 100 directly with sheet 45 would sample a different part of the specimen.

With D increasing along the incident beam, sheet height H and full scattering angle β, the perpendicular ray coordinate is v = H cos β − D sin β. The saved row convention increases downward with D at fixed sheet height. Under the fitted transformation at column 145, the fractional projection column is 163.31 and the projection row is approximately 64.24 + 0.1682 D for nominal D in µm relative to the native crop center. A 4×4 layer row spans 5.94 µm of nominal depth and moves the predicted TF57 position by 0.999 row. The registered PCT path increment is 5.46 µm for [2D.2 model C](stack-without-shear.md). The physical pitch and sign remain conditional on the registration and optical convention. See [geometry](tf57-registration.md) and [Poulsen et al.](../literature/Poulsen2021JApplCryst.pdf), PDF pp. 3–4.

- **Order.** The cyan line crosses the actual registered PCT section. Candidate L4111 occupies rows 151–155 and maps to TF57 rows 53.4–57.4. L4487 appears at 155–156 and 160–162. Its deeper part maps to rows 62.4–64.4. The gap remains visible. The 3D graph permits a connection around it through neighboring sites.
- **Length.** Two prominent intervals in the historical 17.25–42 contrast window span approximately 16.4 and 23.2 µm along the registered cut. Their centers are near −50 and −3 µm. The corresponding five-bin L4111 run and deeper three-bin L4487 run cover roughly 27.3 and 16.4 µm by bin width. Actual lengths disagree even in this illustrative example. A contrast interval can contain several angular populations and a population can straddle intervals. [PCT intervals](../../results/s05-4b-v1/pct-runs.csv) and [sheet observations](../../results/s05-4b-v1/sheet-peaks.csv)
- **Ordering control.** Across 125 cut columns, Dice overlap between eligible DFXM support and PCT window occupancy was .542 versus .457 after reversing the PCT sequence within each column's outer intensity envelope. The wider affine gave .538 versus .470 and uncorrected model A .432 versus .434. For C the forward order also won at upper cuts 40 and 44. Over the 109 columns with both signals, rank correlation between occupied lengths was .36, and between run counts .69. Reversing preserves occupied length, so the Dice comparison tests placement. These are within-specimen checks. Layer 45 was used in registration training. No phase labels follow from this window. [Reversal](../../results/s05-4b-v1/order-check.csv) and [cut sensitivities](../../results/s05-4b-v1/sheet-check.csv)

## 2 · What survives projection?

At TF57 (163,56), layers 42, 43, 45, 46 and 47 each account for over 5% of the 48-sheet prediction. Sheet 45 supplies 22.9% overall but 91% of the predicted overlap inside measured label 3. Label 1 instead receives contributions mainly from 42 and 43. Label 2 occupies four common angular cells and has **no overlapping sheet prediction**. It is preserved. Sparse illumination, acceptance, thresholding, angular evolution and registration can all affect this comparison. The experiment cannot determine which explanation applies here. [Per-label contributions](../../results/s05-4b-v1/ray-peaks.csv)

At fixed detector row the unknown sheet height can compensate a depth change. Under the nominal relation, equal v allows ΔH = ΔD tan β. Thus the apparent depth order at fixed H cannot be carried over unchanged to a box-beam image. PCT can restrict possible paths. A single projection does not establish the depth or ordering of every angular component.

### Are short paths easier?

For each S05 row-100 ray, use the outer span of PCT intensities above 17.25 after excluding runs shorter than 4 µm. Report this envelope separately from the cumulative 17.25–42 window length. Of 88 fully covered rays with nonzero envelope, the shortest quarter (≤93.8 µm) had a median of **two** eligible native peaks and the longest quarter (≥138.0 µm) **six**. Spearman ρ was .70 with model C and .71 with the wider affine. The window length gave .70 with C. Some short rays have no eligible peak. Signal strength and detection bias also change with path length. Use short, well-detected chords as possible starting points, leaving inward branches unresolved when evidence runs out. [Ray table](../../results/s05-4b-v1/edge.csv) and [sensitivities](../../results/s05-4b-v1/edge-test.csv)

## 3 · Independent population catalogs

The new local product retains original peak IDs, rejected links, alternative groupings, one-to-many correspondences and missing matches. All counts are conditional on sampling and linking. Single-reflection centers are measured (φ,μ), with no full crystal orientation claim.

1. **Layer reference.** Group the preserved D23 4×4 native observations across sections 16–47 before looking at projection matches. Retain all 114,121 rows. The 55,688 eligible rows yield 4,740 candidate groups including singletons, 1,984 with at least three sites and 776 spanning multiple measured sections. No interpolation across an empty sheet is used to create links. [3D summaries](../../results/s05-4b-v1/layer-statistics.csv)
2. **Projection.** Independently group S05 (columns 2–253 and rows 98–102). Compare the largest-integral native domain, all eligible native domains, and [4A](s05-experimental.md) applied to every eligible projection label. Eligibility requires three cells and no angular edge. Common-grid restrictions apply at comparison. Split inputs exclude layer and PCT information. Of 1,752 eligible native labels, 65 admit two internal components. Allocate each measured cell by fitted fractions, using the within-domain model ratio for uncovered tails. Preserve the observed total and the separate model centers. All 37 historical decisions reproduce 4A. [Split evidence](../../results/s05-4b-v1/splits.csv)
3. **Linking.** Use reciprocal nearest angular neighbors across shared cell faces, center gap ≤0.10° and profile cosine ≥.30. Process closer links first and reject any union putting two observations of one site in a group. No minimum population size is imposed. This limits duplicate membership but can still join a long gradient or fragment a weak population. Raising the angle gate to .15° reduces layer groups from 4,740 to 3,605 and native projection groups from 205 to 177. The boundary thresholds remain uncalibrated.
4. **Forward comparison.** Use the preserved TF57 spatial deposits, exposure, depth weights, gain and motor interpolation on 1,443 common cells. Sum contributions of a layer group reaching the same detector site before calculating its center. Sections 0–15 account for .151% of the predicted S05 rate and remain outside the population reference. Test all co-located alternatives within .15° and cosine ≥.30. Require at least three compatible sites and 2 × compatible sites divided by combined footprint size ≥.50 for a population correspondence. Unique means one qualifying partner on each side. All other relationships remain accessible. This population criterion differs from the D21 single-peak share test.

## 4 · Coverage and statistics

I used columns 146–155 as a spatial reserve for this comparison after 4A. Cut projection links and donor access at both borders. The estimator and criteria were fixed before scoring. The reserve shares raw acquisition, historical studies, registration and some layer groups with development. Twenty layer groups project into both regions. The reserve has now been used.

| S05 region and method | Unmatched / eligible projection observations | Layer population–sites reached | Unique population pairs |
|---|---:|---:|---:|
| Development, dominant integral | 3 / 349 | 469 / 3,611 | 6 |
| Development, native multipeak | 138 / 1,598 | 1,790 / 3,611 | 37 |
| Development, split | 152 / 1,659 | 1,822 / 3,611 | 43 |
| Reserve, dominant integral | 14 / 48 | 36 / 315 | 1 |
| Reserve, native multipeak | 34 / 154 | 132 / 315 | 11 |
| Reserve, split | 35 / 158 | 134 / 315 | 11 |

The two regions together gain 35 layer population–sites and lose one under splitting. The 187 unmatched split observations carry 5.35% of the eligible split signal. Absence of a compatible link leaves their origin open. Of 65 splits, 19 have distinct compatible native observations at both finer resolutions, 44 have two different compatible layer groups at the site and 13 pass both checks with each projected population occupying at least three sites. Fine bins share raw frames. Layer sampling can miss real projection components.

**Local success does not guarantee a spatial track.** At (96,99) the two branches join a 63-site group and a singleton. P05 #13 remains unsplit. The neighbor's second branch is a singleton. At (113,100) the branches join 62- and 57-site groups but the latter lacks a qualifying population-level partner.

The 47 common one-to-one comparisons across regions involve 44 distinct layer IDs. The table gives median absolute discrepancies. Each projected site contributes once per candidate population. Intensity weights use the assigned sum. Angular spread is RMS distance from the corresponding two-coordinate mean.

| Weighting | Native mean offset | Split mean offset | Native spread error | Split spread error |
|---|---:|---:|---:|---:|
| Equal site | .0290° | .0319° | .0178° | .0169° |
| Intensity | .0337° | .0337° | .0139° | .0156° |

With the .15° linking sensitivity the equal-site offsets are .0339° and .0347° on 46 common comparisons. The extra coverage does not establish improved population means. Median footprint diameter ratios on the primary common set are .82 native and .80 split. Of 112 split groups with three or more sites, 102 touch a strip or reserve boundary. Report apparent areas, perimeters and equivalent diameters as cropped statistics. The median measured-to-predicted group signal ratio is about 3.1 on the common set, so the intensity comparison cannot support thickness inference.

[Coverage](../../results/s05-4b-v1/coverage.csv) · [Population statistics](../../results/s05-4b-v1/statistics.csv) · [All candidate associations](../../results/s05-4b-v1/matrix.csv) · [Common and added support](../../results/s05-4b-v1/paired.csv)

## Verification and stop

All 74 tests passed. All 12 association graphs reproduced their stored memberships. Checked 17,146 donor references for exclusion of target sites and reserve leakage. Split totals reconstruct measured angular cells within 2.85 × 10⁻¹⁴ counts. Forward signal relative L1 difference from the archived S05 operator is 4.60 × 10⁻⁸. No physical phase, absolute depth assignment, 3D projection inversion or GND calculation was adopted.

For owner review, consider a small edge-inward test on a new strip. Carry alternative PCT intervals and a projection-only unmatched state through each branch. Compare with a deliberately simple direct 3D assignment on the same rays using layers only for subsequent scoring. Keep other strips reserved until the design is fixed.
