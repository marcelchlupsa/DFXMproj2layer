# 3B.4 · Where the boundary and orientation errors arise

**19 December 2026. Synthetic comparison only.** The [3B.3 experiment](s05-sheets.md) recorded true contributions and sheet integrals. Here we run DARLING on the continuous maps and on the angular sums estimated from those sheets. This separates a component missed by the illumination grid from one present in the signal but merged by peak detection.

1. [Material, signal, sampling and assignment](../../results/synthetic/3b4-v1/figures/01-budget.png)
2. [Apparent angular gradients](../../results/synthetic/3b4-v1/figures/02-gradients.png)
3. [Boundary location, width and chord errors](../../results/synthetic/3b4-v1/figures/03-boundaries.png)
4. [Sheet spacing, length constraints and neighboring rays](../../results/synthetic/3b4-v1/figures/04-constraints.png)

## Reference and assumptions

The ideal microstructure has two populations with fixed angular profiles, a single planar boundary, and known 100 µm thickness along the outgoing ray. Use the six orientations, three object-plane rows, 61 columns, seven spacings and eight offsets from [3B.3](s05-sheets.md#geometry). The four measured-shape controls have center separations of 0.261°, 0.360°, 0.941° and 0.982°. These also differ in profile shape. Only the 0.941° translated control preserves the close pair's shapes. Vary the integrated yield ratio r = B/A per µm over 0.5, 1 and 2. No additional aperture clipping, noise, drift or threshold is imposed. The fixed templates already contain the effects of their original acquisition and processing.

Full objective acceptance for the synthetic sheets is an assumption. Sheet illumination is still finite. No height-dependent ccmth selection was applied. A later test of that idea would need to update the nominal diffraction angle, ray mapping, angular grid and relative transmission together. The 1 µm case changes spacing alone. It uses no 10× data. There is no HEDM for this experiment. No PCT or other experimental data fusion, darkmod, peak decomposition or density inversion was performed.

## 1 · Error budget

Let f be the true B fraction of the chord. The continuous signal share w and inverse for known r are

$$
w=\frac{rf}{1-f+rf},\qquad f=\frac{w}{r(1-w)+w}.
$$

For each grid, compute the signal share from the weighted sheet sums, then the share assigned to B by peak labeling. Keep the separate signed differences between adjacent stages before taking absolute values. Absolute errors need not add. The stored lengths and catalog recover all stages. A missing assignment stays undefined. The 3B.3 absolute estimates are preserved even when their sum differs from 100 µm.

At 5 µm pitch there are 476 physically mixed rays across the four mixing planes and three rows. Eight offsets give 3,808 cases per pair and ratio. Repeated synthetic cases share inputs. These are grid frequencies, with no statistical independence claim.

| Equal scattering | Missed a component | Both present, one maximum | Two associated maxima |
|---|---:|---:|---:|
| Close 30/31 | 244 | 849 | 2,715 |
| 27/28 | 244 | 0 | 3,564 |
| Translated 30/31 | 244 | 0 | 3,564 |
| Wide 29/27 | 244 | 0 | 3,564 |

The 244 misses measure complete absence of a component from every intersecting sheet. The 849 mergers are in the summed angular map. A merged contribution can still carry intensity.

## 2 · What the peak estimators measure

Use installed DARLING 2.0.0 local-maximum labeling on all positive cells. Keep original labels and masses. Sum intensity is the primary comparator, maximum sampled intensity the alternative. See [Henningsson et al.](../literature/Henningsson2026Riso.pdf), PDF pp. 6–7, for conditional moments and ranking. The [previous analysis](s05-interface.md) examined selected mixtures and the continuous projection. It did not label the 3B.3 sheet-derived maps.

For separate links, use the two pure endpoint centers as ideal references. Require one detected center strictly inside each disjoint circle of radius half the reference separation in φ–μ space. This is an ideal reference-assisted comparison. A second check chooses the permutation maximizing correctly assigned known component mass. The permutations agreed for all two-peak associations in this sweep. A single maximum can receive a primary rank but never supplies two linked centers. No third subgrain is inferred. All positive domains are kept without the historical three-cell eligibility filter.

In the central row of the combined tilt, continuous equal-yield close case, there are 39 mixed positions. Exclude one true equal-strength tie when comparing with the stronger true input. The following scores use the same 28 mixed positions where all methods have an answer.

| Method | Mean angular error on common support | Available among 38 unequal mixed positions |
|---|---:|---:|
| Whole-map COM | 0.07576° | 38 |
| Largest integral | 0.03164° | 38 |
| Highest sample | 0.03164° | 38 |
| Corresponding member of the linked pair | 0.01950° | 28 |

The last row uses the truth to request the corresponding population from two returned centers. It measures conditional localization, without testing automatic identification of the stronger input. The two fixed populations have zero true internal gradient. The COM reaches 0.228 mrad/µm. The primary jumps 0.24016° over 0.5 µm, giving 8.38 mrad/µm. Linked A and B still reach 1.05 and 1.10 mrad/µm because angular cells change ownership. No method here establishes physical curvature or GND. Adjacent gradient estimates stop at missing values and rank ties. Separately, the largest change between successive unique winners records its spatial span, including an intervening tie.

## 3 · Boundary estimates

Use the geometric midpoint and the equal-signal position as separate references. Bracket a crossover with the last A-side and first B-side observations, retaining intervening ties. For primary ranks use the side nearest to the winning center. For COM use the midpoint of the two reference centers projected onto their connecting line. The whole-map first moment on that line is exactly the injected signal fraction. A corrected crossing requires assigned shares on both sides of 50% material. A missing or reversed bracket stays undefined.

| r | Equal signal (µm) | Integral switch bracket (µm) | Two linked positions | Overlap midpoint (µm) | Observed width (µm) |
|---:|---:|---:|---:|---:|---:|
| 0.5 | +3.33 | +4.5 to +5.0 | 33/39 | −1.50 | 16.5 |
| 1 | 0 | +1.0 to +1.5 | 29/39 | −2.50 | 14.5 |
| 2 | −3.33 | −2.5 to −2.0 | 22/39 | −4.25 | 11.0 |

These continuous close-pair cases have identical geometry, midpoint 0 and width 20 µm. The support estimate uses half-cell edges of a contiguous run of paired detections. Even the separated control gives 19.5 µm because pure endpoint bins are excluded. Disconnected, absent or clipped runs are flagged by undefined extents. Flat and ray-parallel controls have no physical coexistence interval.

At equal yield, changing the 5 µm grid offset alone moves the close-pair integral switch bracket from [0, 0.5] to [2.5, 3.0] µm. At r = 2 the continuous close-pair corrected fraction never brackets the geometric midpoint on linked support. Yield correction cannot restore missing assignments. For r = 0.5 the mean absolute material fraction error on linked sites falls from 0.200 to 0.087 with the true ratio. At r = 2 it rises from 0.048 to 0.070 because assignment and yield biases partly cancel before correction.

## 4 · What can be inferred

### Position, count and integrated intensity

Take the shorter material chord on each mixed ray, selecting B at equal length. At r = 1, its integrated intensity is proportional to its length. The signal percentage below is the fraction of that continuous shorter-component intensity belonging to entirely missed cases. It excludes errors on partially sampled signals. The [historical S05 statistic](tf57-registration.md#s05-review) counts eligible secondary maxima with a qualifying match. Its denominator and visibility tests differ.

| Pitch (µm) | Missed of 3,808 | Missed by count | Missed by signal | Median interval width (µm) |
|---:|---:|---:|---:|---:|
| 10 | 808 | 21.22% | 7.62% | 37.37 |
| 5 | 244 | 6.41% | 0.96% | 21.21 |
| 2.5 | 24 | 0.63% | 0.026% | 11.32 |
| 1 | 0 | 0% | 0% | 4.67 |

For an ideal center plane, uniform random grid phase and one connected chord of length L, the miss probability is max(0, 1 − L |sin β| / p). For a finite support of half-width h along H, replace L |sin β| by L |sin β| + 2h for any positive intersection. The actual sweep uses eight phases and h = 4σ. At β = 18.01727° and p = 5 µm the center-plane guarantee requires roughly 16.2 µm of length **along the outgoing ray**. At p = 1 µm the imposed full support width 8σ ≈ 1.70 µm exceeds the pitch. A zero miss count there follows from counting even faint tails. It is no prediction of real 10× performance.

At 5 µm pitch the depth and combined planes each miss 60/952 cases, height and mirrored height each miss 62/952. All four have the same absolute slope along the ray. This controls orientation at fixed projected overlap, so it cannot measure dependence on arbitrary inclination magnitudes.

One positive sheet at 5 µm pitch occurred for true shorter chords from 0.37 to 25.87 µm. For each observed segment the minimum length is the nonnegative distance from the first hit interval's end to the last hit interval's start. The maximum spans from the preceding missed interval's end to the following missed interval's start, clipped at the slab ends. With no hits, the upper bound is the largest open gap. Every interval contained its true chord. These are geometric bounds for perfect component visibility and one connected segment. Narrow β fingers and multiple crossings can violate those assumptions. A distribution of equivalent 2D diameters could screen for undersampling, but directional intercepts and vertical spans are needed to address that geometry. The suggested surface versus bulk precipitation mechanism remains a hypothesis.

### Neighboring rows, signed depth and material support

The six-plane library gives a unique apparent match to the height tilt after three rows. To test whether that depends on library design, include a sign-reversed partner for each of the four mixing cases, reversing distance t at fixed v. Continuous projection is invariant to this reversal. On the central row the symmetric sheet profile permits exact reversal by swapping H and −H for the zero-offset grid.

Of ten candidates, eight match the central pixel, eight the central row, two all three rows and one also matches the height-indexed central-row sheet signals. This compares ideal coefficients, equivalent to full noise-free spectra for the fixed independent templates. The result applies only to those candidates. Residual signal after subtracting supported components could constrain the amount missing. Several unobserved sites can produce the same residual, so a unique PCT voxel assignment would need further evidence.

For an ideal test of known material support, solve for A and B coefficients using the fixed profiles, then fit the two reciprocal per-length yields to total thickness across the row. The isolated balanced ray has rank one. The full row has rank two and recovers ratios 0.5, 1 and 2 within 2 × 10⁻¹⁵. This assumes two populations fill the known thickness with constant yields. No experimental mask is implied.

## Checks and stop

[Commands and array conventions](../../experiments/README.md#synthetic-error-budget) · [Run summary](../../results/synthetic/3b4-v1/summary.json) · [Catalog](../../results/synthetic/3b4-v1/budget.h5) · [Review](../../results/synthetic/3b4-v1/review.json) · [Verification](../../results/synthetic/3b4-v1/verification.json)

Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0, DARLING 2.0.0 and Matplotlib 3.11.2. The 47,700 distinct coefficient pairs per angular template were evaluated without rounding. All 732 original continuous 3B.2 label maps matched exactly and both winner centers agreed within 7.11 × 10⁻¹⁵° (tolerance 10⁻¹¹°). The separate replay also verified all four PNG hashes. The 37 tests passed. Counts close over all cases. No new experimental inputs were used. Stop before 3B.5.
