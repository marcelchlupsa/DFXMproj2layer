# Stage 2C · PCT and DFXM internal features · 2026-12-18

**Paused for owner review.** The global affine fit improves internal alignment on all 11 reserved sections. Its shear is substantial and the source of the geometric discrepancy is unresolved. Keep the [2B reference](pct-registration.md) and both affine candidates. No phase mask, calibration change or production registration has been adopted.

[Lamellar structure](../../results/pct_registration/contrast-v1/lamellae_full.png) · [Consecutive sections](../../results/pct_registration/contrast-v1/features_full.png) · [Validation](../../results/pct_registration/contrast-v1/validation.png) · [Scores](../../results/pct_registration/contrast-v1/scores.json) · [Reslices](../../results/pct_registration/contrast-v1/contrast.h5). All products are local. The full-frame panels use the same Z-sum scale and original PCT window for both fits. Compare diagonal and near-vertical bands on layers 44–46, especially reserved layer 45. Inspect the changing interior gaps on 20–22. Individual precipitate identities remain unverified.

## Evidence

Mean internal Pearson correlation on the same pixels for each transform. Numbers use one-based native layers. All fits apply one matrix to the whole volume.

| Transform | Early 4, 8, 12, 16 | Middle 21, 25, 30, 35 | High 40, 45, 48 | RMS at 15 picks (µm) |
|---|---:|---:|---:|---:|
| 2B fixed pitch | 0.055 | 0.079 | 0.107 | 10.16 |
| 2B image | 0.157 | 0.171 | 0.116 | 12.23 |
| 2C rigid | −0.056 | 0.199 | 0.094 | 13.92 |
| Axis scale test | 0.006 | 0.242 | 0.091 | 14.88 |
| Bounded affine | 0.441 | 0.471 | 0.511 | 10.18 |
| Wider affine | 0.428 | 0.488 | 0.538 | 9.93 |

- Against the 2B image fit, the wider affine increases mean internal correlation from 0.151 to 0.480 and original-window Dice from 0.523 to 0.659. Both improve on all 11 reserved layers. High-index Dice increases from 0.503 to 0.602. These are exploratory within-specimen comparisons. The same reserved layers were viewed in 2B. The inherited 2B initialization used nonreserved layers including noisy ones.
- Comparing PCT at the assigned layer and available offsets ±1 and ±3 on identical interior pixels within each comparison, the assigned layer wins 11/11. On layer 45 the assigned correlation is 0.570 and the best offset is 0.163. This supports depth correspondence at the sampled offsets. Neighboring sheets can share structures and do not establish absolute accuracy.
- The apparent width depends on mapping and depth. For layers 17–36, the median DFXM minus PCT width in the 2B image geometry is +4.4 µm along X and +8.9 µm along Y. With the wider affine it becomes −3.4 and −4.5 µm. On clean layers 37–48 the affine differences reach −10.8 and −14.1 µm. Width is the 1st to 99th percentile span of positions with positive Z-sum or PCT above 17.25. This proxy depends on visibility and is not a calibrated diameter.
- Thresholds alone are misleading. The training sweep tested Z-sum above 0, 50, 80, 120, 200 or 400 and PCT strictly inside windows with lower cut 12, 17.25, 25, 32 or 36 and upper cut 39 through 48. It favored positive Z-sum and the highest upper cut in every geometry. The wider affine selected 32–48 and the 2B image fit 12–48. Reserved mean Dice then reached 0.775 versus 0.735, while mean symmetric edge distance worsened to 5.41 from 5.22 µm. The extended training curve at lower cut 17.25 flattens above 48. Broadening the window admits more specimen material and can obscure phase differences. Keep the original window for visual comparison and leave β segmentation open.

## Method and limitations

[Decisions D45–46](../DECISIONS.md) describe the data-dependent choices. The owner reports prior background and median subtraction and hot-pixel detection. Count positive pixels outside the DFXM crop. After inspecting the distribution, flag counts over 650. Layers 1, 41 and 42 have 3,950, 703 and 117,354 respectively. Report them separately. The wider affine gives original-window Dice 0.605 on these three. Treat 1–16 as diagnostic. Fit on the remaining 23 nonreserved, unflagged sections 17–48.

Start from the 2B image matrix. Use log Z-sum and a soft PCT weight given by the product of (48−I)/10 and (I−25)/10, each clipped to [0,1]. Reduce by averaging 2³ PCT voxels. Work on tomo3 planes 181–780. Retain pixels where the positive DFXM mask smoothed at 9 µm exceeds 0.30. Center each section and maximize pooled correlation with L-BFGS-B at 5, 2.5 and 1 µm Gaussian scales using approximate interpolated gradients. Rotations act about [251,325,261.5]. Both affine starts converge to the initial 8° and 20% limits. Widening the limits to 18° and 40% gives nearly identical optima from both starts and training correlation 0.517 versus 0.486. D46 selected the wider fit on training data.

The wider fit adds approximately (10.03, 0.60, −1.25)° in rotation-vector components, (−2.79, 4.59, 6.51) µm translation, (+4.41, +8.43, +4.36)% axis changes and lower-triangular shear coefficients (−0.015, −0.073, +0.270) after rotation. These parameters depend on the chosen factorization. The last term mixes rotated depth into Y. Check the DFXM section coordinate model, magnification and motor direction independently before interpreting any coefficient as physical.

Dice uses common finite coverage. Edge distance averages both directed mean nearest-edge distances in µm, ignoring the coverage rim. Internal correlation uses common support across all six PCT reslices in (25,60) intersected with DFXM support. Apply mask-normalized Gaussian smoothing at 1 and 6 µm and correlate the differences for log Z-sum and negative PCT clipped before negation to [33,53]. The mask depends on the candidates. This diagnostic differs from the 2B interior score. The separate depth control intersects support across the offsets as well.

## Reproduction and checks

[Commands](../../experiments/README.md#stage-2c). Local run `results/pct_registration/contrast-v1/` contains `fit.json`, `affine.json`, `wider.json`, `scores.json`, `contrast.h5`, `sensitivity.json` and `verification.json`. Use HDF5 dataset `wider` for the displayed candidate. Its T uses the 2B MATLAB one-based crop convention. The file contains all six reslices, common and core masks, log Z-sum and sweep grids. The diagnostic file has no phase assignments.

Checked 2B input digests and sampled all 48 sections of all six exports by independent regular-grid interpolation. Maximum absolute difference was 7.13e−6 intensity units at absolute tolerance 1e−5 and relative tolerance 1e−6. All 17 tests passed. DARLING CPython 3.11.15, NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0 and Matplotlib 3.11.2. The fit log records hashes and convergence. Two earlier fitting script revisions are preserved locally. First display drafts clipped RGB rounding overshoot of 1.9e−8 and trimmed the display extent. The full-frame versions explicitly clip RGB. Numerical volumes are unchanged.

The 2B checkpoint was published as [post-consolidation-2B](https://github.com/marcelchlupsa/DFXMproj2layer/tree/post-consolidation-2B) at 55bd3ab. Stage 2C is local. Pause here. Suggested review with Astra High concerns the physical origin of the affine terms and independent feature checks.
