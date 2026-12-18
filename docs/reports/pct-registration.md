# PCT to DFXM registration · 2026-12-18

## Recommendation

Use the **fixed-pitch landmark fit** as the provisional reference. It reduces leave-one-out RMS by 53%. Retain the image fit for inspection of internal structure. It improves contrast agreement while increasing disagreement with the 15 manual pairs. Absolute accuracy needs independent landmarks.

[Four overlays](../../results/pct_registration/v1/overlays.png) · [Validation](../../results/pct_registration/v1/validation.png) · [Matrices and scores](../../results/pct_registration/v1/registration.json) · [Pair errors](../../results/pct_registration/v1/landmarks.csv) · [Native reslices](../../results/pct_registration/v1/registered.h5). These links require the local, ignored run.

| Diagnostic | Saved transform | Fixed pitch | Image fit |
|---|---:|---:|---:|
| RMS at the 15 pairs, µm | 23.13 | 10.16 | 12.23 |
| Leave-one-pair-out RMS, µm | 25.12 | 11.89 | — |
| Mean valid PCT coverage | 59.9% | 92.5% | 93.1% |
| Full-frame correlation | 0.315 | 0.470 | 0.488 |
| Correlation on shared coverage | 0.259 | 0.401 | 0.425 |
| Dice overlap | 0.333 | 0.518 | 0.523 |
| Interior correlation | 0.007 | 0.101 | 0.193 |

Each landmark fold starts from the remaining 14 matches. The image fit inherits all 15. Image rows are arithmetic means over 11 reserved native layers, with the same full source volume for all transforms. The saved transform applied to its original crop has zero coverage on layers 1–11 and no usable window on reserved layer 12. The full-depth replay separates this crop loss from the effect of the transform.

## Recovered MATLAB path

In the approved processed directory, `preliminary_PCT_DFXM_reg.m` loads `preliminary_2x_zsum.mat` and `preliminary_segmentation.mat`. Its companion MAT workspace contains `P2`, `Reg2`, `dfxm`, `pct` and pitches. The independent Python replay reads these three workspaces. The original driver clears the workspace and requests interactive picks, so it was inspected statically. Its final visualization block is commented out.

1. MATLAB uses `log(1+zsum(550:750,200:700,:))`. The native 201 × 501 × 48 array has nominal XYZ pitches (0.459762, 1.485209, 5) µm. Nearest-neighbor resizing to 649 × 501 × 522 reproduces the saved values within 9.54e−7, below the 2e−6 tolerance.
2. `imresize3(tomo3,size(round(tomo3.*dxP/dx)))` rounds intensities inside `size`, leaving the dimensions unchanged. The saved PCT is exactly `tomo3(:,:,350:1030)`, 451 × 451 × 681. Each nominal PCT voxel spans 0.65 / 0.459762 = 1.413775 DFXM grid intervals. A unit-scale rotation in index coordinates misses that factor.
3. In `ex_situ_batch`, `pick_corresponding_points3d_gui.m` lines 508–524 give native one-based XYZ coordinates. `register_corresponding_points3d_2.m` lines 206–301 fit the right PCT picks to the left DFXM picks. `apply_landmark_registration.m` confirms the direction. Arrays index [y,x,z]. Row vectors obey `[x y z 1] PCT_crop @ T = [x y z 1] DFXM_isotropic`. Full tomo3 z equals crop z + 349. The earlier `tomo3_reg_onto_2x.mat` and `isotropic_zsum_and_tomo.mat` are separate records.
4. The replay uses a proper Kabsch rotation and Nelder–Mead fit with equal pair weights and axis scales [1,2,4]. Saved positions and unweighted RMS (50.311605 grid intervals) agree within 1e−10. An independent refit differs by at most 2.41e−6 intervals at the picks, below 1e−4. The µm conversion uses the nominal DFXM target grid. The saved transform distorts physical scale.

## Refinement and limitations

The corrected fit imposes the nominal pitch ratio and starts from the saved rotation, recentered at the picks. Both candidates are rigid in physical coordinates up to DFXM resize rounding. The image fit adds one rotation about [251,325,261.5] and one translation. L-BFGS-B limits each rotation-vector component to ±6° and each shift to ±15 µm. The final adjustment is (5.00, 4.30, −1.52)° and (3.02, 1.96, 7.65) µm. All three scales converged.

The MATLAB visualization suggested 17.25 < PCT < 42. We use this as a contrast window. Fitting averages 2³ PCT window voxels, smooths PCT and each native DFXM plane at 6, 2.5 and 1.2 µm, then maximizes correlation over 37 sections. Performance uses trilinearly sampled original intensities before windowing. Native centers map to the resized grid by `(i+0.5)*new/old+0.5` for zero-based i.

- [D42](../DECISIONS.md) reserved one-based layers 4, 8, 12, 16, 21, 25, 30, 35, 40, 45 and 48. They contain no saved DFXM picks. Neighboring sections can share features. This is a within-specimen check.
- Full-frame Pearson correlation compares log Z-sum with the binary window, counting uncovered pixels as window false. Shared coverage restricts that test to finite samples for every transform. Dice compares positive Z-sum and the window. The image fit improves full-frame correlation on 9/11 layers, losing on 30 and 48. Dice improves on 7/11.
- Interior Pearson correlation compares log Z-sum with negative PCT intensity where all three PCT values lie between 25 and 52 and smoothed DFXM support exceeds 0.30 (Gaussian sigma 8 rows and 26 columns). This exploratory mask depends on all fits. Interior correlation improves on 8/11. Neither the outline nor the contrast window establishes phase identity.
- The proposed 35 keV far scan has four Nabu virtual volume headers, plain and three Paganin settings, each 1538³ with 0.648713 µm pitch. Each points to a missing payload. The pitch is consistent with the nominal 0.65 µm. The scan, Tomwer history, processing choice and crop that produced `tomo3` remain unverified. No raw data processing was necessary.

## Depth and lateral coverage check

All 15 PCT picks stay in the original grid. The matrix includes the pitch ratio. Transforming the picks with the corresponding voxel-center offset and adjusting the translation agrees to 2e−13 target intervals. No MATLAB workspace was rewritten.

For each candidate, inverse-map the eight corners of the 501 × 649 × 522 DFXM grid and add 349 to the PCT depth. The fixed-pitch fit needs one-based tomo3 planes 285–677 and the image fit needs 264–675, rounding outwards. The fitting slab 210–769 covers both. The original 350–1030 crop would retain only 84.20% and 82.12% respectively of the summed native DFXM crop intensity across all 48 layers. The full volume retains 99.9985% and 99.9981%. Remaining out-of-bounds centers are lateral. The native registration rectangle spans 298.53 µm along Y and tomo3 spans 293.15 µm.

The DFXM crop contains 98.61% of the whole-frame Z-sum. The owner attributes the excluded signal mainly to noisy layers and reports background subtraction, median subtraction and hot-pixel detection during preprocessing. These observations do not establish phase boundaries. Retain the crop and keep noisy sections separate in subsequent comparisons.

## Reproduction and review

See the [experiment commands](../../experiments/README.md#pct-registration). Local `results/pct_registration/v1/` includes source identities and hashes in `provenance.json`, Fortran-order array digests in `arrays.json`, fitted checks in `baseline.json` and software and product hashes in `checks.json`. CPython 3.11.15, NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0 and Matplotlib 3.11.2 were used. A list indexing error in the first scoring pass was corrected before the successful fit and export.

The local HDF5 file stores [layer, row, column] arrays of size 48 × 201 × 501. Use `log_zsum`, `original_crop`, `original_extended`, `fixed_pitch` and `image_refined`. PCT datasets carry their own T and preserve NaN outside the source. Read LZF compression with h5py. This diagnostic file is separate from the proposed PolyProc2 exchange.

All 13 tests passed. Independent regular-grid interpolation across all sections agreed to 6.71e−6 intensity units on the sampled grid (absolute tolerance 1e−5, relative 1e−6). All exported full-depth correlations matched the fitting report to 1e−7. Review layers 8, 21, 30 and 45 and check new corresponding features across depth before selecting a production transform. Material segmentation and attenuation remain deferred.
