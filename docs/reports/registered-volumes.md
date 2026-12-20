# Work Package A · Registered PCT and TF57 layer volumes

[MATLAB workspace](../../results/pct_registration/registered-a-v1/TF57_PCT_DFXM_registered_isotropic.mat) · [Matched sections and overlay](../../results/pct_registration/registered-a-v1/sections-v2.png) · [Fine-pitch demonstration](../../results/pct_registration/registered-a-fine-v2/TF57_PCT_DFXM_registered_isotropic.mat)

The principal export is **451 × 451 × 934** in MATLAB [Y,X,Z] order at **0.65 µm** isotropic pitch. It uses full tomo3 Y and X and one-based Z planes **65–998**. The first voxel center is (0, 0, 41.60) µm relative to the first full-tomo3 voxel center. The acquisition verification established the nominal 0.65 µm pitch from the historical workspace. The precise reconstruction provenance and absolute calibration remain open. The 51 × 51 × 40 fine-pitch demonstration uses **0.459761869 µm**, the recorded nominal DFXM column step. It shares the same physical origin convention. Neither export changes the underlying DFXM sampling of 0.460 × 1.485 µm in-plane and 4.950–5.027 µm between layer centers.

## Geometry and source fidelity

Use [Stage 2D.2](stack-without-shear.md) model C. Its saved row-vector transform maps one-based XYZ on the historical PCT crop to excursion-corrected DFXM coordinates. The crop Z offset into full tomo3 is 349. The linear block already includes the native pitch ratio. Model C uses a proper rotation, translation and independent scales (+4.39%, +8.75%, +4.25%). The transform applies to coordinates whose section-specific correction has already been added. For inverse sampling on the PCT lattice, map each destination center through that matrix, convert to native DFXM units and subtract the interpolated TF57 section shift once using the corresponding measured samz height. No refit or additional motor correction was used. The endpoint shift is (+15.37, −62.26) µm in column and row. About 9.62 µm landmark RMS reflects fit disagreement on those picks. The correction and scales are effective specimen-specific quantities. See the [excursion comparison](stack-displacement.md).

Read the preserved tomo3 and registration Z-sum arrays and verify their array digests. The processed redo holds 48 Darfix map files and matching Z-sum NPYs. Each squeezed NPY is row-column in Python, exactly matching the cached Z-sum at the corresponding layer. HDF5 COM and RGB also follow detector row-column order. Original map angles and key axes remain in degrees. The export uses a rectangular PCT region covering the transformed legacy registration region and the bounding rectangles of finite angular or positive-signal source pixels on every layer, padded by 16 native PCT voxels and clipped to full tomo3. It includes detector coverage beyond the old 201 × 501 crop and retains the exterior, including places where either modality lacks support.

## MATLAB fields and masks

All volumetric scalar fields align on the same voxel centers. Masks are logical, PCT intensity and its edge score are single, and the two angular COM channels are double to retain the source values. The optional RGB volume is uint8. The workspace contains:

| Variable | Content |
|---|---|
| voxelSize_um, voxelPitch_um | Scalar and XYZ vector |
| pct.int, pct.valid | Nominal-pitch tomo3 samples directly copied, with finite-sample mask |
| pct.betaScore, pct.beta | Corrected 4C.4c edge score and threshold ≥0.50 |
| pct.betaBinary | Strict historical window 17.25 < intensity < 42 on native PCT |
| dfxm.muCOM, phiCOM | Nearest measured layer and nearest in-plane pixel, in original degrees. A finite COM can occur outside mosaicity validity. |
| dfxm.zsum, beta, positiveSignal | Unlogged Z-sum and historical positive-diffraction support. Bilinear Z-sum uses neighbors within the nearest pixel's support class on that same layer. This keeps the positive mask identical to the nearest native Z-sum mask. |
| dfxm.valid, diffractionValid, mosaicValid, comFinite | Detector and measured-height coverage, original nonblack finite mosaicity mask, intersection of that mask with finite COM, and finite-COM mask respectively |
| dfxm.nearestLayer, distanceToLayer_um | One-based acquired layer index and absolute distance to its center in native DFXM height units. Outside stack coverage index is zero and distance is NaN. |
| dfxm.colorKey, colorKeyPhi_deg, colorKeyMu_deg, colorKeyPhiLim_deg, colorKeyMuLim_deg | Original Darfix key and shared limits. In the source file the angular-axis dataset labels are swapped. Exported names refer to the physical axes and channel order is [φ,μ,RGB]. |
| dfxm.mosa | Derived [Y,X,Z,RGB] using the original key, global linear normalization, floor and clamp. Invalid mosaicity is black. |
| dfxm.historicalLabel, historicalMask, historicalMaskCoverage | Nearest cropped historical map_in2 labels, matching comp_in support, and its crop coverage. Label zero outside coverage is undefined. The historical segmentation procedure was unverified. |
| registration, provenance | Matrices, measured heights and corrections, positions and crop, conventions, methods, hashes and software versions |

At finer pitch only, PCT intensity and edge score are trilinear and phase masks use nearest native PCT labels. On both grids the angular lookup avoids mixing adjacent angular populations or crossing invalid measurements. Out-of-stack scalar intensities and angles are NaN. The display between measured sheets is a nearest-sheet representation with no extrapolation beyond the first and last sheet centers. Absence of diffraction supplies no α assignment.

The PCT scorer uses the [corrected phase-core implementation](phase-path-correction.md), width 1.375 and path cost capped at 12, with the established β and α core intensity intervals 34–40 and 44–50. The score is a contrast-based candidate β indicator. It is not a calibrated probability. Use a 12-native-voxel halo when scoring a slab. Every graph step costs at least one, so a path outside that halo cannot contribute within the capped budget. A representative split slab agrees exactly with one unchunked calculation. Thresholding uses that score without reference to DFXM.

Keep layers 1, 41 and 42 as acquired. They contain 16,191, 26,049 and 144,930 positive detector pixels respectively. Layer 42 is particularly affected by widespread signal. The source mosaicity validity mask and positive mask agree for these processed data. Finite COM alone covers more pixels. The reconstructed lookup matches original floating-point RGB everywhere except one pixel on acquired layer 29, with maximum absolute channel difference 0.00135 on the [0,1] scale. Exported colors round to 8 bits per channel.

## Reproduce and verify

From the repository root, use the explicit DARLING environment and approved processed folder. Choose fresh run names. Use `--pitch-um` to select a different pitch for the main export. The fine demonstration uses the same resampling on a bounded subvolume. The pre-option producer is retained locally as `export_registered_stack_used.py` for exact provenance. The intermediate HDF5 is also local and can be reused for MATLAB packaging independently of the Python export. The Python manifest identifies stage inputs and their checksums. About 189.98 million destination centers are processed in bounded slabs.

```powershell
$py = '.\.venv-darling\Scripts\python.exe'
$out = 'results/pct_registration/registered-a-v1'
$fine = 'results/pct_registration/registered-a-fine-v2'
& $py -I -B experiments/export_registered_stack.py $out --processed $processed --fine-out $fine
& matlab -wait -batch "addpath('experiments','examples'); pack_registered_stack('$out'); view_tf57_registered('$out/TF57_PCT_DFXM_registered_isotropic.mat','$out/sections-v2.png');"
& $py -B -m unittest discover -s tests
```

Run [the example](../../examples/view_tf57_registered.m) from MATLAB to display physically matched top, middle and bottom sections, including a registration overlay. The preview uses Z = 208.0, 308.1 and 407.6 µm in the fixed PCT frame. MATLAB reconstructed the stored RGB exactly on all three sections.

```matlab
addpath('examples')
matPath = fullfile('results','pct_registration','registered-a-v1', ...
                   'TF57_PCT_DFXM_registered_isotropic.mat');
load(matPath, 'voxelSize_um','voxelPitch_um','pct','dfxm','registration','provenance')
view_tf57_registered(matPath, [])
```

MATLAB R2025b writes both workspaces via native v7.3 save and reopens each to check dimensions, masks, sampling metadata and classes. The Python exporter checks every native PCT sample after reopening the staging file. Model C agrees with the earlier coordinate implementation at 1e−10 voxel tolerance and with 9,867 saved reserved-layer reslice values to 7.63e−6 intensity units. The maximum inverse round-trip discrepancy was 3.41e−13 in the checked detector-index and height coordinates. All 48 layers contributed to the 72,546,517 covered destination centers. All 105 tests passed. Direct comparison of the finished MAT intensity against tomo3 confirmed exact equality. The main MAT file is 1,098,190,161 bytes. The local verification-v2.json records its SHA-256 and coverage counts. The primary scientific limitation is the sparse sheet spacing and uncertain cross-modal registration. These arrays support figure preparation. Quantitative orientation gradients along the stack, phase truth and subgrain statistics require separate validation.
