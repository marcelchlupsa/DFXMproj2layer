# CuAlMn TF57 projection | DARLING 2.0.0

Open **TF57_maps.png** first. **TF57_sweep.png** shows all eleven intensity maps with common scaling. **TF57_diagnostics.png** shows how the apparent strain varies with detector row. The data describe a 2D projection sampled along three motor axes. There is no real-space depth reconstruction.

## Reading the data

**TF57_DARLING.h5** contains full-field 256 × 256 maps in raw detector orientation. Index [y,x] covers raw rows 4y through 4y+3 and columns 4x through 4x+3. No image registration, flux normalization, flat-field correction or optical gradient correction was applied.

- `phi_deg`, `mu_deg`, `ccmth_com_deg` are the intensity-weighted centers. `covariance_deg2` uses the same motor order. The motor grid is [3,11,41,40] with axes [coordinate,ccmth,phi,mu]. Moment widths measure the spread of signal and may include multiple orientations.
- `integrated`, `maximum` and `hits` describe retained intensity and frame count. `ccmth_profile` is [y,x,11]. `motor_intensity` sums all detector bins whereas TF57_profile.csv uses only valid bins.
- `relative_microstrain` uses the Darfix GUI reference. `interior_microstrain` additionally masks possible truncation and is preferred. Values are relative to this sample and reflection. No absolute lattice parameter or stress-free state was inferred.
- **TF57_row_diagnostic.h5** is a separate sensitivity check. Its residual subtracts a line fitted to per-row medians with the Theil–Sen estimator. Treat the residual as a visualization of local variation only.

## Processing

The input is the master HDF5 in `data/CuAlMn_nov2025_remount\CuAlMn_nov2025_remount_energy_mosa_quenched_tf57_proj_redo`, opened read-only. Only 1.1 through 11.1 are used. The .2 groups contain auxiliary readings. 12.1 is a short count. The energy and wavelength fields do not track the ccmth sweep.

1. Read the pco_ff virtual detector, preserving measured phi and mu_center per exposure. Undo alternating mu direction by sorting each row. Average 4 × 4 pixels and round to 1/8 count. scanNN.h5 stores these values multiplied by eight, plus the original frame indices, motor coordinates and monitors.
2. Subtract a frame median estimated from every 13th flattened detector bin, then a per-bin median over every seventh sorted frame within each scan. Keep values ≥12 counts (roughly six background standard deviations). scanNN.npz is the sparse [1640,65536] signal matrix. Weak diffuse signal can be lost.
3. Require at least eight hits over three or more ccmth positions, integrated signal ≥300, maximum ≥40 and connected area ≥12 bins. Run DARLING moments on each selected pixel's complete 11 × 41 × 40 distribution. Independently verify centroids by sparse matrix multiplication.
4. For strain, take the midpoint of the highest of 100 equally spaced histogram bins of valid ccmth centroids weighted by integrated intensity, rounded to five decimals. Apply the Darfix linearization 10⁶ × radians(COM − reference) / tan(radians(reference)). The interior mask requires less than 10% signal at ccmth endpoints and less than 10% on the phi/mu perimeter, with the strongest ccmth plane away from the endpoints.

## Reproduction

Run from the project root with the DARLING interpreter and project-local caches. Use a fresh copy of the scripts with an empty tf57 output folder for a new run. The -I flag prevents local filenames from shadowing Python modules.

```powershell
.\.venv-darling\Scripts\python.exe -I tf57\bin_scan.py
.\.venv-darling\Scripts\python.exe -I tf57\signal.py
.\.venv-darling\Scripts\python.exe -I reconstruct_tf57.py --output moments_intermediate.h5
.\.venv-darling\Scripts\python.exe -I tf57_results.py
.\.venv-darling\Scripts\python.exe -I tf57_diagnostics.py
```

The intermediate file uses a temporary median reference. Use **TF57_DARLING.h5** for the final mode-referenced result.
