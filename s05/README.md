# S05 at three detector resolutions

[Motor positions](grid.png) · [Intensity profiles](profiles.png) · [P05 at the same aperture](angular.png) · [Individual pixels inside P05](detail.png)

## Motor positions

Read the actual phi and mu_center arrays for 8.1 and layers 26–34. Each first μ sweep increases, then the sweeps alternate direction. Sorting the frames by increasing μ within each φ row reproduces the original cached motor arrays exactly. Ten scans (local only) · All 13,520 measured positions and frame indices (local only)

| Axis | TF57 8.1 | Layers 26–34 |
|---|---|---|
| μ | 40 points, 10.4494–14.3495°, step ≈0.1000° | 40 points, 10.5494–14.4494°, step ≈0.1000° |
| φ | 41 points, 1.5008–5.5008°, step ≈0.1000° | 33 points, 1.7004–5.3006°, step ≈0.1125° |

Layer μ indices 0–38 correspond to projection indices 1–39 after sorting. For each layer φ row we compared all these μ values with the nearest projection φ row. The maximum discrepancy was 0.000129° or less. Only five of 33 φ rows per layer fall within 0.001° of a projection φ row. The previous projection operator interpolates in measured angles, with 0.001° boundary tolerance. Its shared mask is exactly projection φ indices 2–38 and μ indices 1–39. This gives 1,443 comparison points, including the original 352 reserved settings. No angular averaging or extra one-step correction was applied.

## Spatial comparison

The saved 1024 × 1024 images already contain the acquisition's 2×2 detector binning. Here 1×1 means one saved pixel. Every run uses rows 392–411 and columns 8–1015 in those images. The analysis arrays are 20 × 1008, 10 × 504 and 5 × 252. The window of nine layers is fixed at 26–34 around the previous S05 intensity-weighted median of 30. That center comes from the earlier comparison across all angles. This is a diagnostic with a reused test mask, without independent selection of the center.

For both measured and source images, average in the detector plane only. Reuse the original per-frame background estimate, then estimate the pixel baseline at the requested resolution from every seventh sorted exposure. The original 4×4 projection rounding is retained for its control. The same registered physical transform maps bin centers at each resolution, including subpixel deposition. The original exposure, samz spacing, global gain, optional smoothly interpolated row gain and absence of monitor normalization carry through. No refitting.

The original 12-count cutoff is also tested at each resolution. For the main comparison scale it with the measured background standard deviation in saved columns 32–159 of the projection. Rounded cutoffs are 42, 23 and 12 counts for 1×1, 2×2 and 4×4 respectively. The same cutoff applies to each layer. This approximate noise adjustment can suppress real weak peaks.

## Results

Scores for both thresholds and gain conditions (local only). The local cosine is the measured-intensity-weighted mean of angular cosines per detector bin on the reserved angles. A missed prediction scores zero. The matched-area column averages both distributions back onto the old 4×4 footprints after thresholding and projection.

| Bin | Cutoff | Local cosine | Matched area | Predicted / measured, uniform | With row gain |
|---|---:|---:|---:|---:|---:|
| 1×1 | 42 | 0.673 | 0.722 | 0.589 | 1.086 |
| 2×2 | 23 | 0.710 | 0.738 | 0.528 | 0.974 |
| 4×4 | 12 | 0.755 | 0.755 | 0.497 | 0.917 |

At 4×4 the nine layers retain 97.16% of the full stack's predicted test intensity. The earlier 48-layer cosine was 0.764. At 1×1 the fixed 12-count cutoff passes 3.92% of the background samples and scores 0.404. At 2×2 the same cutoff passes 0.068% and scores 0.707. Finer bins are more sensitive to noise and errors in the position of a path. The transform came from the coarser grid. This test cannot separate those effects completely. Row gain moves the total intensity closer to the measured level, but the sum of absolute spatial errors increases at both finer resolutions for the adjusted thresholds.

Native DARLING catalog (local only) lists all peaks detected separately in the measurement and the summed prediction. Label indices are local to each map. The measurement includes its full angular grid, while the predicted maps have only shared support. The labels do not establish source depth. The three bin HDF5 files retain individual layer contributions as stacked sparse matrices ordered by layer then detector position. Measured and summed peak rates conserve their respective intensities. The 4×4 measurement and all nine individual contributions passed comparisons to the earlier cache.

For reproduction in a fresh sibling directory, use the project DARLING interpreter with the script directory on the import path and project-local caches. The extraction and motor audit scripts take an explicitly authorized acquisition root. The comparison, plots, detail and grid scripts use project files. See [roadmap](../roadmap.md).

