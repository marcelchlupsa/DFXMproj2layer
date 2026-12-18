# TF57 decision log

**2026-12-17** · [D24 onward and the index of distributed decisions](docs/DECISIONS.md) continue this historical record. See D15 and D25 for the later DARLING choice.

Updated 2026-12-16 · [Roadmap](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/roadmap.md)

**Accepted** records an agreed direction. **Proposed** awaits review. **Open** identifies a choice that needs evidence. Code observations describe the installed versions. They do not authorize experiments.

## D01

**Accepted · 2026-12-16 · A1 — Use TF57 redo 8.1.**

The user selected 8.1 as the primary projection for comparison with the ex situ mosaicity scans. Its measured ccmth is 5.973240075° in the TF57 profile (local only). The layer setting is approximately 5.97384°. The difference is about −0.00060°, or 0.19 of the 0.0032° sampling interval. Keep this offset visible in registration and intensity comparisons. A1 is closed. No interpolation or new scan selection is planned.

The energy-resolved midlayer scan 6.1 provides a same-setting cross-check at approximately 5.97384° near the layer 30 position. Confirm registration independently. Exclude the already processed ISO energy scans.

## D02

**Accepted · 2026-12-16 · A2–A3 — Test correspondence by forward projection.**

First establish how each projection pixel samples the layer volume. Evaluate a weighted line of sight and its uncertainty against the simple column hypothesis. Predict the observed angular distribution from registered layers before attempting depth inference. Keep independent regions for evaluation.

## D03

**Accepted · 2026-12-16 · B1 and B3 — Retain all experimentally supported peaks.**

Keep a variable number of detections per pixel alongside the input and whole-distribution moments. Store sampled height, fitted amplitude, summed intensity and model integral separately. Peak order is a display choice. Persistent IDs carry identity. The [proposed HDF5 layout](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/roadmap.md#b3--proposed-hdf5-layout) is a starting design. File format details, quality thresholds and confidence calibration remain open.

A narrow, tall peak can have less integrated signal than a broad, lower peak. Retain both and allow either ranking to be reproduced. Preserve the detection count before any cap and flag possible truncation. A fitted Gaussian component is a candidate explanation for a signal. It does not by itself identify a physical domain.

## D04

**Proposed · 2026-12-16 · B2 — Compare Gaussian mixtures with DARLING native segmentation.**

Gaussian mixtures are the preferred candidate for separating overlapping diffraction populations. First compare them with native segmentation and a single Gaussian on a limited panel. Keep angular coordinates and preprocessing comparable. Use signal intensity as a weight when fitting binned motor coordinates. Define how background and zero-valued bins enter the fit.

Test whether adding a component improves predictive accuracy and reproducibility. Check for false splits in asymmetric single peaks and sensitivity to smoothing, sampling, starting parameters and allowed peak count. A shoulder may lack a separate local maximum, so include an initialization that can challenge a single seed. Decide the component selection rule after reviewing these tests.

### Installed code observations

Checked locally on 2026-12-16. These findings apply to the listed code paths. They distinguish how a fit is computed, what is saved and what a map displays.

**Darfix 7.1.1**

- The rocking-curve options (local only) default to one Gaussian. With a one-peak limit, the splitter passes through the full signal. This does not perform a multi-peak search followed by selection of a winner.
- In multi-peak mode, gmm.py (local only) seeds from local maxima, uses intensity-weighted expectation–maximization and divides intensity among components by responsibility. Mixture weights influence which candidates survive. The rocking-curve fit (local only) refits the components and sorts the returned fits by descending fitted amplitude. The Gaussian formula (local only) defines this as model height.
- Parameter maps (local only) can retain a peak dimension. The widget (local only) displays index zero for a multi-peak map. The fitted signal sums successful component estimates. The strain task (local only) retrieves or computes a COM map. Selecting the first fit for display does not imply that every downstream map uses only that peak.

**DARLING 2.0.0**

- properties.peaks (local only) handles one, two or three motor dimensions per detector pixel. It optionally thresholds and smooths the data. Each nonzero sample follows the highest-valued neighbor uphill until it reaches a local maximum or an existing label. Each sample receives a single domain label.
- For each domain it accumulates intensity-weighted coordinates and covariance, the sampled maximum and its position, integrated signal and support size. The feature code sorts by descending sum_intensity and keeps up to k domains per pixel, with k = 3 by default. The older gaussian_mixture function delegates to peaks. This path uses discrete segmentation. Gaussian mixture fitting estimates fractional membership for overlapping components.
- The previous TF57 calculation used [whole-distribution moments](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/reconstruct_tf57.py). The midlayer [strain calculation](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/midlayer/render.py) used the ccmth mean after angular summation. Neither provides a catalog of individual φ–μ peaks.

## D05

**Open · 2026-12-16 · B4 — Grouping and dimensionality.**

Within one pixel, retain candidate components and record any proposed merge as a reversible grouping. Across pixels, link observations without erasing their individual parameters. Test whether crossings and changes in brightness preserve identity. Permit uncertain links and discontinuities.

Use 2D φ–μ fitting as the proposed first test. Evaluate spatial context in (x, y, φ, μ) separately. A 3D (φ, μ, ccmth) fit would use additional measurements and should be reported separately from the 8.1 result. At a single ccmth setting, component-specific energy centroids and axial strains are unavailable.

## D06

**Accepted direction · 2026-12-16 · C — Validate depth associations against layer observations.**

A projection peak may have support at several depths. Keep all plausible associations, flag incomplete coverage and report disagreement. Use the layer observations for validation after freezing projection-only predictions. Potential depth reconstruction remains conditional on evidence from C1 and C2.

## D07

**Accepted · 2026-12-16 · Project control — Release a few tasks at a time.**

Planning and discussion are separate from experimental release. The [roadmap](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/roadmap.md) lists the next proposed batch. Keep the Darfix and DARLING environments separate. Follow AGENTS.md (local only) for all filesystem and image handling.

## Updating this record

Append a dated entry when a decision changes. Reference the earlier ID, the evidence, the affected roadmap items and the review outcome. Keep the old entry so that results can be interpreted against the choices in force when they were produced.
