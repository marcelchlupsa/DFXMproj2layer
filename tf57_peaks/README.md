# TF57 8.1 · Keeping multiple angular populations

**B1–B3 pilot · 2026-12-16** · [Roadmap](../roadmap.md) · [Decision history](../decisions.md)

**Recommendation for review.** Keep the uncapped DARLING detections as candidates and keep their original intensities. Use weighted Gaussian fits to test competing decompositions. The current automatic component-count rule merges pairs that the fitter can resolve. Neither method establishes physical grain, phase or depth identity.

Start with [one pixel in detail](example.png), [all 12 pixels](panel.png), [the synthetic controls](controls.png) and [threshold and gain sensitivity](stability.png).

## What changes when we keep every peak?

At **P01, column 89 and row 85**, 61 angular samples survive the cut. DARLING finds seven domains. The Gaussian mixture selects two components. The whole-distribution COM is (2.9351°, 12.8939°). The two DARLING rankings give different answers.

| Ranking | Domain in the figure | Center (φ, μ) | Highest assigned sample | Assigned sum |
|---|---:|---|---:|---:|
| Tallest sampled point | 2 | 2.718°, 12.568° | 413.25 | 770.375 |
| Largest integrated signal | 4 | 2.889°, 12.791° | 280.25 | 1,303.625 |

All seven add to 4,501.125 counts. Keeping the largest alone would retain 29% of this bin’s signal. The sampled-height and assigned-sum winners also differ at P03 and P05. All seven P01 centers have counterparts within 0.021° at both alternative thresholds. The [original layer example](../tf57_match/full/example_angular.png) used a restricted angular grid and rates per second. Six contributing layers there do not imply six angular peaks here.

## B1 · Fixed pixel panel

[Preprocessing](preprocessing.png) · Panel locations and COM (local only) · Input data (local only) · [Extraction code](panel.py)

The 12 detector locations were selected for variety before comparative fitting. P01 and P02 are neighbors, P03–P04 are strong, P05–P06 span broad angular ranges, P07–P08 border the sweep mask, P09 reaches the motor boundary, P10–P11 are weak and P12 is empty at 8.1 at the nominal threshold. All are inside the saved full-sweep mask. The panel is deliberately small and unrepresentative of the entire field.

The input is scan08.h5 (local only) at ccmth 5.973240075°. Each sample is a 4 × 4 mean of saved detector pixels, stored in eighth-count units. Divide by eight, subtract each frame’s median estimated from every 13th flattened bin, then subtract each bin’s median from every seventh sorted frame. Keep corrected signal ≥12 counts. The unthresholded means, estimated background, signed corrected values, threshold mask, measured φ–μ coordinates, exposure, COM and covariance are retained. All 19,680 panel samples reproduce the saved signal (local only) exactly. There are 348 positive samples, and P12 has undefined COM. No monitor normalization or row gain was applied to measured input.

## B2 · What passed and what failed

Real-pixel results (local only) · [Model code](models.py) · [Benchmark code](benchmark.py) · Masked predictions (local only)

| Result | Single Gaussian | DARLING | Weighted mixture |
|---|---:|---:|---:|
| Rows in the measured catalog | 11 | 65 | 29 |
| Detections with fewer than three winning cells | 0 | 16 | 1 |
| Median relative error on the fitted grid | 0.899 | 0.305 | 0.703 |
| Median relative error on masked samples | 0.928 | 0.783 | 0.855 |
| Median adjacent residual product, normalized | 0.286 | −0.112 | 0.140 |
| Original centers matched within 0.05° at both alternative cuts | 8/11 | 62/65 | 16/29 |

Medians exclude the empty measurement. Lower relative error is better. The large masked-sample errors show that detailed shapes remain difficult to predict. Residual correlation near zero indicates less coherent structure at one grid step. These scores measure angular shape prediction. Segmentation alone can assign every observed count without predicting a new sample.

### Methods and interpretation

- **Single Gaussian** uses one intensity-weighted mean and covariance for every nonempty distribution. Its center is the full COM.
- **DARLING 2.0.0** uses native local-maximum climbing on retained samples. The requested peak limit equals the actual number of labels for that bin. The script checks native feature sums and means against direct integration of each label. It keeps one-cell regions and flags weak support. Native segmentations have no fitted amplitude or Gaussian integral. To evaluate shape prediction, a separate Gaussian proxy uses each domain’s measured moments and total.
- **Weighted mixture** fits full-covariance 2D Gaussians by expectation maximization using the measured angular coordinates and retained counts as weights. Zero cells have no fitting weight. They enter the shape error. Try 1–8 components up to the occupied cell count. Try a deterministic weighted-spread initialization and a second seeded randomized one for each K above one. Neither requires a separate maximum for each component. The minimum standard deviation for Gaussian surfaces is 0.055°. Stop when the change in mean weighted log density falls below 10⁻⁷ or at 120 iterations.
- **Component choice is experimental.** The score is −2 n L + (6 K − 1) log(max(2,n)), where L is mean log density weighted by retained intensity and n counts occupied cells. This BIC-style penalty is invariant to rescaling the weights. It is a heuristic for thresholded bins. All 11 selected fits converged. Of 141 saved trials, 26 reached the iteration limit. Different starts selected different counts at four locations. A ceiling of four changed P04 from six to four. Raising the ceiling to ten left all selections unchanged.
- **Scoring** uses the Euclidean norm of the residual divided by the norm of measured signal. The adjacent statistic sums one-step horizontal and vertical residual products and divides by twice the residual energy. The predictive test masks each cell once in three interleaved groups using (φ index + 2 × μ index) modulo 3. Each method is fit afresh on the other cells. Its predicted surface is rescaled to the training total before scoring the missing cells. The original background estimate and threshold are fixed. Neighboring angles are correlated and masking can disrupt discrete connectivity. This is a separate test from A3’s 352 angles.
- **Sensitivity** uses cuts of 8, 12 and 16 counts. Only three pixels per multi-peak method have identical counts at all three cuts. P12 gains two detections at 8 counts. Minimum-distance one-to-one matching to the original centers shows which persist. The catalog records distances up to 0.15°, with absent matches marked NaN. The stricter 0.05° summary is descriptive. It does not penalize extra detections at the alternative thresholds. Smoothing the native label search at σ = 0.65 grid cell reduces the number of domains from 65 to 54. Original counts supply their intensities.

### Synthetic controls

[Control figure](controls.png) · Truth and noisy samples (local only) · All scores (local only) · [Generation code](controls.py) · Two-component diagnostic (local only)

Nine cases each have eight independent noise realizations with half-step sampling offsets on the measured grid. Add Gaussian noise with σ = 1.9 counts and round to eighth-count precision. The measured panel’s robust noise estimate is 1.85 counts. The simulations do not cover beam drift, non-Gaussian detector artifacts or all realistic peak shapes. Apply identical cuts of 8, 12 and 16. The main score at 12 counts requires the correct count and one-to-one centers within 0.15° of truth. The noise case succeeds with zero detections.

- Correct cases out of 72 were 32 for a single Gaussian, 55 for DARLING and 40 for the automatic mixture. The eight blanks were correctly empty for every method. These counts describe this test suite only.
- Both multi-peak methods correctly ranked the broad, high-integral peak and the narrow, taller peak in all eight trials. Their mean absolute center error was about 0.002° and their mean relative absolute assigned intensity error about 6.9% against noiseless in-grid component sums.
- DARLING split one symmetric peak in eight trials. Both multi-peak methods kept the skewed single and the truncated edge single in all trials. The edge center was biased by about 0.062° despite correct counts. Both missed the shoulder and the 0.14° pair.
- DARLING separated both the 0.48° and 0.28° pairs in all eight trials each. At 0.28° its mean center error reached 0.040° and intensity error 24.8%. The automatic mixture chose one component for every such pair. **When given K = 2**, the fitter located both centers within 0.05° in all 16 trials. This diagnostic uses the known count. It isolates model selection as a weakness and cannot justify forcing two components on measured data.

### With and without row gain

[Comparison by pixel](stability.png) · Rates and original A3 gains (local only)

The saved A3 gain multiplies the existing registered prediction at a given row. Applying it to the measured peak data would change the effective threshold. We preserved the observations and tested the two prediction variants on the same panel.

On A3’s original 352 test angles, the sum of absolute per-pixel brightness errors divided by measured total falls from 0.926 to 0.647. Eight pixels improve, three worsen and one is unchanged. At P08 a measured 214 counts/s faces a prediction of 458 without gain and 953 with gain. Positive row scaling leaves local angular cosine unchanged wherever defined. These selected pixels are an exploratory check. The full-image [A3 comparison](../tf57_match/full/heldout.png) is the broader reference.

Assume no voids per D13. Missing diffraction still depends on angular acceptance, energy setting, orientation, threshold and material path length. Preserve both gain conditions for future α validation. No α fractions, peak depths or persistent spatial associations were inferred here.

## B3 · Reading the catalog

HDF5 catalog (local only) · Flat peak table (local only) · [Writer](catalog.py) · [Reader and tests](verify_catalog.py) · Check results (local only)

The acquisition group contains the B1 panel. Each of single, darling and mixture has an analyzed mask, 65,537 offsets, counts, flags and a peak table for the 256 × 256 detector. An unassessed location and an empty assessed location both have zero-length slices. Check analyzed first. The three methods are alternative descriptions. Never add their rows together.

```python
import h5py

with h5py.File("tf57_peaks/catalog.h5", "r") as h:
    g = h["darling"]
    pixel_id = 85 * 256 + 89
    if not g["analyzed"][pixel_id]:
        raise LookupError("Outside the measured panel")
    start, stop = g["pixel_offsets"][pixel_id:pixel_id + 2]
    peaks = g["peaks"][int(start):int(stop)]
    print(peaks[["id", "center_deg", "sample_max", "assigned_sum"]])
```

- IDs are fixed within this revision, independent of brightness ranking. Re-fitting needs a new revision and explicit correspondence. Native labels give hard assignments and mixtures store fractional assignments. The sampled maximum is the largest **assigned** sample. Support counts cells where the component wins the largest share. Every retained detection is preserved. Model alternatives and selection status live under diagnostics/mixture_trials.
- The model integral is the continuous Gaussian area in counts × deg². Assigned sums are discrete observed counts. Covariance describes angular width. Statistical center errors, individual ccmth centers and strains are unavailable and remain NaN. Threshold displacements are sensitivity checks. The association table stays empty until B4 or C is released.
- The read-back test matched every raw input against the saved 8.1 acquisition, checked all 105 IDs, and verified zero, one and many peaks plus a virtual neighboring rank swap. Background + assigned samples + discarded signal recovers the binned input exactly. The independent smooth surface + shape residual + background + discarded signal closes within 5.7 × 10⁻¹⁴ count. Exact bookkeeping does not establish physical accuracy.

### Reproduction

Use the separate project DARLING environment with project-local caches. Outputs are created exclusively. Use a fresh sibling directory containing the Python sources if repeating the run. Run panel.py, controls.py, benchmark.py, catalog.py, verify_catalog.py, gallery.py and scores.py in order. With isolated Python, add that source directory to sys.path before running controls.py so its local models module is available. All other entry points set their own path or require no local imports. This batch reads project files only.

**Review point.** Decide how to challenge merges and false splits before any full-field pass. B4 and C remain unreleased.

