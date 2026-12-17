# TF57 8.1 and the 2× ex situ layers

**A2 and A3 · 16 December 2026 · Full-stack review**  
[Roadmap](../../roadmap.md) · [Decision log](../../decisions.md) · [Coordinate conventions and methods](../METHODS.md) · Acquisition inventory (local only)

**The fitted inclined path best predicts the local angular signal.** Its held-out φ–μ similarity averages **0.700**, compared with **0.0435** for a translated fixed column and **0.523** for a path set by the nominal scattering geometry. The strongest evidence comes from layers 16–47. Assigning a depth to a particular projection peak remains an open question.

Start with the [held-out comparison](heldout.png), the [example path](ray.png) and the [angular signal along that path](example_angular.png).

## What was compared

Use TF57 redo 8.1 at ccmth 5.9732401° and the 48 complete 2× layers at 5.9738364°, with ffsel = −60. The layer folder names say 10x. The detector metadata, physical scale and selected stage sequence identify the intended 2× stack. The ccmth difference is −0.0005963°. No interpolation across ccmth, strain correction or monitor normalization was applied.

The 48 layers contain 63,360 frames. Each sampled 33 × 40 φ–μ positions. The last partial acquisition has 342 frames and 343 encoder values and was excluded. Layer indices here run from 0 to 47 in increasing **samz**. The suffixes start again after layer 40. Layer table (local only) maps every index to its original folder.

The 2048-pixel detector was binned 2 × 2 to 1024, then averaged in 4 × 4 blocks to 256. With a 6.5 µm native pitch, a 2× objective and geometric magnification 14.13775, one analysis bin spans 1.83905 µm across the image and 5.94084 µm along a layer row. The latter assumes obpitch represents 2θ. The 48 stage positions run from −625.179 to −390.621 µm with a median step of 4.992 µm.

Of 1,640 TF57 angles, 1,443 are supported by every layer using the 0.001° endpoint tolerance. They contain 98.36% of the retained 8.1 signal. The split is 1,091 training channels and 352 held out in angular blocks. The same split was used for every model. Angular interpolation can correlate adjacent samples. All results refer to thresholded signals with a two-bin detector border removed.

## A2 · Where the projection samples the layers

For a native layer bin (x, y), let d be its layer's samz in µm minus the TF57 stage position of −522.106 µm. The fitted position in TF57 is

    X = 141.48145 + (x − 127.5)             + 0.035634 d
    Y =  98.15728 + 0.999171 (y − 127.5)  − 0.561738 d

Coordinates are zero-based bin centers. Positive Y points down. The transform preserves detector orientation. It estimates a single translation and two linear changes with stage height. The nominal magnitude of the row slope is 0.517096 bins/µm. The fitted magnitude is 8.6% greater. A typical 4.992 µm step shifts a fixed layer point by +0.178 columns and −2.804 rows. The inverse path for a fixed projection bin moves the other way.

The fitted horizontal motion over the stack corresponds to 15.37 µm. The recorded samx changes by 14.03 µm. The scales are similar, but the relation between motor and detector axes needs independent calibration. The fitted transform can absorb stage motion, magnification and geometric error.

### How well the positions transfer

The motion fit used 36 layers. The remaining 12 were withheld by index before fitting. Every layer enters the forward sum. For the test, each layer independently votes for a translation using spatial correlation within matched held-out angles. The error is the distance between its strongest vote and the fitted translation. These are image-based checks. No independent material fiducials were identified.

| Group | Within 3 analysis bins | Median error | Largest error |
|---|---:|---:|---:|
| All 48 layers | 32/48 | 0.72 bins | 108.06 bins |
| 12 layers excluded from the fit | 8/12 | 0.75 bins | 108.06 bins |
| Layers 16–47 | 32/32 | 0.51 bins | 1.05 bins |
| Layers 0–15 | 0/16 | 76.46 bins | 108.06 bins |

The split at layer 16 is descriptive and was observed after scoring. All 48 layers were retained. Layers 16–47 run from samz −545.319 to −390.621 µm. At lower samz the strongest held-out vote falls 62–108 bins away. Competing features can win when little of a given layer is visible in 8.1. These errors cannot establish a physical jump in specimen position.

A second check fitted motion and gain on one side of TF57 and tested on the opposite side using the held-out angles. Columns 124–131 were a buffer. Both directions reproduced the same 8 successes and 4 failures on the 12 omitted layers. Across all heights the two inverse paths differ by at most 1.39 bins, or 3.36 µm after applying the two layer scales. This measures sensitivity to the training region, not absolute accuracy.

[Registration plot](registration.png) · Held-out offsets (local only) · Training offsets (local only) · Opposite-side results (local only) · Opposite-side offsets (local only)

### Coverage and one example

TF57 columns 21–255 and rows 31–149 have all 48 inverse path centers inside the layer field, before applying the TF57 border mask. That rectangle contains 96.70% of the retained shared-angle signal. Outside it, at least one sampled center leaves the unmasked layer field. The [coverage figure](coverage.png) and coverage statistics (local only) use this strict center criterion. The separate coverage map in comparison.h5 uses fractional deposition and spacing weights. Neither quantity establishes how much material lies beyond the first or last scan.

The example at **TF57 column 89, row 85** was chosen from the smoothed training image. As samz increases, its inverse position goes from layer bin (78.69, 56.38) to (70.33, 188.25). All 48 centers are in view. **Six layers, 34–39, contribute retained intensity**, spanning −455.51 to −430.52 µm. Layers 36, 35 and 37 supply 39.3%, 20.6% and 16.1% of the modeled sum respectively. These shares describe the forward model. They do not identify which physical domain supplied any measured peak.

At this bin, the model gives 2,861 retained counts/s compared with 9,003 measured over the shared angular grid. The two angular distributions have cosine 0.720. The example includes training angles and illustrates the path. Use the separate held-out statistics for performance.

[Path through the layer stack](ray.png) · [Measured and modeled φ–μ maps](example_angular.png) · Per-layer angular data (local only)

## A3 · Can the layers predict TF57?

Each model integrates the same layer intensities with local samz spacing and exposure correction. It uses bilinear spatial deposition and angular interpolation. The initial model assumes uniform illumination and attenuation. One gain per model matches the training total. No detector-dependent fitting enters the three primary predictions.

| Held-out comparison | Fixed column | Nominal inclination | Fitted inclination |
|---|---:|---:|---:|
| Z-sum cosine | 0.255 | 0.461 | **0.521** |
| Local φ–μ cosine, weighted by measured intensity | 0.0435 | 0.523 | **0.700** |
| Joint detector and angle cosine | 0.028 | 0.281 | **0.381** |
| Angular cosine after summing over the detector | 0.841 | 0.841 | 0.841 |
| Predicted / measured total | 0.957 | 0.957 | 0.957 |
| Absolute Z-sum error / measured total | 1.527 | 1.049 | 0.980 |

A cosine of 1 means proportional signals. Summing over the detector almost entirely hides the choice of path. The local comparison reveals whether the right angular intensities reach the right pixels. The fitted model also leads in both opposite-side tests, with local cosines 0.669 on the left and 0.684 on the right.

### Why brightness remains a problem

The registered prediction puts **52.0%** of its held-out intensity in rows 128–255. The measurement puts **11.9%** there. The first 16 layers contribute 36.3% of the full shared-angle prediction, despite weak validation at those heights. The near-correct global total therefore hides large spatial errors.

As a sensitivity test, the measured and predicted training row totals were each smoothed with an eight-bin Gaussian standard deviation. A common floor equal to 1% of the maximum smoothed prediction was added before taking their ratio. The resulting row gains were scaled to preserve the training total. This raised the registered held-out spatial cosine from **0.521 to 0.763** and the joint cosine from **0.381 to 0.608**. The local angular cosine remains **0.700**, as multiplying the whole angular vector by one positive scale preserves its shape.

The gains are empirical. The acquisitions differ in slit opening, lens selection and ccmth. Vertical energy selection, illumination, finite beam width, attenuation and real material variation can all affect row brightness. This comparison cannot separate them or prove a ray-tracing origin for the strain gradient. No calibrated beam profile, optical blur, extinction or energy-dependent ray correction was available. The uniform result remains the primary prediction.

[Held-out comparison](heldout.png) · [Shared-angle Z-sums](zsums.png) · [Angular maps and residuals](residuals.png) · [Row sensitivity](row_response.png) · Row gains (local only) · Sensitivity metrics (local only)

## Data and verification

- Layer volume (local only) contains native and registered Z-sums and the weighted contribution of each layer. The registered slices use TF57 detector coordinates. They represent the forward model, not a reconstructed sample volume inferred from 8.1 alone. The inside mask records lateral coverage for every path.
- Comparison arrays (local only) contain the masks, maps, offsets and inverse coordinates. For a TF57 bin (X, Y), read path_x[:, X] and path_y[:, Y] together with z_um. Sparse prediction (local only) has 1,640 φ-major, μ-fast rows and 65,536 detector columns in row-major order. Apply the union of train and test to distinguish unsupported channels.
- Primary metrics (local only) and verification results (local only) record the fitted parameters, scores, and data checks. An independent sum over the layer volume reproduces the registered sparse Z-sum to a relative absolute difference of 1.61 × 10⁻⁷. A separate one-bin footprint calculation reproduces the example spectrum and its layer contributions.
- The [methods](../METHODS.md) describe the base calculation. After evaluate_stack.py --full, run figures.py --full, path_view.py --full, [volume.py](../volume.py), [example_ray.py](../example_ray.py), [spatial_check.py](../spatial_check.py), [row_response.py](../row_response.py), [test_maps.py](../test_maps.py) and [verify_full.py](../verify_full.py) on a fresh output set. The downstream steps use only the project caches. All eight PNGs passed file checks. The held-out comparison is checked by its own script.

## Roadmap and decision supplement

**D08 · A2 acquisition choice, accepted.** Use the 5 µm, ffsel −60, 2× stack and samz heights. The 1 µm series and the partial terminal scan are excluded. The full results here supersede the six-layer pilot and the previous pause checkpoint.

**D09 · A2 registration, for review.** Prefer the fitted inclined path for interpreting the observed correspondence. Treat layers 0–15 as unresolved. Keep the observed split separate from any future preselected validation rule.

**D10 · A3 forward projection, for review.** The first pre-peak comparison is complete. Preserve the uniform prediction and keep the empirical row weighting as a diagnostic. Resolve the illumination and energy-selection ambiguity before interpreting brightness as evidence for layer populations.

**Stop for discussion under D07.** No multi-peak fitting, peak association or depth assignment was run. The peak-level part of A3 depends on a later release of B2 and B3.

