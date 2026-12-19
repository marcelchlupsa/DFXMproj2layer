# Two-subgrain mosaicity and geometric mixing · 2026-12-19

[3D mosaicity PNG](../../results/synthetic/volume-v1/figures/volume.png) · [Interactive view](../../results/synthetic/volume-v1/figures/volume.html) · [Gradient comparison](../../results/synthetic/volume-v1/figures/correction.png) · [3B.4 evidence](s05-budget.md)

## Reading the volume

Open the standalone HTML in a browser. Drag to rotate, move the separation slider to inspect the interface and select a point on the projected map to trace its ray. The gap is for display. Changing the scattering ratio changes the projected angular centroid while preserving the true grain colors and geometry. The initial view shows the combined tilt with equal yield. The selector includes all six 3B.3 planes.

The analytic solid extends between the outer sampled positions, 30 µm across U, 10 µm across v and 100 µm along the outgoing ray t. The row offset v is perpendicular to the ray in the scattering plane. It differs from sheet height H. Only three v positions were sampled numerically. The view evaluates the known plane between them. The true step is U = 0.2 t + 0.274928 v in centered ray coordinates. The left and right panels below the solid use different vertical axes.

The colors encode the two angular centers of the close 30/31 templates. The [existing Darfix key convention](active-benchmarks.md) uses μ horizontally and φ vertically, with HSV saturation 40, original motor origin and independent min–max limits. A is green (μ 12.60045°, φ 4.28480°) and B is magenta (μ 12.36624°, φ 4.40020°). The same key covers the whole-map center of mass (COM). White represents equal integrated signal. The min–max range maximizes contrast for this pair and should be held fixed when comparing displays. These angles describe the model's orientation coordinates, without measuring peak spread or a full crystallographic orientation.

## What can be subtracted?

Take the vector q = (φ, μ) and the integrated B signal share w. In a mixed region the full angular COM is q = (1 − w) q_A + w q_B. Along a detector coordinate x the product rule gives

$$
\partial_x q=(1-w)\partial_x q_A + w\partial_x q_B
             +(q_B-q_A)\partial_x w.
$$

The last term is the shift from exchanging signal between populations. It can be predicted when the centers and changing shares are independently constrained. For adjacent samples the exact finite difference uses endpoint averages for both the center separation and the weights. Subtract signed components before taking any norm. The result is a weighted average of the two within-population slopes. It cannot identify either slope separately.

For the uniform slab with nonzero along-ray slope s, transverse row coefficient c, thickness T and constant yield ratio r,

$$
f=\mathrm{clip}\left(\frac12+\frac{U-cv}{T|s|},0,1\right),
\qquad w=\frac{rf}{1+(r-1)f}.
$$

Inside the overlap, ∂w/∂U = r / [T |s| (1 + (r − 1) f)²] and ∂w/∂v = −c ∂w/∂U. Outside the ramp the mixing derivative vanishes. The numerical check differences the clipped predictions at the actual endpoints, including intervals across a ramp edge. The parallel and flat controls have a physical step and are excluded. At r = 1 and width 20 µm the predicted U slopes are +0.10071 and −0.20439 mrad/µm in φ and μ, with magnitude 0.22785 mrad/µm.

## Numerical comparison

The [gradient check](../../results/synthetic/volume-v1/check.json) reads stored 3B.4 COM values and predicts weights from the plane equation. Across four mixing planes, four template pairs, three ratios and both detector directions the maximum residual norm is 3.95 × 10⁻¹³ mrad/µm or less (tolerance 10⁻¹⁰). The following peak magnitudes use the central row of the combined tilt and the close pair.

| True yield ratio | Original COM | Exact geometry and ratio | Assume equal yield | Substitute 5 µm sheet shares |
|---:|---:|---:|---:|---:|
| 0.5 | 0.4446 | <10⁻¹² | 0.2167 | 1.519–2.050 |
| 1 | 0.2278 | <10⁻¹² | <10⁻¹² | 0.987–1.187 |
| 2 | 0.4446 | <10⁻¹² | 0.2167 | 1.519–2.050 |

Units are mrad/µm. The final column reports the range of peak residuals over eight sheet offsets. Even with the correct ratio, differencing the step-like sheet shares introduces sharp artifacts. The ideal cancellation is a consistency test with known inputs. Inferring w directly from the same COM with fixed centers would remove genuine motion along the orientation separation by construction.

The strain-gradient investigation also used a forward prediction. Here the term depends on the specific boundary, local profiles, yields and visibility. A single global slope cannot correct the image. Never subtract this term from a dominant-peak switch or a cell reassignment within a detected peak. Preserve discontinuities, differentiate associated observations with stable support, and flag unresolved mixtures. A geometric correction would need independent validation of the weights and their uncertainty before considering the [projection-specific GND model](../INTEROPERABILITY.md).

## Verification

The [commands](../../experiments/README.md#synthetic-volume-and-gradient-check) create a numerical report, signed arrays and a [figure manifest](../../results/synthetic/volume-v1/figures/manifest.json). Both project environments use Python 3.11.15. NumPy 2.4.6, h5py 3.16.0, Matplotlib 3.11.2, Darfix 7.1.1 and colorstamps 0.1.3 were used. All 40 tests passed, including known common drift, distinct within-population slopes and clipped transitions. The viewer logic was smoke-tested in V8 with simulated controls for all planes, rotation, separation, picking a ray, yield and reset. Browser layout and pointer behavior remain unverified. No experimental correction or GND conversion was applied.
