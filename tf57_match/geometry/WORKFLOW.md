# TF57 registration, row gain and the α question

[Training flowchart](workflow.png) · [Layer-only projection](geometry_only.png) · [Offset check](offset_check.png) · [How a gap fills in](gap.png)

**The original registration fitted where signal lands. The optional row gain changed how bright it looks.** A geometry-only sum is sufficient to study how superposition hides gaps. Comparing individual projection pixels to their counterparts in the layers also requires the coordinate systems to agree.

## Which operations used 8.1?

| Output | Geometry and stage positions | Information learned from 8.1 |
|---|---|---|
| [New layer-only sum](geometry_only.png) | Use the nominal inclination, relative samz and layer 30 as the coordinate anchor. Show alternate axis assumptions. | None of the 8.1 intensities. Use its detector scale and obpitch from metadata. |
| Original fixed column | Keep the same layer coordinates at every height. | One translation in x and y, plus one overall intensity scale. |
| Original inclined path, called geometry in the code | Fix the magnitude of the row slope from geometry and set the horizontal slope to zero. | Choose the vertical sign and fit one translation in x and y, plus one overall scale. |
| Original registered path | Retain the metadata scale and measured heights. | Fit two common translations and two slopes with height, plus one overall scale. |
| [Optional row gain](../full/row_response.png) | Keep each model’s coordinates unchanged. | Learn an additional smooth brightness multiplier for each projected row. |

The earlier label **geometry** understated how much was fitted. Even the nominal inclined path used TF57 to choose which way rows moved and to locate the stack on the detector. No model gave each layer its own adjustable shift.

## Constructing the layer-only projection

The [new calculation](../geometry_only.py) reads the 48 cached layer signals and motor metadata. Each layer contributes its native 33 × 40 φ–μ sum, with the existing 12-count threshold and two-bin detector border mask. The sum uses the actual exposure and local samz spacing. It has no fitted gain. The units are retained counts/s times µm of sampled stage height. This quantity has no absolute photon calibration.

With a 6.5 µm pitch, 2 × 2 hardware binning, a 2× objective and 4 × 4 analysis bins, the transverse sampling is 1.83905 µm per bin. Assuming obpitch gives 2θ, the layer row spacing is 5.94084 µm in the layer plane. Let d be samz in µm relative to layer 30. For a layer bin (x, y), the first panel uses

    X = x
    Y = 127.5 + 0.999171 (y − 127.5) − 0.517096 d

The row scale is the ratio of the sines of the projection and layer scattering angles. The slope magnitude is cos(2θ_projection) divided by the transverse sampling. A 4.992 µm height step moves a fixed layer point by about 2.58 projected bins. Following a fixed projection pixel back through the stack reverses that motion.

The layer reference sets an arbitrary origin. The negative sign follows the direction shown in the earlier comparison, which was selected using training data. To expose that dependence, the script calculates both vertical signs. It also calculates each with zero horizontal drift and with both signs of relative samx motion. The +samx version assumes that a positive motor displacement maps directly to increasing columns. The recorded 14.03 µm excursion would amount to 7.63 bins if that assumption holds. The original registered model fitted 8.36 bins of horizontal travel without using samx as a predictor.

The projection file (local only) stores all six variants on a padded grid. All conserve the input depth integral to within floating-point precision. The displayed common crop contains over 99% of the integral in each panel. The arrays use the bin labels in coordinate, with array index equal to label + 96. The layer_contributions array is for z_minus_x_fixed.

These images predict relative morphology in a layer-based frame. An absolute overlay on TF57 also needs the detector origin, axis signs and how the sample and detector motors map into the image. The optics and detector positions changed between acquisitions. The native 1,320 layer settings also differ from the 1,443 interpolated settings used in the original test. The historical scores below do not apply to these new images.

## How the original training worked

Training here means numerical optimization of a few parameters. There was no neural network, phase labeling or peak fitting.

1. **Match the angles.** Put each layer onto the measured TF57 φ–μ grid by bilinear interpolation. Keep 1,443 settings shared by all 48 layers, allowing a 0.001° tolerance at the angular limits. The layer ccmth stays about 0.000596° above 8.1.
2. **Reserve a test set.** Group the 41 × 40 angular grid into 5 × 5 blocks. With zero-based angular indices i and j, reserve a shared setting when (floor(i/5) + 2 floor(j/5)) modulo 4 is zero. This leaves 1,091 training and 352 test settings. They are angular pairs within 8.1. Separately, exclude layer indices 1, 5, 9, …, 45 from fitting the motion. Thus 36 layers determine alignment and 12 provide an additional check.
3. **Build a shift score for each layer.** At one training angle, each bright layer bin and each bright TF57 bin suggest a possible displacement between them. Add the square root of the product of their intensities at that displacement. Repeat across matching angles, dividing by the square root of the product of total layer and TF57 training signals. Smooth this displacement map with a Gaussian of standard deviation 1.6 bins. The search spans ±140 bins on each axis. Square roots reduce the influence of a few very bright samples.
4. **Fit one path across the stack.** At each trial path, read the correlation score at the predicted displacement for each of the 36 layers and maximize their mean. The optimizer uses the full score maps. It never forces each slice onto its individual maximum. The coarse search checked both row directions and camera reversals. The reported transforms retain camera orientation. Translations were refined with Nelder–Mead. The registered model then used L-BFGS-B and interpolated score maps to refine both translations and slopes. Bounds were ±12 bins about the nominal translations and ±0.10 and ±0.12 bins/µm about the nominal horizontal and vertical slopes. These were exploratory limits.
5. **Freeze the coordinates and sum all 48 layers.** Each layer bin contributes to up to four neighboring projection bins by bilinear weights. Correct for exposure, multiply by the local samz spacing, and sum over height. The original comparison drops contributions beyond the detector. One global gain per model equals measured training total divided by predicted training total. The 12 layers omitted when estimating motion contribute to this sum and gain.
6. **Test on the 352 reserved angular pairs.** Compare the Z-sums, per-bin angular patterns and joint intensities. Separately compare each fitted shift to the strongest correlation on those angles. Adjacent angles can be correlated. A competing correlation maximum may indicate ambiguous signal even when the physical shift is correct.

The original models use d relative to TF57 samz, −522.106 µm, instead of layer 30. The numbers below are forward shifts relative to the detector center in analysis bins. The common row scale 0.999171 is applied separately.

| Original model | Column shift | Row shift |
|---|---|---|
| Fixed column | +15.534 | −55.156 |
| Nominal inclination | +15.914 | −31.874 − 0.51710 d |
| Registered | +13.981 + 0.03563 d | −29.343 − 0.56174 d |

[Angular sampling and deposition](../projection.py) · [Correlation scores](../align.py) · [Optimization](../registration.py) · [Forward projection and scoring](../evaluate_stack.py)

## Was the extra fit necessary?

The fit went beyond the metadata for the whole stack. The algorithm did not switch it on for weak layers. The useful distinction is the precision needed for the question.

| Comparison with held-out correlation maximum | Nominal inclination plus alignment | Fitted inclination plus alignment |
|---|---:|---:|
| Median discrepancy, layers 16–47 | 1.93 bins | 0.51 bins |
| Maximum discrepancy, layers 16–47 | 4.51 bins | 1.05 bins |
| Median discrepancy, layers 0–15 | 73.08 bins | 76.46 bins |
| Local φ–μ similarity, whole prediction | 0.523 | 0.700 |
| Z-sum similarity, whole prediction | 0.461 | 0.521 |

For gross shape I would use the layer-only sum. For angular matching at individual pixels the additional slope fit helped even where the signal was strong. Both paths missed the strongest held-out correlations in layers 0–15. Fitting extra motion did not recover their missing intensity. The layer 16 boundary was noticed after scoring. The mismatch measures disagreement with signal features, not displacement from known physical landmarks.

[Plot](offset_check.png) · Per-layer errors (local only) · Saved test scores (local only) · [Plotting and checks](../registration_guide.py)

## What uniform weighting means for α

Uniform illumination in this model leaves differences in measured diffraction intact. A dark layer bin contributes zero, and a bright bin contributes its measured signal with the geometric and exposure factors. There is no step equalizing total layer intensity or filling dark regions inside a convex hull. If α displaces the diffracting phase, some of its effect can already be present in the input layers.

The [row-gain sensitivity test](../row_response.py) separately sums predicted and measured training signals across each detector row, smooths both profiles with an eight-bin Gaussian, adds 1% of the maximum smoothed prediction to both, and takes their ratio. It rescales the gains to preserve the training total. This multiplies every angle at a given row by the same positive number. It changes no positions and leaves the relative angular pattern at each pixel intact. A smooth variation in α fraction could be partly absorbed by that multiplier along with illumination and energy selection. Keep the original intensities for phase analysis.

### A concrete example

In the [gap sequence](gap.png), I selected a visible dark patch in layer 30. At relative bin (114, 152), layer 30 contributes zero retained signal. Layers 27, 28 and 32–37 contribute in the nominal projection. Thus the bright projected pixel can conceal a gap. The example illustrates superposition. Its position was chosen for illustration and its phase is unknown.

### Proposed direction for C · D12 for discussion

The primary target is to infer α from projection data. A useful first observable would be the **fraction of the sampled material path that lacks detectable diffraction from the selected phase**. Several different arrangements in depth can give the same projected deficit.

- Estimate the specimen boundary in each layer. Treat the convex hull as a first envelope. Check concave boundaries and avoid counting exterior space as internal material.
- Within that envelope, retain the negative space as candidate α, with separate flags for possible voids, weak signal, limited angular or ccmth coverage and threshold sensitivity. Use independent phase or pore contrast for validation if available.
- Project the candidate missing path length and the total in-material path length separately using the same geometry. Divide only where the latter is supported. This permits a narrow section and a high candidate α fraction to have different interpretations.
- Predict that proxy from projection data alone and test on untouched spatial regions. Compare 8.1 with the full ccmth sweep. Preserve amplitude information and keep row gain out of the primary estimate. A normalized angular similarity by itself can miss a loss of diffracting volume.
- Report a candidate path fraction until phase specificity is established. Assigning depth or separating α from pores requires additional evidence.

This supplements [the roadmap](../../roadmap.md), [D11](../height_and_ccmth.md) and [the comparison](../full/FINDINGS.md). No phase segmentation, α fraction estimate or new C experiment was run.

