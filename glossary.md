# TF57 dictionary

[Example angular maps](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/example_angular.png) · [Held-out comparison](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/heldout.png) · [Where the signal moves in the ccmth sweep](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57/row_sweep.png)

## Reading the two figures

**[Example angular maps](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/example_angular.png) ask what one detector bin sees.** At column 89, row 85, the first panel is the measured intensity as φ and μ change. The second adds up the intensity predicted from the layers. The bar chart shows how much each layer supplied to that prediction. Six layers contribute. The bottom panels show the three largest contributions on the same color scale. A layer can contribute to several bright spots, and several layers can contribute to one spot.

**[Held-out comparison](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/heldout.png) asks how well the prediction works across the detector.** Each point in the first three panels represents a detector location. Each brightness value sums the 352 reserved φ–μ settings. From left to right, the panels show the measurement, the prediction with uniform illumination, the prediction after adjusting row brightness, and the similarity of each bin’s angular pattern. Gray in the last panel means no measured test signal.

The example uses all 1,443 shared angles and was chosen near a bright area in the training data. The held-out figure uses a subset to test the model. Their scores answer different questions.

## The measurement

| Term | Meaning in this project |
|---|---|
| **TF57 / 8.1** | TF57 is the projection series. Scan 8.1 is its eighth energy setting, chosen for the closest ccmth match to the ex situ layers. |
| **ccmth** | Monochromator angle. Changing it changes the selected incident wavelength. At 8.1 it is 5.973240°, compared with 5.973836° in the layers. |
| **φ–μ map** | Hold a detector location and ccmth fixed. Plot the intensity at each pair of sample motor angles. Multiple bright regions may show different diffracting populations. |
| **Channel** | In the held-out comparison, one φ–μ pair at 8.1. In a ccmth sweep, an energy channel means a whole scan such as 5.1 or 8.1. |
| **Analysis bin** | A 4 × 4 block of saved detector pixels. The images use 256 × 256 bins. The top left is (0, 0), with column increasing rightward and row increasing downward. |
| **Projection** | The detector sees superposed diffraction from a volume illuminated by the box beam. One detector bin can receive signal from several depths. |
| **Layer / samz** | A thin illuminated section at a measured sample-stage height. The 48 complete layers are numbered 0–47 in increasing samz, about 5 µm apart. |
| **Z-sum** | In these figures, sum the selected φ–μ frames at each detector bin. The result is a brightness image. Summing over physical layer heights is a separate operation. |
| **Retained signal** | Intensity left after background subtraction, a 12-count threshold and the applicable mask. A zero can mean signal fell below threshold. |
| **Peak / centroid** | A peak is a local concentration of signal. A centroid is the intensity-weighted average position. With two separated peaks the centroid can fall in the gap. No peak separation was applied here. |

## How the layers predict TF57

| Term | Meaning in this project |
|---|---|
| **Forward projection** | Start with measured layers and calculate what TF57 should see at each detector location and φ–μ setting. |
| **Fixed column** | After one overall alignment, use the same layer coordinates at every height. |
| **Inclined path** | Change the sampled layer coordinates with height using the nominal scattering geometry. |
| **Registration** | Estimate how to align the acquisitions using their matching diffraction patterns. The fit allows a common shift and a shift that changes linearly with samz. |
| **Registered path** | Follow one TF57 bin back through the aligned layers. For each step of about 5 µm in samz, the sampled position moves about 0.18 bin left and 2.80 bins down in the layer images. See the [example ray](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/ray.png). |
| **Contribution** | The amount one layer adds to the predicted intensity after interpolation, exposure correction, stage-spacing weighting and scaling. A 39% contribution to a bin does not imply a 39% probability that a peak came from that layer. |
| **Coverage** | Whether the calculated path stays inside each measured layer image. A point can be inside the image and outside the diffracting material. |
| **Registration error** | Distance from the fitted shift to the shift with the strongest measured correlation. Similar-looking features can produce a large error. Layers 16–47 agree closely on held-out angles. Layers 0–15 remain uncertain. |

## Training and testing

| Term | Meaning in this project |
|---|---|
| **Shared angles** | The 1,443 TF57 φ–μ pairs that all layers can supply by interpolation within the endpoint tolerance. Unavailable settings are excluded. |
| **Training** | The 1,091 shared pairs used to estimate alignment and brightness scales. |
| **Held-out / test** | The other 352 pairs, reserved in blocks before fitting. The model must predict them without using their measured TF57 intensities to set its parameters. Nearby angular samples can still be correlated. |
| **Held-out layers** | A separate check. Twelve layers were excluded when finding the alignment. All 48 contribute to the intensity prediction. |
| **Residual** | Predicted intensity minus measured intensity. Positive means the model is too bright. |
| **Cosine similarity** | Compares the pattern of values. With these nonnegative signals, 1 means proportional patterns and 0 means no overlap or a missing prediction. Doubling all values leaves the score unchanged. A score of 0.700 does not mean 70% of peaks were recovered. |
| **Spatial / Z-sum cosine** | Do the bright and dark regions occur in the same places on the detector? The registered result is 0.521 before the row adjustment and 0.763 after. |
| **Local angular cosine** | At one detector bin, do the intensities rise and fall at the same φ–μ positions? The reported 0.700 averages these scores with greater weight on brighter measured bins. |
| **Global angular cosine** | Sum over the entire detector, then compare the two φ–μ patterns. This loses the location of the signal. |
| **Joint cosine** | Compare detector position and φ–μ together, retaining the relative brightness of different pixels. |

## Brightness and optics

| Term | Meaning in this project |
|---|---|
| **Vertical intensity variation** | Brightness changes with detector row. Causes can include the illuminated volume, sample shape, which orientations diffract, energy selection and the optics. |
| **Uniform weighting** | Apart from geometric, exposure and sampling factors, every layer is assumed to be illuminated and transmitted equally. One overall gain matches the training total. |
| **Row gain** | A multiplier learned separately for each detector row from smoothed measured and predicted training totals. A gain of 0.5 halves all predicted intensities in that row. The measurement stays untouched. |
| **Why row gain leaves local cosine unchanged** | Every φ–μ value in the bin is multiplied by the same positive number. Relative peak heights and positions stay the same. The Z-sum can improve even if a peak is still missing. |
| **Vertical strain gradient** | The inferred lattice spacing changes with row because the center of the ccmth response changes. A brightness correction cannot undo that shift. |
| **AOI** | Angle of incidence. Here we mean the direction of the diffracted ray relative to the objective axis. Distinguish it from the angle of the incident beam to the sample planes. |
| **Angular acceptance / pupil** | The objective transmits a limited range of ray positions and directions. The pupil is the effective opening that limits those rays. |
| **Vignetting** | Off-axis rays lose transmission as part of their distribution misses the usable opening. A change in the strongest ccmth setting can also dim a single scan even if the light transmitted across the sweep stays high. |
| **Flux normalization** | Scaling measured counts by incident beam intensity. No monitor correction was applied. Row gain is a separate adjustment to the model. |

[What the sweep says about the narrower section](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/height_and_ccmth.md) · [Full comparison](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/FINDINGS.md) · [Reconstruction methods](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/METHODS.md)

