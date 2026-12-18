# Active TF57 benchmarks

The [experiment commands](../../experiments/README.md) use the preserved products under data/legacy-stage-0b4/. The output directory for this run is `results/strain_gradient/active-benchmarks-v1/`. It contains two PNGs, three JSON summaries, logs and a provenance manifest with input, code and output hashes. All seven input hashes match the Stage 0B.4 inventory.

| Check | Result |
|---|---|
| S05 layer support | 2,674 projection detections, 1,740 eligible peaks, 1,354 eligible secondaries and 1,168 supported secondaries (86.26%). Compared the ID and eligibility, brightest and support flags for every peak. All matched the historical catalog. |
| TF57 projection strain | −3.47752 µε per saved detector pixel, based on 180 row medians with at least 15 valid 4 × 4 bins per row. The fitted change is −2,490 µε over 716 pixels. The median absolute row residual is 35.49 µε. |
| Midlayer strain | −0.15839 µε per saved detector pixel over 134 rows and 532 pixels. The fit changes by −84.26 µε with a median absolute row residual of 91.17 µε. With the stricter endpoint mask, the slope changes sign to +0.01226 µε per pixel. |
| Scan 8.1 mosaicity | ccmth 5.9732400747°, 41 φ by 40 μ settings and 13,680 detector bins with positive retained signal. The output uses Darfix 7.1.1's HSV colour stamp, with μ on the key's horizontal axis and φ on its vertical axis. |

The secondary-peak comparison uses the saved S05 strip at layers 24–36 and the historical sampled-height definition of a primary. It recomputes the overlaps and support decisions from detector footprints and angular assignments. The result describes this eligible subset. See the [historical D21 result](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_hidden/README.md).

## Centered aperture comparison

For uniform lattice spacing, Bragg's law gives a fractional wavelength shift of approximately `cot(theta) * delta(2theta) / 2`. A centered aperture at distance `L` makes the chief ray angle vary in magnitude by about `p / L` per saved detector pixel, where `p` is the object-plane pitch. Combining them gives

```text
apparent slope magnitude [microstrain / saved pixel] = 1e6 * p / (2 * L * tan(theta))
```

Using 0.459762 µm for `p`, 330.3 mm for `L` and 18.017274° for the full scattering angle gives 4.38994 µε per pixel. The observed TF57 slope magnitude is 79.2% of that estimate. The fit implies 0.04523° of full-angle change over 716 pixels. The centered aperture predicts 0.05710°. The dashed line uses the observed slope direction and shares the fitted value at the middle of the panel so the figure compares slopes.

The original estimate substitutes the objective motor distance for the uncalibrated characteristic distance. The figure below updates the geometry while preserving both original maps and the benchmark above.

## TF57 gradient summary

The [renderer](../../experiments/render_tf57_strain.py) writes `tf57_strain_summary.png`, the standalone perspective comparison `tf57_acceptance.png` and `summary.json` in `results/strain_gradient/tf57-strain-v2/`. The JSON records settings, totals, fit parameters, software and SHA-256 digests. See the [run instructions](../../examples/README.md#tf57-gradient-summary). Both PNGs passed read-back checks. Input digests and all original numerical fields match v1. Six unit tests passed.

The same box beam, cylinder, objective and detector appear in each view. Each detector uses the corresponding measured Z-sum on the shared crop and intensity scale. Orange brackets span the first saved bin centers reaching 10% and 90% of cumulative valid intensity from the top. The cylinder bands use the inverted positions within the crop. Ray paths illustrate the geometry with exaggerated angles and compressed lengths. These bands do not measure the aperture, identify a unique depth or separate optical effects from local orientation and strain.

| ccmth | 10th, 50th and 90th percentiles in saved rows | Illustrated cylinder region |
|---|---|---|
| 5.95084° | 681.5, 793.5, 849.5 | Upper |
| 5.96684° | 317.5, 489.5, 673.5 | Middle |
| 5.98284° | 201.5, 309.5, 401.5 | Lower |

The sample incidence angle is relative to the crystal planes. At the objective the ray direction is compared with the optical axis. Numerical aperture describes the cone of directions accepted from a point. See [Poulsen et al. (2021)](../literature/Poulsen2021JApplCryst.pdf), PDF page 2 (journal p. 1556). The model uses no acquisition-specific numerical aperture.

Each panel shows the background-suppressed sum over 41 φ × 40 μ positions without monitor normalization. The common crop shows all retained signal there. Totals use the full valid mask. The shared display transform is log(1 + Z/25) capped at the pooled valid 99.8th percentile. All 11 angles and totals matched TF57_profile.csv within 1e−9° and 0.001 counts. Integrated intensity agreed within 1e−6 relative tolerance. The archived ccmth centroids and 5.96603° reference reproduced interior strain within 1e−8 µε.

Under [D35](../DECISIONS.md#d35--tf57-gradient-figure--2026-12-17), the thin-objective distance is 330.3 mm / cos(18.017274°) = 347.332 mm. The pitch stays 0.459762 µm per saved pixel assuming both longitudinal motor distances project onto the same axis. Use matching units for pitch and distance in the equation. The measured slope is −3.47752 µε/px versus −4.17467 predicted (83.30% in magnitude). The optical sign assumes no subsequent vertical flip. The 4.01 mm difference between obz and obx × tan(2θ) remains unresolved.

Each subtraction removes only the slope about saved row 511.5. The 12,810 interior bins and ±1,600 µε display limits are shared. Refitting 180 row medians yielded zero within 1e−10 µε/px after empirical subtraction and +0.69715 µε/px after model subtraction. Empirical removal can also erase real specimen trends. Neither residual is a calibrated specimen strain map.

See [Poulsen et al. (2021)](../literature/Poulsen2021JApplCryst.pdf), PDF page 10 (journal p. 1564, Eq. 46) for the characteristic optical distance and PDF page 11 (p. 1565, §6.2) for image inversion. The private PDF is available locally.

## TF57 angular overlap

The [illustration](../../experiments/render_tf57_overlap.py) separates the kinematic angular distribution from the objective response. For a given reflection, the spacing change to first order is the strain projected onto the plane normal. Differentiating Bragg's law gives δ(2θ) ≈ 2 tan θ (δλ/λ − δd/d). Assuming fixed monochromator order and spacing, δλ/λ ≈ cot α δα, where α is ccmth and angle changes are in radians. The mean 2θ shift s for fixed d is relative to scan 6.1 for illustration. Its endpoints are approximately ±0.847 mrad. This origin has no strain-reference meaning.

At projected height h above the axis, the ray to the lens center has angular offset −h/L. For outgoing offset u and a rigidly translated profile, integrate D₀(u−s) A(u+h/L) over u. Substituting v = u−s gives the convolution of D₀(−v) with A evaluated at s+h/L. A spatially varying distribution requires local profiles. A fixed orientation may also move out of the rocking scan. The schematic assumes adequate angular coverage and incoherent intensity addition. See [Poulsen et al. (2021)](../literature/Poulsen2021JApplCryst.pdf), PDF pages 10–11, Eqs. 46 and 53–55, for the positional shift and full forward model.

The model uses two Gaussian components of relative heights 1 and 0.43 at −0.06 and +0.20 mrad with standard deviations 0.145 and 0.085 mrad. The Gaussian objective response has standard deviation 0.165 mrad. These are illustrative. The measured panel sums valid columns by row with height (saved row − 511.5) × 0.459762 µm. Each panel uses its own global maximum. Real variations in scattering volume, strain, orientation, attenuation and illumination can all affect that comparison.

Run from the workspace root using the local cache settings in [examples](../../examples/README.md).

```powershell
.\.venv-darling\Scripts\python.exe -I -B .\experiments\render_tf57_overlap.py .\data\legacy-stage-0b4 .\results\tf57-overlap-example
```

The v1 PNG and JSON in `results/strain_gradient/tf57-overlap-v1/` passed read-back and digest checks. All eleven measured angles and totals matched the previous figure. Direct quadrature on a 0.002 mrad grid and interpolated FFT convolution agreed to 7.95 × 10⁻⁶ of peak signal over 361 heights and 11 settings, within the 2 × 10⁻⁵ tolerance. Six regression tests passed.

### Animated convolution and height gradient

The [Manim scene](../../experiments/animate_tf57_overlap.py) reuses the angular profiles and shift convention above. The [reproduction instructions](../../examples/README.md#angular-overlap-animation) describe the separate package directory. The MP4 and render.json in `results/strain_gradient/tf57-manim-v1/` use the measured motor range and geometry. All displayed intensities are modeled. Smooth motion interpolates between the eleven settings and the scan midpoint is an illustrative alignment origin.

In the first pass the height is fixed at +155 µm. At settings 1.1, 6.1 and 11.1, the green profile peaks at −0.44626 mrad and the purple profile translates by −0.84717, 0 and +0.84717 mrad. The integrated products are 0.07554, 0.05837 and 3.89 × 10⁻⁸ in arbitrary intensity units times mrad, respectively. Dividing by the common model peak 0.308998 yields the displayed relative signal.

In the second pass the setting is fixed at 5.96684°. With t = s + h/L, model intensity is C(t) and its height derivative is C′(t)/L. Each Gaussian component with center c, amplitude a and width σ contributes a√(2π)σb exp[−(t+c)²/(2V)]/√V to C, where b is the acceptance width and V = σ² + b². Multiply each contribution by −(t+c)/V for C′. The cyan tangent uses the derivative divided by the common intensity peak. The units are relative intensity per projected µm. Variation of scattering volume or local profiles with height adds terms absent here.

The analytic integral agreed with the discrete convolution to 1.12 × 10⁻¹⁶ absolute error (tolerance 2 × 10⁻¹⁴). A centered finite difference with 0.01 µm step agreed with the unnormalized derivative within 1.23 × 10⁻¹¹ (tolerance 10⁻¹⁰). These checks verify the model implementation independently of experimental agreement.

## Strain-free cube

The [model](../../src/dfxmproj2layer/cube.py) and [Manim scene](../../experiments/animate_cube.py) require no specimen data. See the [run command](../../examples/README.md#strain-free-cube). D39 defines the simplified projection. The cube has a 300 µm square footprint, a single orientation, zero strain and equal intensity per illuminated column. An ideal rocking integration brings the reflection through Bragg at each wavelength. A perfect crystal held at one angle would diffract only over a narrow wavelength range. This calculation neglects changes of projected thickness, parallax, attenuation, dynamical diffraction, blur and horizontal vignetting.

The model uses a thin objective at L = 347.332 mm, 2θ = 18.017274° and an illustrative Gaussian intensity response with standard deviation 0.165 mrad. In projected height that gives σ = 57.31 µm. As in D37, the outgoing angular shift s is linearized around ccmth = 5.96684°. Its preferred height is c = −Ls with s in mrad and c in µm.

For the unit box B(h) spanning ±150 µm and G(h) = exp(−h² / (2σ²)), the image at height h has intensity B(h)G(h−c). The white curve is the integral over height divided by 300 µm, i.e. the convolution (B ∗ G)(c) divided by cube height. It gives the fraction of all diffracted intensity transmitted relative to an unrestricted pupil. Cyan shows local intensity relative to unit response. A single image inversion maps positive heights to lower rows. The image uses the local product, so the square boundaries remain sharp.

The first pass varies ccmth from 5.95084° to 5.98284° at +90 µm. The second pass reads heights from +190 to −190 µm at 5.97004°. The signal vanishes outside the cube. No beam or sample translation occurs. Files are `results/strain_gradient/cube-v1/cube_scan.mp4` and `results/strain_gradient/cube-v1/render.json`.

The [synthetic checks](../../tests/test_cube.py) compare the analytic convolution to direct quadrature at 101 settings (absolute tolerance 10⁻⁷), verify edge clipping and inversion, and compare integrated 1 µm detector bins against the analytic result at five settings (absolute tolerance 4 × 10⁻⁶). All eight tests passed with the documented discovery command.

## Conditional CRL comparison

The [calculation](../../experiments/compare_tf57_crl.py) refits the 180 TF57 row medians and uses scan 8.1 geometry. Both input hashes and the measured slope agree with the v2 figure. With the DARLING interpreter and local cache settings run

```powershell
.\.venv-darling\Scripts\python.exe -I -B .\experiments\compare_tf57_crl.py .\data\legacy-stage-0b4 .\results\strain_gradient\crl-example
```

The v1 run in `results/strain_gradient/crl-v1/` contains thin_aperture.png, compound_lens.png and comparison.json with parameters, versions and hashes. Both 3200 × 2000 PNGs passed read-back. Ten tests passed.

The [ID03 descriptions](../LITERATURE.md#from-instrument-resolution-to-simulated-contrast) motivate a candidate 87-element beryllium objective with 50 µm radius and 1.6 mm spacing. The inventory gives lenssel −40 without identifying the stack. The 2× visible-light optic enters only the scintillator pitch. The nominal 19 keV case scales a single-element focal length of 21.195 m at 17 keV by (19/17)², approximating δ as proportional to inverse energy squared. See [Poulsen et al. (2017)](../literature/Poulsen2017JApplCryst.pdf), journal pp. 1443–1444 and 1447–1449, and [Poulsen et al. (2021)](../literature/Poulsen2021JApplCryst.pdf), pp. 1564–1565, Eq. 46 and §6.2.

The [discrete model](../../src/dfxmproj2layer/crl.py) places a thin refracting element at the center of each cell. Ray height at element j is aⱼh + bⱼu. Minimizing the sum of squared heights for identical absorbing parabolas gives the preferred angular offset −h Σ(aⱼbⱼ)/Σ(bⱼ²). Thus L_eff = Σ(bⱼ²)/Σ(aⱼbⱼ). A common attenuation coefficient cancels. The finite radius, alignment errors, aberrations, incident divergence and chromatic defocus are omitted. The calculation estimates the center of acceptance at a single energy. It does not simulate the full intensity centroid from eleven settings.

For each stack, solve for zero angular dependence of image position at 5257.83 mm and use the corresponding magnification. In the nominal case solve for the entrance position. In the two motor hypotheses solve for the required single-element power, reporting equivalent energies under the same scaling law.

| Assumption | Entry mm | Equivalent keV | L_eff mm | X-ray magnification | µm/px | Predicted µε/px |
|---|---:|---:|---:|---:|---:|---:|
| Thin aperture | — | — | 347.33 | 14.138 | 0.45976 | −4.1747 |
| CRL at nominal energy | 280.03 | 19.00 | 355.14 | 13.935 | 0.46643 | −4.1421 |
| Motor at stack center | 277.73 | 18.94 | 352.89 | 14.033 | 0.46320 | −4.1396 |
| Motor at stack entrance | 347.33 | 20.71 | 421.43 | 11.552 | 0.56267 | −4.2108 |

The nominal stack midpoint is 349.63 mm, 2.30 mm beyond the projected motor value. The center interpretation is more consistent with nominal energy. Motor origins and the 4.01 mm obz discrepancy remain unresolved. The entrance hypothesis would give −3.441 µε/px if the thin pitch were retained, but its focused magnification changes the pitch. Compare directly to the measured −3.47752 µε/px. The nominal CRL leaves +0.66457 µε/px. The apparent reduction of 0.03258 µε/px relative to the thin model cannot establish a better calibration.

The [tests](../../tests/test_crl.py) check single-lens imaging, matrix determinant and independent scalar transmission maximization (angle tolerance 10⁻¹⁰ rad). For the 69-element example on journal pp. 1448–1449 at 289 mm entry, the discrete model gives 2.877 m⁻¹ versus 2.93 m⁻¹ predicted and 2.94 m⁻¹ measured in the paper. The 1.8% prediction difference remains unresolved. This separate benchmark is not a TF57 uncertainty estimate. No strain correction applied.

## Mosaicity convention

Centroids use the measured per-frame motor values and the preserved background-suppressed sparse signal. The detector is intact and rows increase downward. Empty bins are black. HSV saturation is 40 and the key uses the valid centroid ranges with the original motor origin. The displayed scale bar uses the same estimated object-plane pitch as the aperture comparison. The strain fit uses the multi-setting sweep. The mosaicity figure uses only scan 8.1. See [Darfix Grain Plot](https://darfix.readthedocs.io/en/latest/widgets/grainplot.html) and the installed Darfix 7.1.1 implementation of `MosaicityData`.

## Verification record

Six focused tests passed. The midlayer slope matched the saved fit within 1e−12 µε per pixel. The TF57 slope rounded to the same three decimal places as the original report. Both PNGs passed read-back and visual inspection. The documented stage and experiment commands use the explicit project-local interpreters. Main began and ended at 58c60ad with the layout edits already present. The benchmark code and roadmap reconciliation are local and uncommitted. No numerical products were rewritten, no environment changes were needed, and the read-only historical workspace was outside the run.
