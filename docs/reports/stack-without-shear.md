# Stage 2D.2 · PCT registration after a fixed DFXM correction

The TF57 correction followed by rotation, translation and independent axis scaling gave **0.4803** mean internal correlation on the 11 reserved sections. The wider Stage 2C affine gave **0.4798** on the same pixels. Thus the PCT fit can recover the observed internal correspondence with its shear parameters removed when the independently derived TF57 shift is applied to the DFXM coordinates first.

[Reserved section scores and overlays](../../results/pct_registration/stack-noshear-v1/review-v2/internal_features.png) · [Comparison table](../../results/pct_registration/stack-noshear-v1/review-v2/comparison.csv) · [Reproduction](../../experiments/README.md#stage-2d2)

## Motor motion and the inclined slice hypothesis

The 48 layer snapshots show +14.031 µm in samx, +234.558 µm in samz and +235.000 µm in uz. Samy, ux, uy, obx, oby, obz, obpitch, mainx, ffz, ffy, ffsel, ffrotc, lenssel, ccmth, omega and chi are constant across these scans at the precision of the preserved records. Only φ and μ have preserved frame-level trajectories. Between the layer stack and projection, ffz changes by −3.8 mm, ux by −50 µm and obpitch by −0.01546°. These are differences between acquisitions. The measured samx excursion is close to the 15.37 µm TF57 column correction in magnitude. A rotation of the uz motion by about the φ midpoint accounts for much of samx, so an independent physical transverse translation or detector-axis sign would need further evidence. [Stage 2D motor evidence](stack-displacement.md#acquisition-evidence)

Use incident depth D, the nominal sheet-center height h and full scattering angle β. With the saved positive row convention, the outgoing object-plane coordinate is v = H cos β − D sin β. In an inclined sheet H = h + kD, with k = tan θ. A depth D₀ inferred on a horizontal sheet then satisfies D₀ = D(1 − k cot β), so the tilted coordinate model uses

    D = D₀ / (1 − k cot β)
    H = h + kD

Here D = 0 is the central row at every height. The oblique diffracted view and horizontal-sheet foreshortening are already in the nominal model. A further fixed sheet inclination changes sampling within a section. At a fixed row it leaves the derivative of v with respect to h equal to cos β. For the same layer and projection view angles, inclination cancels exactly in transporting that detector coordinate. At the measured 18.03273° and 18.01727° angles, the ±3.5° test changes the transport by at most 0.010 µm across a 140 µm nominal row span. This ray calculation assumes parallel rays, a fixed tilt and angle, and calibrated pitch. It does not model changing illumination, aperture acceptance or depth visibility. See [Poulsen et al.](../literature/Poulsen2021JApplCryst.pdf), PDF pp. 3–4, for the optical coordinate geometry.

A 3.5° tilt spans 8.56 µm in height across 140 µm of true incident depth, which could affect feature correspondence within a layer. The TF57 residual instead implies a −62.26 µm row correction from first to last section. As a *drift of sheet origins* along incident depth, the observed slope would correspond to about −14.87° from the height axis. The recorded 14.031 µm samx excursion would account for about 23% of that drift if fully assigned to the row direction. The ±3.5° trials use the φ midpoint as an illustrative magnitude in the scattering plane. No measured sheet angle supports that assignment.

## Internal feature comparison

The fixed models use measured samz at each section. The positive column and negative row motor trials use measured samx differences. The inclined sheets combine both tilt signs with the positive column motor correction. The TF57 model uses only the projection-derived excess over nominal motion. The PCT model fixes the depth terms inferred from the existing wider affine and serves as a comparison. It shares information with that affine.

Fit one physical transform per model in row-vector order, with a rotation followed by diagonal output-axis scales and translation. The orthogonal columns of the linear block are verified after dividing out the PCT-to-DFXM pitch ratio. Fit on the same 23 training sections as 2D, with the same three smoothing scales, two rotation starts, ±20° rotation-vector components, ±20 µm translation and ±15% scales. Compare the 11 previously used reserved sections with internal band-pass Pearson correlation. The same 2C interior mask survived across all fits. The diagnostic masks and scores are defined on native DFXM indices. PCT reslices use trilinear interpolation at the corrected physical coordinates. Original images and products are preserved.

| Fixed DFXM coordinates | PCT fit | Reserved mean r | High reserved r |
|---|---|---:|---:|
| Native | Rigid | .078 | .096 |
| Native | Rigid + scales | .115 | .090 |
| +samx to column | Rigid + scales | .111 | .072 |
| −samx to row | Rigid + scales | .166 | .156 |
| +samx to column, +3.5° sheet | Rigid + scales | .110 | .131 |
| +samx to column, −3.5° sheet | Rigid + scales | .159 | .117 |
| TF57 excess | Rigid | .252 | .255 |
| TF57 excess | Rigid + scales | **.4803** | **.5411** |
| PCT-derived depth shift | Rigid + scales | .4812 | .5405 |
| Native | Wider affine | .4798 | .5377 |

For TF57 plus scales, mean absolute per-section difference from the wider affine is 0.0048 in r, with differences from −0.0161 to +0.0085. The fitted scales are +4.39%, +8.75% and +4.25% in column, row and height. Landmark RMS is 9.62 µm. Both starts converged for all fits, with the largest paired objective difference below 2 × 10⁻⁶. The −3.5° tilt fit reached the −15% row scale bound. Its inferred scale cannot be interpreted as a calibration.

The TF57 correction with scale-only nonrigid freedom reproduces the affine's internal feature agreement on this specimen and split. It supports moving the empirical section shift upstream of PCT registration for this comparison. The internal agreement alone leaves the physical cause and scale calibration open. The inclined-sheet trials give low scores as an explanation for the full vertical effect. Small inclination or acceptance effects remain possible. Retain the native data and use the fixed TF57 correction with the reported scale factors as the candidate for review.

## Verification

Four existing geometry tests passed. A direct ray-coordinate check recovered the same v for a level sheet and for both tilt signs at the same view angle, within 10⁻¹² µm. Independent interpolation at 18,634 held-out reslice points agreed within 4.99 × 10⁻⁶ intensity units at absolute tolerance 10⁻⁵, with matching missing coverage. The first review export stopped when Windows' default encoding rejected the minus sign. The versioned review-v2 uses UTF-8 and completed using the saved fit. Numerical products and provenance are in `results/pct_registration/stack-noshear-v1/`. The previously viewed sections provide a comparison within this specimen. Stage 2D.2 stops for review.
