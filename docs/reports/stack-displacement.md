# Stage 2D · Is the DFXM stack sheared?

**The fits agree on a useful shift between sections. Its physical cause is unresolved.** TF57 and the wider PCT affine predict corrections only 1.66 µm apart over 234.56 µm of height when the section normals define the rotation. A rigid PCT fit improves after this shift, but substantial scale and internal alignment errors remain. Retain native coordinates and carry the TF57 correction as an explicit alternative for validation. No production correction is recommended.

[Motor and fit comparison](../../results/pct_registration/stack-v1/review/motion.png) · [Longitudinal sections](../../results/pct_registration/stack-v1/review/profiles.png) · [Reserved PCT overlays](../../results/pct_registration/stack-v1/review/overlays.png) · [Numerical comparison](../../results/pct_registration/stack-v1/review/comparison.csv) · [Commands](../../experiments/README.md#stage-2d)

## Acquisition evidence

The [49 scan records](../../results/pct_registration/stack-v1/motors.csv) join the selected folders to the preserved positioner snapshots and measured φ, μ arrays. [Trajectory statistics](../../results/pct_registration/stack-v1/trajectory.json) retain native units, including mm for sample translations. The historical folder names say 10x. The recorded optic is 2× with 2× hardware binning.

| Motor | First layer | Last layer | Signed change | Range width | TF57 8.1 |
|---|---:|---:|---:|---:|---:|
| samx (µm) | −2333.054 | −2319.023 | +14.031 | 14.031 | −2377.226 |
| samy (µm) | −116.851 | −116.851 | 0 | 0 | −116.851 |
| samz (µm) | −625.179 | −390.621 | +234.558 | 234.558 | −522.106 |
| ux (µm) | 77.637 | 77.637 | 0 | 0 | 27.637 |
| uy (µm) | −168.400 | −168.400 | 0 | 0 | −168.400 |
| uz (µm) | −702.187 | −467.187 | +235.000 | 235.000 | −602.000 |

All 48 samx and samz positions are distinct and increasing. The samx regression slope is +0.06048 µm/µm (R² 0.99966, RMS residual 0.077 µm, maximum 0.198 µm). Increments are 0.209–0.406 µm in samx and 4.950–5.027 µm in samz. After section 41 the folder numbering restarts for seven scans with suffix 0002. Start times jump by 3,654 s versus about 815 s normally. That step is +0.374 and +4.989 µm respectively, within the other increments. The noisy section 42 starts the second group.

The layer scans vary μ from about 10.549 to 14.449° and φ from 1.700 to 5.301° over 1,320 samples. TF57 spans 10.449–14.349° and 1.501–5.501° over 1,640. φ is constant within each 40-setting sweep. The positions below are scan snapshots. Within-scan drift of the other motors cannot be resolved from the preserved inventory.

- Across the layers ω = −90°, obx/oby/obz = 330.3/0.0888/103.42 mm and mainx = −5000 mm. These also match 8.1. The recorded ffy is zero.
- Layer obpitch, ccmth and ffz are constant at 18.032734°, 5.973836° and 1630.1 mm. TF57 has 18.017274°, 5.973240° and 1626.3 mm. The lens selector changes from 0 to −40. These are between-acquisition differences. No layer trend appears in these channels.

**The two translation readouts may describe the same movement.** Rotate (ux,uz) into (samx,samz) by taking x′ = x cos θ + z sin θ and z′ = −x sin θ + z cos θ. At θ = 3.5°, the layer φ midpoint, this predicts (+14.346,+234.562) µm. After fitting only constant offsets on layers, the residual spans are (0.417,0.049) µm and the separate TF57 residual is (−0.209,+0.017) µm. Reversing θ leaves a 28.38 µm x span. The measured excursion has length 234.977 µm and inclination 3.423°. This [frame test](../../results/pct_registration/stack-v1/motor_frame.json) supports a coordinate coupling. It cannot establish stage ordering, the physical pivot or whether translations sit above the rotations. Adding samx and uz effects independently risks double counting.

## Geometry and direction

Use **column, row, height** for the common DFXM frame. Positive column and row follow saved array indices. Height increases with samz. MATLAB X means column and Y means row. Under the owner's tentative mapping they correspond roughly to specimen Y and incident-direction X, with signs unverified. Laboratory depth D runs along the beam, H along the nominal vertical sheet normal. The nominal outgoing coordinate is v = H cos β − D sin β, with β the full scattering angle. The scattering vector is close to vertical in this model. See [Poulsen et al.](../literature/Poulsen2021JApplCryst.pdf), PDF pp. 3–4, and [project conventions](tf57-registration.md). Neither the motor name nor the sign of the fitted detector motion fixes a specimen axis.

**Order and centers.** Each zero-based 4×4 bin j maps to saved center 4j + 1.5. Subtract 199 columns and 549 rows for MATLAB's crop. For each resulting zero-based coordinate i, the one-based isotropic center is (i + 0.5) new/old + 0.5 with size changes 501→501, 201→649, 48→522. Zero-based layer k maps to MATLAB section k + 1, with measured height samz[k]. The projected layer images and MATLAB Z-sums gave the identity one-to-one matching. In the full frame section 42 preferred 41 in isolation. Restricting to complete 4×4 bins inside the crop gave 48/48 unique individual maxima in ascending order, minimum log-image correlation 0.878. [Correlation matrix](../../results/pct_registration/stack-v1/review/crop_correlations.csv)

**TF57.** Historical source at 58c60ad in tf57_match/{metadata,projection,registration,evaluate}.py uses d = samz − samz₈.₁ in µm. With zero-based x,y in layer bins the fitted coordinates are

    X = 141.481446 + (x − 127.5) + 0.03563423 d
    Y =  98.157276 + 0.99917116 (y − 127.5) − 0.56173810 d

The nominal slopes are (0, −0.51709557). Subtract them, divide by the respective in-plane scales and multiply by the layer pitches (1.839047, 5.940838) µm/bin. This gives **C = (+0.065533, −0.265434) µm/µm**, added to layer positions relative to mean samz. The historical fit already absorbs any such linear shift. Use nominal projection after C. Applying C to the fitted map again would double it.

**PCT.** The [original replay](pct-registration.md) confirms that MATLAB's PCT resize retained the original 0.65 µm pitch. Use rightXYZ PCT to leftXYZ DFXM as homogeneous row vectors, q = p T. Full tomo3 z is crop z + 349. Invert T to sample PCT from DFXM. Rotations in 2C act about (251,325,261.5), with translation in the final row. [All matrices, shifts and decompositions](../../results/pct_registration/stack-v1/coordinates.json) include the original, fixed-pitch, image, rigid, scale, bounded and wider fits.

Convert the wider linear block to physical units by dividing by 0.65/0.459762 and scaling its output columns by (1, 1.000475, 0.998190). These factors restore native row pitch and regress measured height against resized height. The maximum departure from linear height is 0.0243 µm. Use actual heights for rigid scoring. Factor the physical map M = Q L, with Q a proper rotation and L lower triangular with positive diagonal. Aligning the section normal first gives

    L = [ 1.04406   0         0       ]
        [−0.01488   1.08485   0       ]
        [−0.07262  +0.27053   1.04170 ]

Removing only depth mixing requires adding **D = −L[2,0:2]/L[2,2] = (+0.069717, −0.259704)** per µm of fitted height. The independently fitted references share DFXM images. They do not share the TF57 angular fit or the PCT optimization target. [Direct probes](../../results/pct_registration/stack-v1/review/probe.csv) invert the full affine at bin (125,150) for every section and transform the same PCT points with and without depth mixing. Translation cancels in endpoint differences.

| Definition | First-to-last column, row shift (µm) |
|---|---:|
| C from TF57 | +15.37, −62.26 |
| D from wider PCT | +16.35, −60.92 |
| Wider inverse followed by 2B landmark rigid | −4.03, +4.62 |
| Wider inverse followed by 2B image rigid | +13.26, −15.77 |
| Wider inverse followed by 2C rigid | +20.35, −30.80 |

C and D differ by 1.16° in direction and 1.66 µm in endpoint displacement. The agreement is **conditional on the section-preserving model**. The bounded fit gives (+0.07461, −0.19513). The polar decomposition separates the nearest rotation and symmetric stretch. Undoing that stretch along output height gives (+0.03178, −0.11593) per µm and changes height too. A different allocation of tilt between rigid rotation and distortion substantially changes the apparent correction. A real specimen tilt alone would be absorbed by an ideal rigid pose for calibrated rigid volumes. Reconstruction, contrast, axis scaling and registration degeneracy remain competing explanations.

## Cross-checks

Each hypothesis adds one prescribed shift curve. B uses centered measured samx, assigned to either axis at unit gain. TF57 uses the original 36 motion-training layers, 1,091 training settings and 352 held-out settings. Refit only global translation on the saved training maps for new candidates. A and C replay the original anchors. Bilinear angular interpolation and spatial deposition retain measured spacing weights. The intensity-weighted local angular cosine needs no gain. All 48 layers contribute.

For PCT use the [2C training objective](pct-contrast.md) with one six-parameter rigid pose per candidate from the same 2B image seed, fixed physical pitch, ±20° rotation-vector and ±20 µm translation bounds. Use 23 training sections and the same 11 reserved sections as before. The original 2C rigid reference scored 0.0775 on its resized grid. A uses actual heights and native pitches. Trilinear PCT sampling retained NaNs outside coverage, and all original 2C core pixels survived in every trial. Whole-frame coverage was 93.0–94.7% for rigid trials and 99.6% for wider affine. The reserved data have been viewed before. These are exploratory comparisons and local optimization results.

| Correction | TF57 cosine | Reserved internal r | High reserved r | 15-pick RMS µm |
|---|---:|---:|---:|---:|
| A original | .523 | .078 | .096 | 13.91 |
| B +column | .570 | .115 | .095 | 13.41 |
| B −column | .459 | .055 | .098 | 15.07 |
| B +row | .496 | .060 | .001 | 15.10 |
| B −row | .551 | .117 | .153 | 13.19 |
| C TF57 | .700 | .252 | .255 | 9.42 |
| D PCT | .698 | .261 | .284 | 9.46 |
| Reverse C | .372 | .057 | .040 | 15.76 |
| Reverse D | .372 | .046 | .035 | 14.91 |
| Wider 2C affine | — | .480 | .538 | 9.93 |

C improved early, middle and high reserved means from (−.055, .198, .096) to (.067, .435, .255). The flagged sections 1, 41 and 42 improved from .060 to .231, still below .455 for the affine. [All section scores](../../results/pct_registration/stack-v1/sections.csv) retain lower sections and flags. The landmark picks influenced initialization and are approximate. Their RMS alone favors C over the affine.

**Morphology.** Adjacent-section band-pass correlation on common interior pixels rose from .236 to .257 for C and .255 for D, excluding pairs touching flagged sections. At high index it rose from .054 to .115 and .110. This is modest continuity evidence. It cannot establish individual precipitate identity. Center slopes on the 23 training sections change from (+.014,+.057) to (+.079,−.209) for C. Thus the visible centerline tilts more. Translations preserve each section's shape and dimensions exactly. Median 1–99% spans of positive signal in clean early, middle and high groups are 130×134, 137×141 and 176×171 µm. The high end exceeds the 120–140 µm estimate even after correction. Signal visibility, specimen taper and scale remain uncertain. The [profiles](../../results/pct_registration/stack-v1/review/profiles.png) use fixed transverse strips. Each measured sheet occupies the interval between neighboring midpoints for display only.

**Decision.** Measured samx can approximate the positive column component under a specimen-Y mapping. Under the specimen-X hypothesis it could explain only about 23% of the row magnitude even with favorable sign. Changing height from samz to uz changes the span by 0.19%, far below the 8.63% excess projection slope. Explaining that slope by projection pitch alone would require 1.693 instead of 1.839 µm per bin. No measured objective or detector trend supplies the missing displacement. C reduces the wider affine's remaining depth terms to (−.00436,−.00597), yet its principal stretches are still 1.086, 1.045 and 1.039. This is the residual of composing the existing fit with C. A rigid registration alone leaves a large internal contrast deficit. Keep C as a sensitivity model and D as a cross-check. Establish motor hierarchy, detector signs, independent pitch and material landmarks before adoption.
