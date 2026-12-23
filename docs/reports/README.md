# Evidence guide

[4C.5 all-layer reconstruction](s05-all.md) maps provisional projection angles to the registered PCT grid and checks consistency with the supplied sheets.

[S05 experimental Sudoku](s05-sudoku.md) tests crowded rays, selectable measured sheets and held-out angular agreement.

[Stage 4C.4c](phase-path-correction.md) corrects PCT edge costs and separates material support changes from seed selection effects.

[Stages 4C.4a and 4C.4b](phase-partitions.md) test PCT material scores and challenge depth propagation with full planar α plates in the 15-grain cube.

[Stage 4C.1–4C.4](s05-inclined.md) follows short-path seeds into the S05 strip and compares interval propagation with direct angular assignment.

[Stage 4B](s05-populations.md) links angular populations, checks depth ordering on a lamellar PCT slice and compares subgrain statistics on common support.

[Stage 4A](s05-experimental.md) compares frozen S05 projection fits with finer footprints, layers and selected PCT rays.

[Stage 3C](s05-blind.md) covers empirical S05 background recovery, blind synthetic fits, false splitting and gradient suppression.

The [Stage 2D.2 comparison](stack-without-shear.md) tests inclined sheets and fixed coordinate corrections with shear removed from the PCT fit.

The [Stage 2D comparison](stack-displacement.md) tests DFXM section displacement against TF57 and rigid PCT registration.

The [3B.5 synthetic polycrystal tests](grain-cube.md) follow a ray through five grains and review how slab sampling errors vary with inclination, offset and pitch.

The [3D mosaicity and geometric mixing check](s05-volume.md) distinguishes the true orientation step from the projected COM ramp and tests signed subtraction.

The [3B.4 error budget](s05-budget.md) compares synthetic sampling, peak detection, apparent gradients, boundary estimates and depth ambiguity.

The [3B.3 synthetic sheet experiment](s05-sheets.md) compares finite exposures, weighted projection estimates and continuous truth across six boundary orientations.

The [TF57 flowchart](tf57-registration-v1.png) and [geometry notes](tf57-registration.md) connect the two registrations and distinguish ray length from sampled height.

The [single-pixel S05 and slab study](s05-interface.md) compares spatial binning, peak ranking and angular separation through Stage 3B.2.

The [3A S05 mixture study](s05-mixture.md) separates whole-profile COM motion, peak switching and domain-center errors with fixed input angles.

The [2C registration comparison](pct-contrast.md) covers lamellae, shared interior contrast, noisy layers, threshold sweeps and the limits of the affine fit.

Stage 0B.4 verified reproducibility for selected TF57 and S05 products. The [audit](../audits/stage-0b4.md) records the preserved inputs, checks and limits.

The [PCT registration report](pct-registration.md) covers the MATLAB replay, fixed-pitch correction and the rigid image fit on the existing reconstruction.

The [active benchmark report](active-benchmarks.md) covers the recomputed S05 fraction, the strain fits and centered-aperture equation, and the scan 8.1 Darfix mosaicity figure.

Reports stay at their original paths. This index distinguishes observations, model choices and interpretation. The public checkout omits numerical caches and local scan tables.

| Evidence | Result and limit |
|---|---|
| [TF57](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57/README.md) · [strain report](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/gradient_report/CuAlMn_strain_gradient.pdf) | The ccmth sweep supports relative strain. Fixed 8.1 cannot supply a per-peak energy centroid. A row detrend is diagnostic. |
| [Geometry](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/METHODS.md) · [full comparison](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/FINDINGS.md) | Local measured-intensity-weighted angular cosine on 352 reserved settings was 0.0435 for a translated fixed column, 0.523 for nominal inclination and 0.700 for the fitted incline. Smooth gain raised spatial cosine from 0.521 to 0.763 without changing local angular shape. |
| [Registration](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/geometry/WORKFLOW.md) · [energy sensitivity](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/height_and_ccmth.md) | All 32 layers 16–47 were within three bins of the held-out vote, median discrepancy 0.51 bin. None of 0–15 met this criterion, median 76.46 bins. Objective acceptance and ccmth selection are plausible factors. The split was observed after fitting. It is not an independent geometrical calibration. |
| [Peak panel](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_peaks/README.md) · [spatial links](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_links/README.md) | Rank switches demonstrate why local rank is unsuitable as identity. The B4 groups account for 86.04% of retained intensity in the chosen neighborhoods. That percentage measures intensity, unlike D21. |
| [Ten slices](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_slices/README.md) · [S05 binning](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05/README.md) · [13-layer example](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_raw/angular.png) | S05 spans binned rows 98–102. Comparisons retain detector and angular sampling distinctions. The full-slice D20 analysis used layers 24–36 and per-scan 6σ cuts. |
| [D21](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_hidden/README.md) | Of 2,674 measured peaks, 1,740 passed support and coverage checks. Of the 1,354 eligible secondary peaks, 1,168 (86.3%) passed the layer test. Secondary excludes the tallest sampled peak per site. Native peaks require ≥3 cells and no edge contact. Measured maxima need shared coverage. Matches require centers within 0.15°, projected source maximum and ≥half its contribution inside the domain, and layer share >10% of both screened and full overlap. This is conditional support, neither all-peak accuracy nor recovered volume. |
| [D22](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_review/README.md) · [D23](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_connect/README.md) | Of 37 selected blends (36 unique source pairs), 19 improved in both shape tests with the offset layer included. Eight also merged in the standard predicted sum. At 0.15° 26 connect somewhere, 18 by short paths. Eleven pass the stricter 0.10° path rule, three also pass both shape checks. Graph chaining, repeated sources, optical response and registration remain confounders. |

The multi-peak layers give the best available spatially resolved comparison. A 0.5 µm FWHM illumination profile sampled about every 5 µm leaves material between measured sheets. Small subgrains can be entirely missed. Dividing FWHM by spacing does not establish a sampled volume fraction. Reconstruction assigns support between sheets by assumption. Keep unobserved, interpolated and observed locations separate.

- [4C.4d · Matched cylinder challenge](cylinder.md)

- [4C.4e · Finite and inclined plate benchmark](lamella.md)

- [Work Package A · Registered PCT and TF57 layer volumes](registered-volumes.md)

- [Work Package B · Synthetic Sudoku benchmarks](sudoku-benchmarks.md)

- [4C.4e.1 · Scoring and observation audit](observation-audit.md)

- [4C.4e.2 · Projected angular tracking](projected-tracks.md)

- [4C.4f.1 · Interactive synthetic Sudoku workbench](sudoku-workbench.md)
