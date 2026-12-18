# Scientific roadmap

This is the active plan. The [root progress log](../roadmap.md) records completed work. The [original A–C chronology](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/roadmap.md) is preserved at the published checkpoint. See the [handoff](HANDOFF.md) for the current review boundary.

## What would count as improvement?

For ex situ CuAlMn β 110, compare the error **and coverage** of whole-distribution COM, the dominant peak and tracked multiple populations. Can the last recover weak populations and their internal gradients without introducing false continuities? Evaluate on common support and separately on added support. Report exclusions and uncertainty by signal strength, overlap and height. A small error after dropping difficult sites can hide poor representativeness. Reserve independent test regions before tuning. State when tests share source data.

The reference is TF57 redo 8.1 and 48 complete 2× layers. Inclination improved held-out angular correspondence. Layers 16–47 have stronger registration evidence than 0–15. Retain the latter as a diagnostic stratum. Test objective acceptance and additional ccmth settings later. [S05](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_hidden/README.md) found 1,168 matches among 1,354 eligible secondary observations (86.3%). [D23](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_connect/README.md) suggests possible spatial continuity within some blends. Neither test establishes unique depth, crystallite identity or a recovered volume fraction.

Use the multi-peak layer observations as the principal experimental benchmark and conventional PolyProc2 segmentation as a comparator. Separate a provisional 0.5 µm illuminated FWHM from the roughly 5 µm sheet interval and any assumed voxel thickness. A subgrain can lie between sheets. Track missing observations separately from contradictions.

## Stages and review points

### 0A · Documentation and interoperability

Completed the [contract draft](DATA_MODEL.md), [PolyProc2 review](INTEROPERABILITY.md), [bibliography](LITERATURE.md), governance and [preservation audit](audits/README.md). The Stage 0B.1 remote check confirmed the published dev branch and pre-consolidation tag.

### 0B · Workspace consolidation

| Stage | Status and review |
|---|---|
| 0B.1 | [Inventory](audits/stage-0b1.md) committed and integrated at 3c2b868. |
| 0B.2 | Promotion verified. All 320 private copies were readable, exclusions passed and the 277-file digest matched. See the [migration audit](audits/stage-0b2.md). |
| 0B.3 | Both environments restored. Dependency and import checks, the 48-layer input check and four TF57 file comparisons passed. Review [evidence and limits](audits/stage-0b3.md). |
| 0B.4 | All eight historical checks passed and the checkpoint is published under stage-0b4. The [layout follow-up](audits/stage-0b4-layout.md) and [active benchmarks](reports/active-benchmarks.md) are ready for review. The original darfix workspace is retained as a read-only historical record beyond 0B.4. |

### 0B.4 layout follow-up

The owner released a smaller active layout after the regression checkpoint. Reusable code belongs in src/, active entry points in experiments/, small checks in tests/ and usage recipes in examples/. Store private inputs in data/ and local outputs in results/. The [layout guide](REPOSITORY_LAYOUT.md) identifies the historical sources and artifacts. Use existing regression products as references and check the behavior affected by each migration.

The active experiments cover TF57 scan inspection, S05 support, strain fitting and the aperture comparison, and Darfix-coloured mosaicity. Six focused tests passed. Move further code as an active task needs it. Sol with High reasoning is recommended for implementation and targeted tests.

### 1 · Optics and strain gradient

**Owner review, 2026-12-18.** The strain-gradient investigation is closed for this scope. The following calibration questions and remaining optics tasks are deferred.

The [conditional 87-element comparison](reports/active-benchmarks.md#conditional-crl-comparison) changes the predicted detector slope by only 0.8%. The actual lens prescription, motor reference, measured magnification and 69-element literature benchmark remain open. The TF57 residual remains unexplained.

The [angular overlap illustration](reports/active-benchmarks.md#tf57-angular-overlap) demonstrates the expected moving band with a fixed angular distribution translated by ccmth. The [animation](reports/active-benchmarks.md#animated-convolution-and-height-gradient) distinguishes integrated intensity from its height derivative. Quantitative use requires independent acceptance calibration and testing for height-dependent changes in the diffraction profile.

The [TF57 summary](reports/active-benchmarks.md#tf57-gradient-summary) compares both slope subtractions using the diffracted path. Its three perspective views illustrate how the dominant signal shifts with ccmth. The actual angular acceptance remains uncalibrated. The predicted subtraction leaves +0.697 µε/px. Check motor origins, including the 4.01 mm obz discrepancy, before interpreting this residual.

Trace ccmth, obpitch and chi corrections through current Darfix documentation and the actual installed implementation. Record versions, objectives, lens selector, condenser, detector, slit and beam metadata. Seek acquisition-specific sheet thickness, retaining 500 nm FWHM as provisional if unresolved.

The [active benchmark](reports/active-benchmarks.md#centered-aperture-comparison) refit the historical slopes and evaluated the centered-aperture magnitude. For the next investigation, use Astra with High reasoning to check pupil distance, detector-to-optical sign and the scope of the actual Darfix correction before proposing a correction. Preserve original gradients. Separately investigate why the [fitted registration](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/FINDINGS.md) has an 8.6% larger row slope magnitude than nominal. Calibrate the projection and section geometries on their own terms.

### 2A · Recover the existing PCT registration

Completed the [MATLAB replay](reports/pct-registration.md) on 2026-12-18. Recovered all 15 pairs and the transform. Verified the PCT crop and found the unchanged PCT pitch. The proposed scan provenance remains open.

### 2B · Refine geometry

The [fixed-pitch and image fits](reports/pct-registration.md) cover the required depth. Both remain candidates pending independent landmarks.

### 2C · Cross-modal registration checks

Use Astra High for the scientific review and Sol High for implementation. Test contrast thresholds on the existing DFXM crop, report noisy sections separately and compare repeated precipitate features across adjacent layers. Prioritize the high-index lamellar structure. Keep validation layers separate from tuning. Check sensitivity to the apparent diameter difference. Stop before adopting a production transform or assigning phases.

Deferred work includes recovering material support and incident-direction chords from independent geometry. Start with transmission exp(−µL) for the total incident chord L. The nominal 120–140 µm diameter targeted roughly 4% transmission at 19 keV. Verify attenuation before inference. A common attenuation factor cannot separate the contributions of populations at different depths. Later consider separate paths to and from the scattering point. Missing β signal alone is insufficient to label α.

### 3 · Limited synthetic tests

The owner requested an isolated [strain-free cube demonstration](reports/active-benchmarks.md#strain-free-cube). It checks the shift and inversion for a uniform square projection with a single perfect reflection. The remaining synthetic studies await release.

Use a few known inclined interfaces, overlaps, unequal scatterers and controlled angular gradients. Compare simple geometric projections of measured angular profiles with known population and boundary locations. Include two populations with fixed angular centers and varying intensity ratios. Measure the apparent COM gradient and dominant-peak jump against the known zero gradient within each population. Vary sheet sampling, thresholds and rank crossover. Record misses, false joins and localization error. Defer complex many-grain generation, mixture development, phase fields and darkmod.

### 4 · Experimental validation

Follow secondary peaks across changes in dominance. Score support edges, rank crossovers, projected overlap widths and physical subgrain-boundary hypotheses separately against multi-peak layers. Check angular tolerance, registration uncertainty, threshold sensitivity and unsuitable geometry. Infer inclination only for simple cases with independent path constraints and evidence for contact. Overlap alone allows separated objects.

### 5 · Population-resolved gradients and GND

After validation of the [projection operator](INTEROPERABILITY.md), compare the three estimators with measured and forward-projected layer references using shared PolyProc2 β conventions. Differentiate only consistently associated observations. Separate angular-center uncertainty, mixing, intrinsic gradients and boundary-associated curvature. Start with intrasubgrain statistics, retaining observation-level fits and their distribution within each population. Compare absolute density agreement and relative stored-energy ranking, with coverage and sensitivity to masks and weights. Projection values remain conditional on the observation model. Count only independent measured neighbors when estimating support. Test sensitivity to spatial resolution and cancellation of opposite dislocation contributions before interpreting a change in GND as a change in stored energy.

### 6 · Methodology paper

Report where tracking secondary populations improves or degrades boundary and curvature estimates relative to published dominant-integral DARLING maps. Include the height-ranked historical control, held-out regions, reference limitations, uncertainty and failure cases. Decide whether there is sufficient evidence for in situ use.

### 7 · Conditional in situ application

Connect to complementary HEDM. Which β populations accommodate deformation around FCC α precipitates? During precipitation, dissolution and recovery, do relative energy differences precede boundary migration or consumption? The owner reports poor SNR and extensive masks at nominal 500, 700 and 800 °C. Track visibility and censoring before declaring disappearance. Seek independent structural evidence for migration or consumption. Test whether recovery could concentrate measurable curvature into boundaries even as total dislocation content falls. The ex situ state followed dissolution and slow quenching with apparent renewed α precipitation. It cannot serve as a known fully β reference. Separate changes in β volume, angular redistribution, acceptance and signal loss before α-fraction inference.
