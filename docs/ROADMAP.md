# Scientific roadmap

This is the active plan. The [root progress log](../roadmap.md) records completed work. The [original A–C chronology](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/roadmap.md) is preserved at the published checkpoint. See the [handoff](HANDOFF.md) for the current review boundary.

## What would count as improvement?

For ex situ CuAlMn β 110, compare the error **and coverage** of whole-distribution COM, the dominant peak and tracked multiple populations. Can the last recover weak populations and their internal gradients without introducing false continuities? Evaluate on common support and separately on added support. Report exclusions and uncertainty by signal strength, overlap and height. A small error after dropping difficult sites can hide poor representativeness. Reserve independent test regions before tuning. State when tests share source data.

The reference is TF57 redo 8.1 and 48 complete 2× layers. Inclination improved held-out angular correspondence. Layers 16–47 have stronger registration evidence than 0–15. Retain the latter as a diagnostic stratum. Test objective acceptance and additional ccmth settings later. [S05](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_hidden/README.md) found 1,168 matches among 1,354 eligible secondary observations (86.3%). [D23](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_connect/README.md) suggests possible spatial continuity within some blends. Neither test establishes unique depth, crystallite identity or a recovered volume fraction.

Use the multi-peak layer observations as the principal experimental benchmark and conventional PolyProc2 segmentation as a comparator. Separate a provisional 0.5 µm illuminated FWHM from the roughly 5 µm sheet interval and any assumed voxel thickness. A subgrain can lie between sheets. Track missing observations separately from contradictions.

## Stages and review points

### Priorities after 3B.5

The owner released 4C.4e.1 and 4C.4e.2 after Work Package B. The owner subsequently released the synthetic 4C.4f.1 workbench.

1. **2D — DFXM stack shear and motor correspondence.** [Diagnostics complete](reports/stack-displacement.md). The [2D.2 comparison](reports/stack-without-shear.md) matched the wider affine's reserved internal agreement using the fixed TF57 shift, rigid pose and axis scaling. Keep native geometry.
2. **3C — Empirical noise and blind synthetic decomposition.** [Prototype evaluated](reports/s05-blind.md). Shape ambiguity and suppressed drift limit interpretation.
3. **4A — Experimental projection-only S05 decomposition.** [Limited panel complete](reports/s05-experimental.md). Includes shared-frame, conditional layer and selected PCT comparisons. The [held-neighbor check](reports/s05-experimental.md#withholding-an-adjacent-site) found a modest coverage gain with more unmatched centers.
4. **4B — Candidate subgrain statistics and depth ordering.** [Completed](reports/s05-populations.md). Compare independent catalogs, matched and unmatched observations, two weighting schemes and conditional PCT evidence.
5. **4C — PCT spatial interpretation and independent material-path checks.** [4C.1–4C.4 complete](reports/s05-inclined.md) on the owner-selected S05 expansion. [4C.4a/b](reports/phase-partitions.md) and the [4C.4c correction](reports/phase-path-correction.md) are complete. Preserve competing depth options. Layer scoring remains deferred.

These priorities refine the later-stage descriptions below. Recommend Astra High for scientific design and Sol High for implementation after specification.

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

**The [2C registration comparison](reports/pct-contrast.md) is complete and published at 504f09b.** The affine test improved lamellar alignment, with substantial shear. Retain the 2B reference. The [2D comparison](reports/stack-displacement.md) found compatible section shifts but substantial residual scale and contrast differences.

**Work Package A complete.** The [MATLAB publication workspace](reports/registered-volumes.md) uses fixed PCT, Model C and the corrected edge score. The exported nearest-layer angles retain the original layer sampling limitations.

Deferred work includes recovering material support and incident-direction chords from independent geometry. Start with transmission exp(−µL) for the total incident chord L. The nominal 120–140 µm diameter targeted roughly 4% transmission at 19 keV. Verify attenuation before inference. A common attenuation factor cannot separate the contributions of populations at different depths. Later consider separate paths to and from the scattering point. Missing β signal alone is insufficient to label α.

### 3 · Limited synthetic tests

The [strain-free cube demonstration](reports/active-benchmarks.md#strain-free-cube) checks the shift and inversion for a uniform square projection with a single perfect reflection.

**3A complete for review.** The [S05 mixture study](reports/s05-mixture.md) quantifies false COM gradients, rank jumps and merged detections with two fixed input centers. The 2C affine candidate was not used.

### 3B · Inclined interface and layer sampling

**3B.1–3B.5 complete.** The [15-grain cube and slab review](reports/grain-cube.md) distinguish angular merging from missing illumination. See the [1×1 and slab report](reports/s05-interface.md), [synthetic sheet comparison](reports/s05-sheets.md) and [error budget](reports/s05-budget.md).

The [3D view and signed mixing test](reports/s05-volume.md) extend the interpretation of 3B.4. The 3B.5 cube uses convex grains without fingers. Preserve physical steps and defer GND correction.

3B.3 retained the 3B.2 ray convention and separated boundary motion with depth from motion with height. 3B.4 used the saved individual sheets and unconstrained weighted sums. Keep the [experimental registrations](reports/tf57-registration.md) separate.

1. **Define exact geometry.** Begin with a constant-thickness slab. Let x denote transverse position and z depth along a parallel projection ray from 0 to T. Put B on the side x ≥ x₀ + s(z − T/2). For nonzero s the projected overlap is W = |s|T. The B chord fraction is clip(½ + (x − x₀)/W, 0, 1). Use s = 0 as the sharp step control. Reverse s to test the depth-order ambiguity. These synthetic axes need an explicit mapping before any comparison with experimental samz.
2. **Forward project.** Reuse the normalized 27/28 and 30/31 templates. With equal scattering and uniform illumination the B intensity fraction equals the chord fraction. Set W = 20 µm to reproduce the 3A ramp. Independently integrate ray intersections and check total path and intensity conservation. Then vary the per-length intensity ratio r. The B signal fraction for chord fraction f is rf/(1 − f + rf). Keep absolute intensity too.
3. **Sample independently.** Compute sheet intersections using a declared section direction and a finite beam profile. Start with the provisional 0.5 µm FWHM and 5 µm interval. Vary spacing and offset relative to the interface. Preserve unsampled gaps. Compare the true continuous projection, a thickness-weighted approximation from sheets and individual sheet measurements. Keep angular templates and masks fixed initially. The PCT affine fit is not a prerequisite.
4. **Separate errors.** Compare known chord fractions, true signal fractions, assigned domain fractions and reconstructed fractions. Measure interface midpoint and width errors, COM gradient, rank crossover displacement, within-domain drift, missed or merged components and ambiguity. Report unique winners and ties. Compare against both the geometric midpoint and the expected equal-signal point.
5. **Review.** Deliver a cross-section with rays and sheets, corresponding angular profiles, and an error plot versus inclination and sampling offset. Check the sharp step, mirrored slopes, the 3A limit and convergence with dense sampling. Stop before experimental inversion.

### 3C · Empirical noise and blind decomposition

[3C.1–3C.3 complete](reports/s05-blind.md). Signed projection fits recovered stable overlapping populations but split asymmetric singles and flattened genuine gradients. Keep DARLING, threshold sensitivity and separate ambiguity records. The [4A pilot](reports/s05-experimental.md) followed. The [4B comparison](reports/s05-populations.md) followed.

### 4 · Experimental validation

**4B.1–4B.4 complete.** Layer segmentation, projection segmentation, forward correspondence and equal-site versus intensity-weighted comparisons are in the [4B report](reports/s05-populations.md). The 4A spatial reserve has now been scored. Preserve separate, unexamined strips. The owner selected a wider S05 development strip for 4C.

**4C.1–4C.4 complete.** [Edge propagation and direct assignment](reports/s05-inclined.md) reached a small subset of the 25 rows’ eligible observations. Keep the archived 12-count catalog distinct from D20. Preserve both methods.

**4C.4a and 4C.4b complete.** [PCT and synthetic tests](reports/phase-partitions.md) found poor localization of multipeak rays even with perfect β support. Discuss constraints on the length attributable to each angular contribution. The owner reserved 4C.5 multilayer validation and 4C.6 joint reconstruction and statistics for discussion.

**4C.4c complete.** The [edge correction](reports/phase-path-correction.md) keeps the minimum core-entry cost. Fixed-source reach is similar to 4C.4a, while seed reselection can materially change reach. Keep the binary and soft controls and the corrected edge and blend alternatives. See the following checkpoints.

- **[4C.4d · Cylindrical synthetic benchmark](reports/cylinder.md) complete.** Clip the existing polycrystal to a 100 µm diameter and 100 µm height cylinder aligned with specimen height. Report retained parent volumes, the number represented and any near-vanishing remnants. Keep the cube for comparison and match angular populations and noise realizations where meaningful. Investigate sampling near tangential edges. Repeat the existing β-only and partitioned cases before changing assignment rules. Recommend Sol High for implementation and Astra High for scientific review.
- **[4C.4e · Finite and inclined plates](reports/lamella.md) complete.** Preserve the proposed frozen suite and review with Astra High before any redesign. Finite plates enabled detours but recovered no internal depth splits. Later vary subgrain size, size heterogeneity, PCT quality and spatial sampling.
- **[Work Package B](reports/sudoku-benchmarks.md).** Preserve the original frozen cases. Use the new sampling, censoring, spherical precipitation and internal-boundary controls alongside them.
- **[4C.4e.1 · Scoring and observation audit](reports/observation-audit.md) complete.** Use shared physical correspondence. Keep the mirror and weak crop as dependent controls. Signed apertures help isolated profiles but close peaks can exchange signal.
- **[4C.4e.2 · Projected angular tracking](reports/projected-tracks.md) complete.** Keep reciprocal links as the reference and projected identities provisional. The G0/G9 bridge and identical mirrored observations preclude unique depth claims.
- **4C.4f development beyond the interactive prototype awaits owner review.** Prioritize native multipeak DARLING observations and defer unresolved peak decomposition. Permit multiple subgrains within a contiguous β interval. Separate angular population identity from physical component identity, including matching angular populations across an α interruption. Projection, layer-stack and PCT connectivity are distinct observations at their respective resolutions. Test independent directional propagation from opposite edges in both detector dimensions, then iterate constraints to convergence, stagnation or oscillation. Test partial occupancy from integrated intensity on equal-yield synthetic data, retaining the roughly constant total attenuation approximation along a given chord. Defer depth-dependent attenuation. Assess maximum-coverage hypotheses supported by a majority of observations, including at 4×4 binning. Preserve alternative hypotheses, confidence and provenance.

Rank reconstruction objectives in this order. First recover the correct angular population at reconstructed voxels, then correct internal boundaries, then spatial connectivity and individual subgrain identity. Maximize credible reconstructed β volume after those objectives. Quantitative intragranular orientation gradients and GND follow.

Retain KAM-seeded PolyProc2 layer-stack segmentation for independent experimental validation. The owner observed several subgrains inside individual β fingers. Layer sampling is sparse along height and provides incomplete spatial evidence. Projection has an outer ccmth scan over nested phi and mu scans, which may permit population-specific strain estimates. Only one corresponding midsection layer ccmth rocking curve is available. Future strain work should separate angular acceptance and missing populations from ray displacement. The experimental series has a final layer stack only. See the [future reference protocol](reports/layer-transfer.md). Methodology development supports the materials science publications.

For future review, compare peak-count and integrated-intensity coverage on common masks. Compare equivalent section diameters with directional intercepts for lamellae and narrow β regions. Treat the owner's surface versus bulk precipitation interpretation as a hypothesis. Verify sheet width, aperture transmission and registration before comparing the 1 µm 10× sequence with 2× layers. If using different ccmth values by height, account for the change in scattering angle and objective acceptance. Treat unexplained residual intensity as unlocalized until there is independent spatial evidence.

Follow secondary peaks across changes in dominance. Score support edges, rank crossovers, projected overlap widths and physical subgrain-boundary hypotheses separately against multi-peak layers. Check angular tolerance, registration uncertainty, threshold sensitivity and unsuitable geometry. Infer inclination only for simple cases with independent path constraints and evidence for contact. Overlap alone allows separated objects.

### 5 · Population-resolved gradients and GND

After validation of the [projection operator](INTEROPERABILITY.md), compare the three estimators with measured and forward-projected layer references using shared PolyProc2 β conventions. Differentiate only consistently associated observations. Separate angular-center uncertainty, mixing, intrinsic gradients and boundary-associated curvature. Start with intrasubgrain statistics, retaining observation-level fits and their distribution within each population. Compare absolute density agreement and relative stored-energy ranking, with coverage and sensitivity to masks and weights. Projection values remain conditional on the observation model. Count only independent measured neighbors when estimating support. Test sensitivity to spatial resolution and cancellation of opposite dislocation contributions before interpreting a change in GND as a change in stored energy.

### 6 · Methodology paper

Report where tracking secondary populations improves or degrades boundary and curvature estimates relative to published dominant-integral DARLING maps. Include the height-ranked historical control, held-out regions, reference limitations, uncertainty and failure cases. Decide whether there is sufficient evidence for in situ use.

### 7 · Conditional in situ application

The owner confirmed that HEDM is unavailable for this experiment. Which β populations accommodate deformation around FCC α precipitates? During precipitation, dissolution and recovery, do relative energy differences precede boundary migration or consumption? The owner reports poor SNR and extensive masks at nominal 500, 700 and 800 °C. Track visibility and censoring before declaring disappearance. Seek independent structural evidence for migration or consumption. Test whether recovery could concentrate measurable curvature into boundaries even as total dislocation content falls. The ex situ state followed dissolution and slow quenching with apparent renewed α precipitation. It cannot serve as a known fully β reference. Separate changes in β volume, angular redistribution, acceptance and signal loss before α-fraction inference.

### 4C.4f.1 · Configurable support and two-population length constraints

The [synthetic workbench](reports/sudoku-workbench.md) now supports stepwise exploration, coupled inspection views and replay. Recommend Astra High for review of the conflict policy and Sol High for any subsequent implementation. Keep native DARLING peaks and the current permissive whole-interval reach as a control. Compare configurable propagation of partial depth support using spatial continuity, and a relaxed option which extends beyond neighboring support with reduced confidence. Allow disabling and progressively relaxing the restriction. Avoid a universal inclination or displacement limit.

Start with provisional sources and independent opposing sweeps in both detector dimensions. Retain directional evidence. Update candidate depth assignments using material support and the measured integrals of resolved populations, reconsider seeds and assignments, and repeat to convergence, stagnation or oscillation. Retain alternatives and uncertainty. Compare coverage, correct assignments and false spatial joins separately. Use a simple two-population intensity-ratio constraint early. Equal-yield intensity ratios constrain occupied length. Depth order requires directional evidence and material geometry. Unresolved angular decomposition is a separate problem.

The [β-only order test](reports/sudoku-workbench.md#contiguous-orders--2026-12-21) retains the reference ordering at the selected six-peak site. Review sensitivity to excluded neighbors before extending the model. The later PCT overlay is specific to S05.

[Row and column reassessment](reports/sudoku-workbench.md#row-and-column-reassessment) and a bounded rules search are implemented for the synthetic 4×4 β cylinder. Review the wrong row-only reversal, missed short contributions and uncertain boundaries with Astra High before any experimental extension.

### 4C.4f.1 · Decision safeguards

The prototype includes the inclined pair, weak crop and 4×4 6σ baseline. The following remain design objectives for review. In (U,v,D) retain each observed peak and a per-pixel set of possible depth supports. Allow multiple subgrains inside a continuous β interval and one population across gaps. Compare four directional edge sources and restrictive interior β paths with visibility flags. Preserve observations independently of provisional placements. Deduce unique remaining candidates only under stated assumptions. Compare constant-depth, overlapping, gradual-displacement and relaxed continuation, tracking contradictions and dependency chains. Undo affected provisional deductions, branch within a bounded budget and return alternatives, unresolved β and ambiguous states. Treat the G0/G9 bridge as a warning against enforcing an entire track. Add intensity bounds after the support-only control, preserving both slab orderings given identical observations.

### Experimental S05 development test

The owner released [S05 transfer and sparse layer priors](reports/s05-sudoku.md). The first test used 25 rows, projection-derived proposals up to eleven peaks and fixed even-sheet evaluation. Review the P05 failure and angular observability with Astra High before extending the model. The later [internal PCT test](reports/s05-sudoku.md#internal-pct-support) adds registered contrast, corrected phase scores and optional material constraints. The outer envelope remains the reference. Review excluded layer observations before further changes.

[Linked experimental views and reversal checks](reports/s05-sudoku.md#linked-inspection-and-exact-reversals) are ready for review. Inspect both compatible and unsupported alternatives before deciding whether to change the soft link cost.

### 4C.5 · All-layer S05 reconstruction

The [proof of concept](reports/s05-all.md) used all 18 contributing sheets. D85 supersedes the earlier deferral for this experiment. The owner chose provisional reconstruction before validation. Review the conflict between sheet agreement and projection integrals, the missing angular counterparts and the single-label limit. Revisit differential motor motion and finite footprints. Keep 4C.6 subgrain segmentation and statistics pending. Plan progressive withholding and an untouched spatial comparison before temporal transfer.

### Longer-term investigations awaiting separate release

- Use synthetic oracles to isolate detection, association, intensity integration and depth inference. Test asymmetric precipitates, randomized size, orientation, placement and surface intersection, and independent noise. Keep 462502 unused until validation.
- Extend the initial S05 comparison with systematic withholding and an independent validation region. The current strip and even sheets have already been inspected.
- Investigate backward temporal reconstruction from the final layers and earlier in situ projections. No initial stack exists. Slow cooling may have introduced substantial precipitation. Do not impose final topology or phase geometry on earlier states. Detect transient populations independently at every time, tracking birth, death, rotation, fragmentation and merging. Include consumed subgrains to limit final-state survivorship bias in presumed recrystallization. Pursue population-specific orientation gradients, GND and stored-energy comparisons only after validation.
