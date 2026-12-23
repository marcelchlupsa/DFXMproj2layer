# Decision register

Append a dated entry for changes. Quote the previous ID and explain what changes, why, and what remains uncertain. Read earlier findings with the settings used at the time.

## Original record · 2026-12-16

| IDs | Preserved evidence and status |
|---|---|
| [D01–D07](../decisions.md) | TF57 8.1, forward projection, variable observations, mixture proposal, association alternatives, conditional depth and batch release. D04 was a proposal. |
| [D08–D10](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/FINDINGS.md) | Accepted 2× acquisition choice. Fitted registration and row gains remain diagnostics. |
| [D11](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/height_and_ccmth.md), [D12](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/geometry/WORKFLOW.md) | Additional energies and a missing-path proxy for α remain hypotheses. |
| [D13–D16](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/roadmap.md) | No-void assumption for the pilot, gains on predictions only. D15 selects native DARLING over D04 and D14. D16 links are provisional. |
| [D17–D20](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/roadmap.md) | Ten bands, candidate multiplicity, motor-grid audit and raw-resolution sensitivity. Distinguish averaging before thresholding from averaging processed angular maps. |
| [D21–D23](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/roadmap.md) | 4×4 S05 screen, weak-peak and optical diagnostics, connectivity. Preserve source identity. See [results](reports/README.md). |

## Accepted direction · 2026-12-17

### D24 · Measurement quality first

Refocus the original depth question and D06 on accuracy and representativeness of quantitative projected measurements. Use ex situ CuAlMn β 110 before in situ inference. Depth links and inclination are useful conditional outputs. Unique depth is not an acceptance requirement. Legacy C2 and C3 ideas inform Stages 3–5 and remain unreleased.

### D25 · Preserve multiple populations

Retain D03 and D15. Native DARLING and measured profiles are the starting point. Mixture fitting is optional. Preserve weak, ambiguous, unresolved and never-dominant observations. Rank by both sampled height and assigned intensity for comparison with [published choices](LITERATURE.md). Keep D21's original height-based denominator. A new segmentation or ranking gets a new identity.

### D26 · Benchmark and support

Prefer multi-peak layers to the conventional PolyProc2 single-observation comparison. Both incompletely sample the volume. The provisional 500 nm sheet and roughly 5 µm interval leave gaps. Use independent specimen geometry for path lengths. The no-void assumption in D13 does not validate D12 as a phase estimator. Defects, angular redistribution, acceptance and censoring also alter intensity.

### D27 · Shared metallurgy and inversion

PolyProc2 owns phase definitions, dislocation systems, solver and weighting. Keep measurement, association, observation-level gradients and densities, boundary products and population summaries distinct. An explicit projection operator and reference calibration must precede physical GND interpretation. The [HDF5 draft](DATA_MODEL.md) is proposed, pending review and a future round trip.

### D28 · Preserve evidence during consolidation

Keep the original publication checkpoint, experiment directories and scientific decisions. Develop in reviewed increments on dev. Retain private input archives and literature outside publication. Require owner review and regression evidence before any post-consolidation checkpoint.

### D29 · Main and workspace promotion · 2026-12-17

The owner integrated the reviewed work into main at 3c2b868. This supersedes D28's development branch choice. Develop exclusively on main with ordinary commits. Preserve baseline-pre-consolidation at 4f1dd08. Wait for verification and review of Stage 0B.4 before proposing baseline-post-consolidation.

Promote the existing checkout intact as DFXMproj2layer alongside PolyProc2. Keep one active source tree. Preserve the original darfix folder for recovery until Stage 0B.4 passes, remaining unique material is reviewed and the owner separately approves deletion. Rebuild environments in Stage 0B.3. Byte checks during migration cannot establish numerical reproducibility.

### D30 · Verified promotion and handoff · 2026-12-17

[Verification](audits/stage-0b2.md) completes the move in D29. The owner confirmed the helper result and authorized committing and publishing the Stage 0B.2 documentation on main. Stage 0B.3 still needs an explicit go.

Keep the supplementary conversation notes local because they include private paths. Carry the research rationale and outstanding questions into the [handoff](HANDOFF.md) and [roadmap](ROADMAP.md). Use the historical reports for definitions and counts. D24–D27 still govern the science. The discussion introduces no new calibration, source reorganization or experimental result.

### D31 · Historical promotion tag and environment restoration · 2026-12-17

The owner released Stage 0B.3 after D30 and requested a historical marker for the promoted checkout. The local annotated tag `initial-promotion` at 340b68a records the state before rebuilding. D29 still reserves baseline-post-consolidation for review after Stage 0B.4.

Rebuild with the recorded versions and keep the new wheel hashes separate from historical evidence. Preserve existing launcher defaults. The owner requested a wrap-up after the documented checkpoint. The [restoration and limited replay](audits/stage-0b3.md) are complete for review. Stage 0B.4 remains unreleased.

### D32 · Regression verification · 2026-12-17

The owner released Stage 0B.4 after the D31 checkpoint. The [regression audit](audits/stage-0b4.md) records the historical checks and producer replays, including the small rounding difference in registration cosine values. The available evidence supports reproducibility from the tested preserved inputs. Keep the original products and methods. Owner review precedes the milestone tag under D29. Recovery access, unique-file review and deletion remain separate decisions.

### D33 · Lean active layout · 2026-12-17

Following D32, the owner requested a smaller active tree and targeted checks for the layout change. The existing stage-0b4 tag preserves the public historical experiments and their references. The historical darfix workspace is read-only for Codex. Relocate already preserved local products into data/ and keep their bytes and original relative paths. Active code begins with the TF57 8.1 reader and inspection entry point. Use existing results as regression evidence. See the [layout audit](audits/stage-0b4-layout.md).

### D34 · Active benchmarks and a single roadmap · 2026-12-17

Following D33, the owner requested runnable S05 and strain benchmarks and the selected 8.1 mosaicity figure. The [results](reports/active-benchmarks.md) record the unchanged historical counts and fits, the centered-aperture assumptions and the Darfix colour convention. The owner intends to retain the original darfix workspace beyond 0B.4 as a read-only historical record. This replaces any expectation in D29 that 0B.4 starts recovery cleanup.

Keep the active plan in [docs/ROADMAP.md](ROADMAP.md) and the dated progress log in [roadmap.md](../roadmap.md). The published checkpoint preserves the full A–C chronology.

### D35 · TF57 gradient figure · 2026-12-17

For the requested comparison, treat obx as the transmitted-axis projection and use obx / cos(obpitch) along the diffracted axis. This supersedes D34's direct obx estimate for this figure. Retain the original benchmark. Assume upward diffraction, objective inversion and downward detector rows without another flip. Compare subtraction of the measured and predicted slopes about the same midpoint of the fitted row range, retaining the offset and mask. Both residuals are diagnostics. The characteristic CRL distance, motor origins and camera orientation remain uncalibrated.

### D36 · TF57 perspective views · 2026-12-17

Extend D35 with three fixed-geometry views. Illustrate the dominant signal band using the 10th to 90th percentiles of cumulative valid row intensity for each setting. Invert the detector height onto a schematic cylinder. This display choice preserves every bin in the measured images and does not estimate numerical aperture or reconstruct depth. The beam footprint stays fixed. Retain the v1 output.

### D37 · Angular overlap schematic · 2026-12-17

Extend D36 with a one-dimensional model of angular acceptance at each projected height. Use the mid-scan setting as an illustrative alignment origin, a fixed asymmetric mixture for kinematic diffraction and a Gaussian pupil response. These choices isolate the shift mechanism and have no fitted widths or specimen interpretation. Compare with the measured sweep separately. Retain D35's strain reference and D36's images unchanged.

### D38 · Manim illustration · 2026-12-17

Animate D37 at fixed height and then at fixed ccmth. Use a single peak normalization for all model intensities. The height derivative is of that normalized intensity per projected µm. Keep optional rendering packages under .dfxm/manim-v1, loaded only by the animation script through the DARLING interpreter. This preserves the locked scientific environments.

### D39 · Uniform strain-free cube · 2026-12-18

For the requested synthetic animation, give a 300 µm cube a square projected footprint, constant scattering per illuminated column and no depth parallax. Assume rocking through the perfect reflection at each wavelength with negligible change to the footprint. Apply the D37 illustrative Gaussian intensity acceptance vertically with uniform horizontal response. Resolve local intensity as the product of the footprint and the shifted acceptance. Integrate over height for the convolution. The detector has one image inversion. A height scan reads a row of this fixed image without moving the cube or beam.

### D40 · Conditional TF57 CRL comparison · 2026-12-18

Extend D35 with the published ID03 87-element Be stack as a candidate. The selector assignment and objective motor datum are unknown. Use nominal 19 keV, a common sample-to-detector distance and the paraxial imaging condition to estimate the entrance position. Test center and entrance interpretations separately by solving for their required lens powers. Recompute magnification in every case. Compare in saved pixels and retain the original measurement. This exercise does not authorize applying a correction.

### D41 · Strain-gradient stopping point · 2026-12-18

The owner accepted the investigation through D40 as sufficient for now. Retain the remaining discrepancy and calibration questions as limitations. No production correction was adopted. The next proposed task is to establish the existing PCT registration accuracy before refinement.

### D42 · PCT registration · 2026-12-18

The owner released 2A and 2B together. Replay the saved MATLAB landmark pairs before any refinement. Preserve the original one-based coordinates and impose the stored pitch ratio for physical rigidity. Reserve native layers 4, 8, 12, 16, 21, 25, 30, 35, 40, 45 and 48 from image fitting. None contains a saved DFXM pick. Compare the original transform, the pitch-corrected landmark fit and a rigid refinement using a PCT contrast window. Examine internal contrast separately from the specimen outline. This test uses the existing reconstruction and makes no phase assignments.

### D43 · PCT registration review · 2026-12-18

Following D42, keep the [fixed-pitch fit](reports/pct-registration.md) as a provisional reference because it reduced leave-one-out landmark RMS. Retain the image candidate for its better reserved-layer contrast agreement. The tradeoff needs independent points before adoption. Preserve both the original crop and a full-depth replay of the same matrix because the crop excludes the first eleven native layers. Retain the nominal 0.65 µm pitch until the source of tomo3 is established.

### D44 · Post-consolidation 2B · 2026-12-18

The owner authorized the consolidated checkpoint through 2B. Preserve stage-0b4 as the historical tree. The [coverage check](reports/pct-registration.md#depth-and-lateral-coverage-check) supports retaining the existing DFXM crop and extended PCT depth for 2C. The owner suspects noise outside the crop. Avoid fitting thresholds to noisy sections or treating absent diffraction as a phase label.

### D45 · Registration sensitivity design · 2026-12-18

Following D44, use more than 650 positive exterior pixels as a dataset-specific flag after inspecting the counts. Set aside one-based sections 1, 41 and 42. Also keep the first 16 sections diagnostic and retain D42's reserved sections. Fit on the remaining sections 17–48. Summarize layers 37–48 separately. Compare fixed-pitch rigid alignment with an exploratory fit allowing bounded axis scale changes. Freeze one transform per volume. Check signed internal contrast, threshold sensitivity, boundary distances and depth continuity. Treat any scale change as evidence to investigate calibration or model assumptions. No calibration or phase assignment is authorized by an improved fit.

### D46 · Depth dependence · 2026-12-18

After D45, training sections 43, 44 and 46 still show a competing band-pass correlation maximum displaced by roughly (−13, +10) µm. Periodic lamellae may alias. Test one global affine adjustment allowing depth-dependent lateral displacement. Compare the original and offset starts on training contrast only. Evaluate the frozen candidates together. Never shift individual test layers to optimize their scores.

Both affine starts reached the 8° X rotation-vector and 20% Z-to-Y shear bounds. Check once with limits of 18° and 40% before validation. Use the wider fit for illustration if training correlation increases. Keep both matrices and report the bounds. This is a diagnostic of the geometric discrepancy.

### D47 · Stage 2C pause · 2026-12-18

Following D46, retain the [wider affine](reports/pct-contrast.md) for inspection. Internal correlation and original-window Dice improved on every reserved layer. The scale and shear lack independent physical validation. Broader windows increased Dice without improving overall tuned edge distance. Preserve the 2B reference and leave phase segmentation undecided. The owner requested a pause after documentation.

### D48 · Stage 3A fixed centers · 2026-12-18

The owner released 3A directly. Preserve 2C uncommitted. Use S05 P05 (125,100), with the measured 7/8 domains as a control, the strongest D21 qualifying layer source for each as the resolved example, and the previously identified layer 30/31 pair under domain 13 as a blend challenge. Normalize each template to unit discrete sum on the TF57 grid. Vary the second integrated fraction linearly from 0 to 1 across an illustrative 20 µm line sampled every 0.5 µm. Keep the two shapes, centers and combined integral fixed. Compare the whole synthetic COM, known components and newly detected domain rankings. Retain ties and all positive domains. No additional noise, threshold, physical depth inference or material curvature calibration.

### D49 · Stage 3A results · 2026-12-18

The [S05 experiment](reports/s05-mixture.md) reproduces the exact first-moment slope. Report rank changes across unique winners and preserve the intervening equal-integral ties. Keep domain detection, cell reassignment and physical identity distinct. A fixed pair can produce a moving centroid even within a single detected domain. Retain these cases for future controls. No change to the historical support rule or PCT calibration.

### D50 · P05 evidence and proposed 3B comparison · 2026-12-18

Clarified D49 with the [15-domain evidence map and common blend illustration](reports/s05-mixture.md#what-the-projection-replay-checked). Separate projection replay, strict layer support and blend candidates. The 3B plan distinguishes material chord, integrated intensity and assigned domain mass because the 30/31 example changes winner after the known equal-intensity point. Planning only.

### D51 · 1×1 replay and continuous projection · 2026-12-18

The owner requested a 1×1 3A replay and released 3B.1–3B.2 only. Treat P05 as 16 separate saved sites. Recheck D21 at each site. For the 7/8 analogues seek eligible centers within 0.15° of each original center, preferring simultaneous strict 27/28 matches. For the 30/31 stress test use jointly contributing, non-edge layer sources with at least three native cells near the corresponding 4×4 source centers. Prefer the strongest weaker mapped contribution. Record whether a qualifying projection match exists. Compare a wide separation control by translating the second angular profile intact. Hold angular shapes fixed during every sweep. Use a 100 µm ideal slab, a 20 µm nominal overlap, mirrored and sharp controls and relative scattering powers 0.5, 1 and 2. Stop before sheet sampling.

The initial eligibility screen found no saved pixel with both 27 and 28 strict matches. Retain the best partial match at (503,401) for 3A. For 3B use the two strictly supported sources there from 29 and 27 as the wide example, alongside the closest 30/31 scenario and its translated control. No claim of an independently established blend at 1×1.

### D52 · Stop after 3B.2 · 2026-12-18

The [continuous slab experiment](reports/s05-interface.md) reproduced the 1×1 ramp for equal scattering. Moving the second close profile seven μ cells lower restored two maxima throughout the mixed interval. Keep the local-maximum result specific to these sampled shapes and intensity ratios. Preserve both spatial resolutions. No sheet sampling or further stage is released.

### D53 · S05 ranking preference · 2026-12-18

Following the owner review of D51, use the largest assigned sum as the preferred primary in future comparisons and retain maximum height as an option. Preserve historical height-based results, all peak IDs, ties and flags for fewer than three native cells. The [ranking check](reports/tf57-registration.md#s05-review) changes the primary at 111 occupied bins. Revisit weak observations separately at 1×1. Keep 6σ as the baseline. A 3σ comparison, neighboring-profile decomposition and any production default change remain future work.

### D54 · Registration and depth review · 2026-12-18

The owner requested a flowchart and a main commit and push through D52. Preserve the [two registrations](reports/tf57-registration.md) separately. A layer match constrains a position along the projection ray subject to registration uncertainty. Counting matches alone cannot establish chord length. For a future 3B.3 design distinguish the boundary slopes along the incident beam and across sheet heights. D52 remains the computational stop.

### D55 · Synthetic sheets only · 2026-12-18

The owner released 3B.3 only. Use D54's nominal 18.01727° outgoing rays through the 100 µm slab. Compare depth-only, height-only, combined and mirrored tilts, a flat step and a tilted plane parallel to the rays. Keep the 3B.2 transverse positions, angular profiles, masks and ratios. Compare the central row and two rows displaced by ±5 µm in the object plane. Use a unit-peak Gaussian intensity profile with provisional 0.5 µm FWHM, explicitly truncated at ±4σ to define gaps. Translate a regular sheet lattice through eight phases. Include 5 µm spacing and coarser and denser controls. Weight the sum by spacing divided by integrated beam width, retaining partial edge exposures and absolute intensity. No renormalization to known thickness, detection, experimental registration or PCT coupling.

### D56 · Synthetic sampling review · 2026-12-18

The [3B.3 comparison](reports/s05-sheets.md) reproduced the continuous reference. Equal central-row slopes concealed distinct plane orientations. Retain displaced rows and explicit gaps because sheet placement alone can remove a short component. Separate finite-sheet sampling from domain assignment in future tests. Stop before 3B.4.

### D57 · Synthetic error budget · 2026-12-19

The owner released 3B.4 with four figures and confirmed that this experiment has no HEDM. Freeze the 3B.3 geometry, templates, masks and illumination. Assume full objective transmission for the synthetic layer signals, conditional on the frozen template shapes. Sheet intersection, aperture transmission and peak detection are distinct. Keep one nominal scattering angle. Defer height-specific ccmth, experimental 10× data, PCT coupling, darkmod, decomposition and noise tests.

Compare all retained angular cells, dominant sum, dominant height and separate peaks. Use the two pure flank centers as ideal association references. For a resolved pair require one center strictly within half the separation of each reference. Treat single maxima within mixed signals as unresolved for scoring. Report coverage, ties and switches alongside errors. Estimate material fraction both assuming equal yield and correcting by the known synthetic ratio. Compare the support midpoint and width with the known interface and rank changes with both geometric and equal-signal positions. Measure sheet misses by component count and continuous integrated signal separately. This decision does not change the historical S05 eligibility rule.

### D58 · Review of the synthetic error budget · 2026-12-19

The [four comparisons](reports/s05-budget.md) show a loss of coverage from sparse sampling and a separate loss from angular merging. Retain ties, missing observations, both primary rankings, common-support errors and known-template limitations. Include reversed depth orders when testing orientation ambiguity because the original six planes lack those alternatives at fixed row dependence. Keep the measured S05 count statistic separate from the synthetic loss of integrated intensity. No experimental inversion was performed. Stop before 3B.5.

### D59 · Slab visualization and mixing term · 2026-12-19

The owner requested a min–max mosaicity view and a geometric subtraction check. Use the 3B.4 combined tilt and close 30/31 pair. Draw the analytic slab between the outer sampled rows. Use the existing Darfix HSV convention with ranges fixed to the two true angular centers. Compare signed whole-map COM differences using known mixture geometry, assumed equal yield and finite-sheet weights. Do not adjust physical boundary jumps, rank changes or production GND inputs. The owner excludes fingers from the next synthetic microstructure. No new microstructure or 3B.5 review is released.

### D60 · Stage 3B.5 release · 2026-12-19

The owner released the review and requested a center grain with 14 neighboring tetrakaidecahedra, extended outward to form a cube. Use regular truncated octahedra in a body-centered cubic seed arrangement. Take a 30 µm seed lattice constant inside a 100 µm cube, with a separate 0.5 µm label raster. Extend outer cells by continuing the shared perpendicular bisectors to the cube walls. Preserve the unextended cluster and check every original contact. Use grain ID colors for the geometry. Keep the angular review on the known two-population fixture. No arbitrary assignment of measured peaks to the new grains, fingers, GND correction, experimental inversion or 3C.

### D61 · Synthetic orientations and pause · 2026-12-19

The owner added angular assignments to D60. Use fixed synthetic φ, μ centers with wide and close separations from 3B.2 on one ray. Assume circular Gaussian intensity with illustrative 0.34° FWHM, equal integrated yield per µm, full acceptance and the saved motor grid. Keep all DARLING domains. These are two angular coordinates per grain. No experimental grain identities or full lattice rotations are implied. Save and pause after this operation.

### D62 · Complete 3B.5 and checkpoint · 2026-12-19

The owner lifted the D61 pause and authorized publication through 3B.5. Reuse verified numerical products, distinguish exploratory work from validation and finalization, and consolidate documentation at checkpoints. Keep the continuous cube example separate from the two-grain sampling controls because the path lengths and profiles differ. See the [review](reports/grain-cube.md). Stop before 3C.

### D63 · Documentation and workflow cleanup · 2026-12-19

The owner authorized documentation cleanup after the synthetic polycrystal checkpoint. The [working agreement](../AGENTS.md) now states standing task permissions and limits routine startup checks. The [development guide](DEVELOPMENT.md) carries detailed workflow guidance. These changes supersede older startup and access procedures where inconsistent, without changing scientific conclusions. D52, D56, D58 and D61 record historical stops that were later released by D55, D57, D60 and D62 respectively. The [roadmap](ROADMAP.md) proposes 2D, 3C and 4A–4C without releasing execution. Stage 2C was published at 504f09b after the 2B tag. The owner intends to retain the historical darfix workspace.

### D64 · Stage 2D coordinate comparison · 2026-12-19

The owner released 2D after D63. Use measured layer heights, the original angular and section splits and global rigid poses. Test signed motor assignments, TF57 excess motion and section-preserving PCT shear separately. The [results](reports/stack-displacement.md) support a common effective displacement under this convention. Rigid-reference sensitivity, the coupled motor readouts, the apparent tilt and remaining scale differences prevent a physical calibration. Preserve native positions and existing transforms. Stop for owner review before adoption or 3C.

### D65 · Stage 2D.2 registration with fixed DFXM coordinates · 2026-12-19

The owner released 2D.2 and prioritized internal feature agreement. Compare pose plus axis scales with fixed native, motor, TF57, PCT and inclined-sheet coordinate models. The fixed TF57 correction matched the wider affine on the reserved sections after axis scaling. Separate that agreement from a calibration of motor motions, pitch or sheet angle. Preserve the native geometry and compare both candidates at owner review. See the [2D.2 report](reports/stack-without-shear.md).

### D66 · Stage 3C projection-only prototype · 2026-12-19

The owner accepted the 2D.2 results and released 3C, superseding the D62 and D64 stops before 3C. Preserve native DARLING observations and 6σ processing. Use signed S05 backgrounds, two empirical flanks and held-out angular prediction on existing synthetic rows. Keep the known-template control separate. The [evaluation](reports/s05-blind.md) recovered stationary mixtures, but a single shoulder frequently split and the estimated centers lost genuine drift. Do not adopt inferred identities or gradients. Stop for owner review before experimental decomposition, publication or any default change.

### D67 · Stage 4A S05 projection pilot · 2026-12-19

The owner released 4A after D66. Freeze projection-only fits before conditional layer and selected PCT comparisons. The open window can rediscover neighboring labels. Retain it alongside the within-domain sensitivity. Keep integral-first and historical height comparisons, ambiguous fits and all native measurements. The [report](reports/s05-experimental.md) records conditional center agreement and limitations. No production adoption. Owner requested save and pause before broader work.

### D68 · Stage 4A spatial sensitivity · 2026-12-19

The owner resumed 4A after D67. Keep the original fits frozen. Withhold one edge neighbor at a time within the saved development panel and compare one-to-one angular matches. The [check](reports/s05-experimental.md#withholding-an-adjacent-site) expands coverage slightly while reducing the matched share of proposed centers. Retain native observations and report both denominators. No broader validation or production change. Stop for owner review.

### D69 · Stage 4B candidate populations and depth ordering · 2026-12-19

The owner released the revised 4B after D68. Link native layer and projection observations separately and retain projection-only contributions. Use the fixed TF57 correction and independent scales for the lamellar PCT comparison, with alternative transforms. I used columns 146–155 as the S05 spatial reserve, with no projection links or donors across its boundaries. The [results](reports/s05-populations.md) support tracking secondary peaks and testing shorter paths as starting points. Decomposition adds modest coverage and does not consistently improve population mean offsets. Retain equal-site and intensity summaries separately. No adoption of physical subgrain identities, material segmentation or direct inversion. Stop for owner review before 4C.

### D70 · S05 inclined bundles and edge propagation · 2026-12-19

The owner released 4C.1–4C.4 on 25 S05 rows and deferred the synthetic polycrystal. Use the archived TF57 projection across rows 88–112, preserve the different D20 baseline separately, and allow PCT candidates at fractional heights between sheets. Keep both population-first and direct hypotheses. The [comparison](reports/s05-inclined.md) found increased reach with neighboring rows but few robust depth assignments. Retain competing candidates and unresolved observations. No change to calibration, material labels, production defaults or subgrain identities. Pause before layer scoring and further statistics.

### D71 · PCT segmentation and full planar partitions · 2026-12-19

The owner released 4C.4a and 4C.4b after D70. Test the owner's five visual bands with both extremes flagged as possible artifacts. Keep soft and edge comparisons alongside the original window. Test β only first, then full planar α plates with equal clear β spacing. I chose planes normal to incident depth and widths 10, 6.25 and 3.125 µm to partition every parent at least once, twice and four times. Preserve parent and child identities under inherited and deliberately displaced angular centers. The [results](reports/phase-partitions.md) reject interpreting a sole reachable label as a unique depth solution. Keep competing candidates. No new scientific defaults. Stop before 4C.5 and 4C.6.

### D72 · PCT edge cost correction · 2026-12-19

Correct duplicate phase-core edges by retaining the minimum admissible entry cost and make voxel indexing invariant to array layout. The [paired audit](reports/phase-path-correction.md) confirms localized changes around interfaces and shows that seed reselection drives most changes in reach. Preserve the historical 4C.4a products, corrected edge and blend scores and the unchanged controls. The owner set future objectives for cylinder clipping, realistic lamellae, directional and partial-occupancy constraints and independent experimental validation. Record these in the roadmap and pause before 4C.4d.

### D73 · Matched cylinder challenge · 2026-12-20

Preserve archived cube inputs and Sudoku rules. Use center rays for the main [comparison](reports/cylinder.md) and finite detector footprints for a separate flux check. Better seeding across bands does not imply successful internal depth segmentation. Continue only through the authorized morphology benchmark, with local checkpoints and no publication.

### D74 · Finite and inclined plate benchmark · 2026-12-20

The [paired study](reports/lamella.md) separates phase connectivity, parent pieces and angular identities. Keep the original Sudoku implementation frozen. Preserve the development and prospective reserved observations with their provenance. The thin-plate and lost-tip checks require spatial scoring even when both endpoint angles agree. No production defaults changed. Pause before 4C.4f for owner review.

### D75 · Registered experimental figure workspace · 2026-12-20

The owner released Work Package A with Model C and fixed tomo3 at native nominal PCT pitch. Use nearest measured layer and detector pixel for angular values. Preserve the corrected 4C.4c threshold, a separate historical PCT window and positive diffraction as provisional DFXM support. The [MATLAB export](reports/registered-volumes.md) is local. This decision applies to the figure workspace. Calibration and interpretation remain open.

### D76 · Synthetic benchmark revision · 2026-12-20

The owner released Work Package B without solver changes. Preserve the historical observations and thresholds. Use the [paired synthetic controls](reports/sudoku-benchmarks.md) to evaluate configurable depth support and resolved-population intensity constraints in the proposed 4C.4f.1. Keep spatial recovery, angular identity, ignorance and competing assignments separate. Neither 3σ nor 6σ is adopted as a new production default.

### D77 · Scoring and observation audit · 2026-12-20

[4C.4e.1 · Scoring and observation audit](reports/observation-audit.md). Use shared physical correspondence. Keep the mirror and weak crop as dependent controls. Signed apertures help isolated profiles but close peaks can exchange signal.

### D78 · Projected angular tracking · 2026-12-20

[4C.4e.2 · Projected angular tracking](reports/projected-tracks.md). Keep reciprocal links as the reference and projected identities provisional. The G0/G9 bridge and identical mirrored observations preclude unique depth claims.

### D79 · Interactive synthetic Sudoku · 2026-12-20

The owner released [4C.4f.1 prototyping](reports/sudoku-workbench.md) with slider-controlled automatic decisions and deterministic local session replay. Keep synthetic inclined truth and ideal horizontal layer scans outside inference. Use the linked views to inspect provisional placements, ambiguities and contradictions. No manual assignment, experimental integration or production default change.

### D80 · Contiguous orders · 2026-12-21

The owner released a [β-only permutation test](reports/sudoku-workbench.md#contiguous-orders--2026-12-21). Treat single-segment support per peak and complete detection as conditional assumptions. Separate the order count from peak–depth pairs. Preserve competing solutions and the occupancy comparator. Defer PCT α integration.

### D81 · Reassess depth orders on the synthetic cylinder · 2026-12-21

The owner requested transverse evidence, uncertainty, automated tuning and coverage readouts. The [row and column prototype](reports/sudoku-workbench.md#row-and-column-reassessment) keeps alternative permutations available for reassessment. Use synthetic truth only in calibration and evaluation. Keep the hard comparator, conservative cell boundaries and observed peaks. The penalty, 0.10° scoring tolerance and center-sampling comparison are exploratory. The large row-only gap at (23,7) favored the wrong order. Review boundary and missed-peak errors before extending to S05 or α.

### D82 · Experimental S05 orders and layer priors · 2026-12-21

The owner released the S05 transfer, selectable layer priors if transfer was weak, and expansion beyond six peaks. [Experimental results](reports/s05-sudoku.md) use projection-derived candidate orders for seven to eleven peaks and retain all peak identities. Freeze proposal sets before supplying odd sheets. Use the even sheets for development comparisons. Separate envelope fill and held-out agreement from synthetic accuracy. The assisted P05 order survived a width change but failed its local test. Keep assignments provisional and the α overlay deferred.

### D83 · Linked experimental views and reverse-pair audit · 2026-12-21

The owner requested [S05 views and verification of reverse orders](reports/s05-sudoku.md#linked-inspection-and-exact-reversals). Distinguish proposal symmetry, retained pairs, local face compatibility and whole-map reversal. Only 51 of the 529 unassisted rays with a pair have a pair supported on every usable face. With nine priors the corresponding count is 5 of 69. Keep this as a diagnostic. Preserve the soft costs, all alternatives, the holdout split and the P05 failure.

### D84 · Optional internal PCT support for S05 · 2026-12-21

The owner requested PCT integration, superseding the D82 overlay deferral for experimental S05. [Compare the registered internal paths](reports/s05-sudoku.md#internal-pct-support) with the outer envelope using fixed validation denominators. Keep grayscale, corrected scores, weighted length and masks distinct. The 0.50 mask improved agreement among predictions but reduced recovery. Retain the outer envelope as default, keep all observations and avoid inferring α solely from excluded bins.

### D85 · All-layer S05 proof of concept · 2026-12-23

The owner prioritized [4C.5 reconstruction](reports/s05-all.md) with all contributing sheets before formal withholding. Assume common motor bias at corresponding poses for this test. Revisit differential motion, pivot, translations and footprint before interpreting boundaries. Preserve D82–84 as separate controls. Layer-informed proposals and local boundary adjustments are exploratory. The latter improve fitted agreement while worsening projection integral consistency. Keep both volumes. No production convention or independent accuracy claim follows. Defer segmentation, withholding and temporal transfer.
