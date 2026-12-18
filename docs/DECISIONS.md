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
