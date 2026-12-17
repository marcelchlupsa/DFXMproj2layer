# Decision register

Append a dated entry for changes. Quote the previous ID and explain what changes, why, and what remains uncertain. Read earlier findings with the settings used at the time.

## Original record · 2026-12-16

| IDs | Preserved evidence and status |
|---|---|
| [D01–D07](../decisions.md) | TF57 8.1, forward projection, variable observations, mixture proposal, association alternatives, conditional depth and batch release. D04 was a proposal. |
| [D08–D10](../tf57_match/full/FINDINGS.md) | Accepted 2× acquisition choice. Fitted registration and row gains remain diagnostics. |
| [D11](../tf57_match/height_and_ccmth.md), [D12](../tf57_match/geometry/WORKFLOW.md) | Additional energies and a missing-path proxy for α remain hypotheses. |
| [D13–D16](../roadmap.md) | No-void assumption for the pilot, gains on predictions only. D15 selects native DARLING over D04 and D14. D16 links are provisional. |
| [D17–D20](../roadmap.md) | Ten bands, candidate multiplicity, motor-grid audit and raw-resolution sensitivity. Distinguish averaging before thresholding from averaging processed angular maps. |
| [D21–D23](../roadmap.md) | 4×4 S05 screen, weak-peak and optical diagnostics, connectivity. Preserve source identity. See [results](reports/README.md). |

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
