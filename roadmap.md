# Project progress log

The [scientific roadmap](docs/ROADMAP.md) is the active plan. The [handoff](docs/HANDOFF.md) records the current checkpoint. The full [historical A–C roadmap and chronology](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/roadmap.md) is preserved at the published Stage 0B.4 checkpoint.

| Date | Work completed |
|---|---|
| 2026-12-23 | [4C.5](docs/reports/s05-all.md) reconstructed the 25-row S05 strip with all contributing layers under a shared motor-bias assumption. |
| 2026-12-23 | [S05.cmd](S05.cmd) launches the experimental workbench directly. The [P05 diagram](experiments/workbench/s05-constraints.svg) traces the layer and neighbor constraints. |
| 2026-12-21 | [S05 internal PCT](docs/reports/s05-sudoku.md#internal-pct-support) added registered PCT views and optional weighted and masked paths. |
| 2026-12-21 | [S05 linked inspection](docs/reports/s05-sudoku.md#linked-inspection-and-exact-reversals) added directional replay and exact reverse-pair checks. |
| 2026-12-21 | [Experimental S05 orders](docs/reports/s05-sudoku.md) added crowded-ray proposals and selectable layer priors. |
| 2026-12-21 | [Row and column reassessment](docs/reports/sudoku-workbench.md#row-and-column-reassessment) added β-only rule tuning and cell-level scoring. |
| 2026-12-21 | [β-only permutation test](docs/reports/sudoku-workbench.md#contiguous-orders--2026-12-21) added stepwise order elimination for the six-peak pixel. |
| 2026-12-20 | [4C.4f.1 interactive workbench](docs/reports/sudoku-workbench.md) added linked synthetic gauges, automatic Sudoku steps and local session replay. |
| 2026-12-20 | [4C.4e.2 · Projected angular tracking](docs/reports/projected-tracks.md). Stop before 4C.4f.1 pending owner review. |
| 2026-12-20 | [4C.4e.1 · Scoring and observation audit](docs/reports/observation-audit.md). Continue with the released projection-only tracking study. |
| 2026-12-20 | [Work Package B](docs/reports/sudoku-benchmarks.md) froze paired detector, intensity, sphere and internal-boundary tests. Paused before 4C.4f.1. |
| 2026-12-20 | [Work Package A](docs/reports/registered-volumes.md) exported the excursion-corrected experimental stack and PCT for MATLAB. |
| 2026-12-20 | [4C.4e](docs/reports/lamella.md) tested finite and inclined plates and nominated paired replay cases. Paused before 4C.4f. |
| 2026-12-20 | [4C.4d](docs/reports/cylinder.md) compared cylinder and cube. No sampled internal splits recovered. |
| 2026-12-19 | [4C.4c](docs/reports/phase-path-correction.md) corrected phase-core edge costs and replayed S05. Paused before cylinder experiments. |
| 2026-12-19 | [4C.4a and 4C.4b](docs/reports/phase-partitions.md) tested PCT edge scores and planar partitions in the synthetic cube. Paused for discussion. |
| 2026-12-19 | [4C.1–4C.4](docs/reports/s05-inclined.md) tested edge propagation and direct assignment on 25 S05 rows. Paused before layer scoring. |
| 2026-12-19 | [4B](docs/reports/s05-populations.md) compared candidate populations, depth ordering and both weighting schemes. Owner released 4C.1–4C.4. |
| 2026-12-19 | [4A](docs/reports/s05-experimental.md) evaluated a limited S05 panel and withheld adjacent sites to check continuity. Owner released 4B. |
| 2026-12-19 | [3C](docs/reports/s05-blind.md) tested blind projection decomposition against synthetic mixtures and asymmetric singles with S05 backgrounds. Owner released 4A. |
| 2026-12-19 | [2D.2](docs/reports/stack-without-shear.md) tested inclined sheets and fixed corrections. TF57 shift plus axis scaling recovered the wider affine's internal agreement. Owner reviewed and released 3C. |
| 2026-12-19 | [2D stack displacement](docs/reports/stack-displacement.md) compared motor trajectories, projection and PCT fits. Native geometry retained through 2D.2. |
| 2026-12-19 | Documentation and workflow cleanup prepared for owner review. Proposed priorities are recorded in the [active roadmap](docs/ROADMAP.md). No new scientific work was released. |
| 2026-12-19 | Completed [3B.5 synthetic polycrystal tests](docs/reports/grain-cube.md). Verified 8 million labels, four maxima from five contributions and dense slab convergence. All 47 tests passed. Updated guidance on efficient use of context. |
| 2026-12-19 | Paused 3B.5 after the 15-grain cube, slab checks and [one synthetic detector row](results/synthetic/3b5-v1/row.png). See [handoff](docs/HANDOFF.md). |
| 2026-12-19 | Added [3D mosaicity and a signed geometric subtraction test](docs/reports/s05-volume.md). Compared known geometry with uncertain yield and sparse sheet weights. Retained the 3B.4 stop. |
| 2026-12-19 | Completed [3B.4 synthetic error budget](docs/reports/s05-budget.md). Distinguished sheet misses, angular merging, ranking and boundary errors. Four figures, 37 tests passed. Stopped before 3B.5. |
| 2026-12-18 | Verified main through 3B.2 at 504f09b. Completed [3B.3 synthetic sheet sampling](docs/reports/s05-sheets.md) across six planes, seven pitches and eight offsets. Kept experimental registration separate and stopped before 3B.4. |
| 2026-12-18 | Prepared the main checkpoint through 3B.2. Added the [TF57 registration flowchart and depth interpretation](docs/reports/tf57-registration.md), documented the S05 ranking review and left 3B.3 pending. |
| 2026-12-18 | Replayed [S05 at 1×1 and projected the continuous slab](docs/reports/s05-interface.md). Compared separated and close angular pairs. Stopped after 3B.2. |
| 2026-12-18 | Mapped [P05 projection and layer evidence](docs/reports/s05-mixture.md#what-the-projection-replay-checked), illustrated three readings of the same mixture and outlined [3B](docs/ROADMAP.md#3b--inclined-interface-and-layer-sampling). |
| 2026-12-18 | Completed the [3A S05 mixture study](docs/reports/s05-mixture.md) using TF57 8.1 and four measured layer sources. Verified all 15 P05 assignments and 123 synthetic profiles. |
| 2026-12-18 | Published main and post-consolidation-2B at 55bd3ab. Completed the [2C comparison](docs/reports/pct-contrast.md), later published at 504f09b. |
| 2026-12-18 | Verified [PCT depth coverage](docs/reports/pct-registration.md#depth-and-lateral-coverage-check) for both fits and prepared the post-consolidation 2B checkpoint. |
| 2026-12-18 | Replayed the [PCT registration](docs/reports/pct-registration.md), corrected the voxel pitch and compared rigid image refinement on 11 reserved sections. Awaiting review. |
| 2026-12-18 | Owner closed the strain-gradient investigation. Added the two ID03 papers to the bibliography. |
| 2026-12-18 | Compared [thin and compound lens predictions](docs/reports/active-benchmarks.md#conditional-crl-comparison) for TF57 and generated two derivation PNGs. |
| 2026-12-18 | Animated the [strain-free cube](docs/reports/active-benchmarks.md#strain-free-cube) with synchronized aperture overlap, total transmission, height map and area detector. |
| 2026-12-17 | Rendered the [Manim angular overlap animation](docs/reports/active-benchmarks.md#animated-convolution-and-height-gradient) and checked the analytic intensity and height derivative. |
| 2026-12-17 | Illustrated [TF57 angular overlap](docs/reports/active-benchmarks.md#tf57-angular-overlap) and checked the convolution against direct integration. |
| 2026-12-17 | Added [three TF57 perspective views](docs/reports/active-benchmarks.md#tf57-gradient-summary) with measured detector images and a guide to incidence angle and numerical aperture. |
| 2026-12-17 | Created the [TF57 gradient summary](docs/reports/active-benchmarks.md#tf57-gradient-summary) with 11 Z-sums, ray geometry and measured versus predicted slope removal. |
| 2026-12-17 | Recomputed the TF57 S05 secondary-peak support and strain slopes, benchmarked the aperture estimate, created the scan 8.1 Darfix mosaicity PNG and ran six focused tests. [Active benchmark record](docs/reports/active-benchmarks.md) |
| 2026-12-17 | Organized the active package, experiments, tests and examples. Relocated preserved private products to data/ and pinned historical evidence links. [Layout audit](docs/audits/stage-0b4-layout.md) |
| 2026-12-17 | Verified the historical regression suite and published stage-0b4. [Regression audit](docs/audits/stage-0b4.md) |
| 2026-12-17 | Restored the local DARLING and Darfix environments and replayed the saved TF57 sweep products. [Stage 0B.3](docs/audits/stage-0b3.md) |
| 2026-12-17 | Verified the workspace promotion and preserved the original files. [Stage 0B.2](docs/audits/stage-0b2.md) |
| 2026-12-17 | Inventoried the original workspace, numerical products and environments. [Stage 0B.1](docs/audits/stage-0b1.md) |
