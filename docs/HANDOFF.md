# Rolling handoff

**4C.5 complete for review.** See the [all-layer S05 reconstruction](reports/s05-all.md) and D85. Preserve local `results/s05-4c5-v1` and `review-v2`. The reconstruction fills 77.00% of the envelope and matches 5,888 of 15,112 supplied observations. No independent test was made. Keep both the ordered and adjusted solutions. All 163 tests passed. Pause before 4C.6.

Double-click [S05.cmd](../S05.cmd) in Explorer for the earlier split-sheet workbench. See the [constraint diagram](../experiments/workbench/s05-constraints.svg) and [P05 example](reports/s05-sudoku.md#what-the-layers-order-at-p05). The all-sheet experiment runs separately and leaves its controls unchanged.

## Current research state

The project investigates whether tracking weaker β 110 diffraction populations improves projection-based microstructure measurements. TF57 redo 8.1 and 48 complete 2× layer scans are the principal experimental comparison. There is no HEDM for this experiment. Preserve measured observations, ambiguous associations and the distinction between angular overlap and a physical grain.

Stages 0B.3 and 0B.4 are complete. The project-local environments were restored and the regression checkpoint published as `stage-0b4`. The historical darfix tree remains protected and retained by the owner. The tags `initial-promotion` and `post-consolidation-2B` record earlier checkpoints. Preserve `baseline-pre-consolidation` at `4f1dd08`. See the [0B.3 audit](audits/stage-0b3.md), [0B.4 audit](audits/stage-0b4.md) and [layout](REPOSITORY_LAYOUT.md).

Stages 2A–2C are complete. The 2C code and report were published in commit `504f09b`, after `post-consolidation-2B`. Its wider affine improved high-index correspondence, while shear, apparent size mismatch and segmentation uncertainty remain open. Neither candidate is an adopted production transform. See the [registration report](reports/pct-registration.md), [2C comparison](reports/pct-contrast.md) and [TF57 geometry](reports/tf57-registration.md). The source acquisition for tomo3 remains unconfirmed.

Stages 3A and 3B.1–3B.5 are complete. The [3B.5 cube and slab](reports/grain-cube.md) illustrate merged angular maxima and short chords missed at 5 µm sheet pitch under conditional profiles, equal yield and full acceptance. The owner excluded fingers and deferred GND correction.

## Resume

Revisit [P05 gauge sensitivity](reports/s05-sudoku.md#gauge-volume-sensitivity-at-p05) before quantitative boundary interpretation. For 4C.5 assume shared motion bias and retain the nominal registration. Calibrate the pivot and differential motion between modalities later. Preserve `results/s05-gauge-v1`.

Review [internal PCT support](reports/s05-sudoku.md#internal-pct-support) and D84. The optional 0.50 mask excludes 3,549 test observations and reduces nine-prior recovery from 17.30% to 8.35%. Keep the outer envelope as default. Preserve results/s05-pct-sudoku-v1.

Review [linked S05 inspection](reports/s05-sudoku.md#linked-inspection-and-exact-reversals) and D83. Preserve results/s05-reversals-v1. At (112, 101) both directions have support on all linked faces. P05 has no surviving exact reverse pair. All 153 tests passed. No change to scientific defaults. Pause for owner review.

Review [S05 order proposals and layer priors](reports/s05-sudoku.md) and D82. All 204 crowded rays now enter the experimental solver. Nine odd sheets improved agreement on predicted even-sheet observations from 18.28% to 25.09% with different coverage. P05 failed locally. Keep results/s05-lines-v1, v2, v3 and s05-lines-review-v1. All 152 tests passed. D84 covers the subsequent internal PCT test.

Review [row and column reassessment](reports/sudoku-workbench.md#row-and-column-reassessment) and D81. Open Row 7 example in [Sudoku.cmd](../Sudoku.cmd). At (23,7) the wrong transverse order reverses by step 6. With λ = 2 the synthetic β cylinder reached 98.09% filled and 97.66% angular agreement among filled cells. Center sampling adds unreliable boundary assignments. Preserve results/synthetic/lines-v3 and lines-centers-v1. All 147 tests passed. D82 records the subsequent experimental release.

The [contiguous order example](reports/sudoku-workbench.md#contiguous-orders--2026-12-21) is implemented for β-only 4×4. Pixel (27,43) retains 55 of 720 orders with 2 µm allowance and two under strict overlap with conflicts elsewhere. Both retain truth. At that checkpoint 140 tests passed. Preserve results/synthetic/orders-v1. The later PCT overlay applies to experimental S05.

Use [Sudoku.cmd](../Sudoku.cmd) and the [workbench guide](reports/sudoku-workbench.md). The owner released the synthetic browser prototype with automatic decisions and local session replay. The default lamellar run has many protected conflicts and little provisional coverage. Keep depth assignments conditional. The initial checkpoint passed 136 tests. D80–81 cover the subsequent β-only extensions.

**[4C.4e.2 · Projected angular tracking](reports/projected-tracks.md) complete.** Keep reciprocal links as the reference and projected identities provisional. The G0/G9 bridge and identical mirrored observations preclude unique depth claims. The subsequent release covers the synthetic workbench.

**[4C.4e.1 · Scoring and observation audit](reports/observation-audit.md) complete.** Use shared physical correspondence. Keep the mirror and weak crop as dependent controls. Signed apertures help isolated profiles but close peaks can exchange signal. Preserve results/synthetic/4c4e1-v1 and 4c4e2-v2. Both checkpoints are local. All 127 tests passed.

**Work Package B complete.** Preserve the [benchmark report](reports/sudoku-benchmarks.md), `results/synthetic/work-b-v3` and both frozen suites. Native 1 × 1 at 3σ improved observability but did not generally improve correct recovery. Lower integration thresholds reduced resolved peak intensity bias. The identical-projection boundary pair freezes the depth ambiguity for 4C.4f.1. Review the scope and spatial metrics with Astra High before starting it.

**Work Package A complete.** The [registered volume export](reports/registered-volumes.md) places all 48 excursion-corrected 2× layers and PCT on a common 0.65 µm grid for MATLAB figure preparation. Preserve the local registered-a-v1 product and fine-pitch demonstration. The stage is independent of Sudoku. Pause before 4C.4f.

The [2D.2 shear-free fit](reports/stack-without-shear.md) matched the wider affine's reserved internal correlation. See [2D](reports/stack-displacement.md) for the +14.03 µm samx excursion. Preserve native geometry and `stack-v1` and `stack-noshear-v1` under `results/pct_registration/` with their parents.

Read [3C](reports/s05-blind.md) and D66. Signed S05 recovery reproduced 42 noise levels. Blind fits recovered G0/G9 at U = 8 µm. At 35σ, 176/360 asymmetric singles split and the recovered slope was only .00008°/µm for an imposed .0040°/µm. Keep the 6σ DARLING baseline. Preserve results/synthetic/3c-v1 and use score-v2 with figures-v2.

Read [4A](reports/s05-experimental.md) and D67. Preserve results/s05-4a-v2. P05 #13 favored one template while its correlated neighbor favored two. Twelve of 37 historical targets admitted internal pairs, nine passed both layer checks and five retained both exact sources across four shifts. The held-neighbor check (D68) slightly increased coverage but reduced match share. Preserve continuity-v1.

Read [4B](reports/s05-populations.md) and D69. Preserve results/s05-4b-v1 including review-v2. Native multipeak tracking gave most of the increased layer coverage. Keep unmatched observations and both weighting schemes. Columns 146–155 have now been scored. Preserve unexamined strips for future evaluation. The owner released 4C.1–4C.4 on rows 88–112.

Read [4C](reports/s05-inclined.md) and D70. Preserve results/s05-4c-v2 and review-v1. Using the archived 12-count projection, row continuity expanded edge reach from 31 to 148 or 150 of 8,832 eligible observations. Nine seeds were conditional. P05 stayed unresolved. Contrast sensitivity limits depth claims. The owner released 4C.4a/b.

Preserve [4C.4a/b](reports/phase-partitions.md), results/s05-4c4a-v1 and synthetic/4c4b-beta-v1, 4c4b-plates-v2 and 4c4b-review-v1. Even perfect β masks allowed false depth continuity. The β-only hybrid achieved 40.8% angular precision at 83.2% coverage.

Read [4C.4c](reports/phase-path-correction.md) and D72. Parallel edges now use minimum cost. At .50, 69,956 S05 voxels changed classes, with −0.32% net candidate β volume. Fixed reach was stable, while reselection could change reach. P05 remains unresolved. Preserve results/s05-4c4c-v3 and review-v2. All 89 tests passed. See the 4c4c tag. The [roadmap](ROADMAP.md) records the 100 µm cylinder, finite lamellae, directional propagation, partial occupancy and independent PolyProc2 validation.

Read [4C.4d](reports/cylinder.md) and D73. Preserve results/synthetic/4c4d-cylinder-v1 and review-v2. All 15 parents survived. At 6.25 µm empirical hybrid correctness increased from 8.8% to 28.8% with no internal depth splits. Commit 22c2a77.

Read [4C.4e](reports/lamella.md) and D74. Preserve results/synthetic/4c4e-lamella-v1 and review-v1/suite.json. Finite plates restored access but multiple populations in one interval still collapsed. Thin plates caused false joins despite correct angles. All 102 tests passed. Commit 61248fa. The owner authorized publication of both checkpoints on main. Numerical products remain local. Review spatial scoring and the reserved set with Astra High. Pause before 4C.4f.

The strain-gradient investigation was closed by the owner. Optical calibration and sign uncertainties remain documented in [active benchmarks](reports/active-benchmarks.md). Height-dependent ccmth, 10× layer comparisons, quantitative PCT inversion and production GND correction remain future work. See [decisions](DECISIONS.md), [literature](LITERATURE.md), [data model](DATA_MODEL.md), and [interoperability](INTEROPERABILITY.md) for the relevant task.
