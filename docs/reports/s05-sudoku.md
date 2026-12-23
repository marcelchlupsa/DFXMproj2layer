# S05 · Transverse propagation and selectable layer priors

The [internal PCT comparison](#internal-pct-support) adds registered contrast and phase-score views alongside optional solver constraints. The original results below use the outer envelope.

2026-12-21 · [Comparison figure](../../results/s05-lines-review-v1/s05.png) · [Sweep CSV](../../results/s05-lines-v2/sweep.csv) · [Width sensitivity](../../results/s05-lines-v3/sweep.csv) · [Independent checks](../../results/s05-lines-review-v1/review.json)

**The projection-only rule transferred poorly.** Nine supplied sheets increased the number of held-out angular matches from 751 to 1,299 of 7,509 observations. A stable nine-peak order at P05 failed its local test. Keep these assignments provisional.

Double-click [S05.cmd](../../S05.cmd) in Windows Explorer. It starts a local server and opens S05 directly, independently of VS Code and the chat. Keep its command window open while working. If the browser does not open, copy the printed URL. Press Ctrl+C or close that window to stop. Launch the file again for each new visit. The local project environment and private inputs must remain in place.

**Save view** stores the applied choices and selection in the browser. Reopen with the same browser profile and port to restore it. The launcher prefers port 8765. A second instance uses a temporary port with separate storage. Custom comparison history lasts until reload. Use **Save CSV** to keep it.

See the [linked inspection guide](#linked-inspection-and-exact-reversals) and [example screen](../../results/s05-reversals-v1/linked-review.png). Select a subset of odd layer IDs 23–39 and choose **Run selection**, or compare six presets with **Sweep 0–9 sheets**. Weight zero restores projection-only inference. Each solve restarts from zero messages. Click a history entry for its sheet results and P05 detail.

## What the layers order at P05

![How the S05 constraints interact at P05](../../experiments/workbench/s05-constraints.svg)

A projection row samples an inclined plane. Fixing the column selects a ray in that plane. Each registered horizontal sheet intersects the plane along a line and samples a limited depth range on the ray. The demo rounds the registered position to a projection pixel and uses one depth bin center. Finite sheet width, binning and registration error can move the effective intersection.

For the 2026-12-23 check, use ray 3147 at (125, 100) in the archived outer-envelope run. Verify the digests in `results/s05-lines-v2/baseline.json`. Join `baseline.h5` eligible indices to `projection/local_rank` in `results/s05-4c-v2/rays.h5`. For each in-envelope odd-sheet observation on this ray in `reference.h5`, compare its center with all nine eligible centers using the Euclidean 0.10° gate. Layers 27, 29 and 33 each have exactly one candidate. Layer 31 abstains. Peak numbers are local labels.

Index the nine ranks with the rows of `proposals/3147`. **19 of 128** contain #7 before #4 before #5, allowing other peaks between them. This is a diagnostic count. The solver scores all 128 by distance and neighbor support. Its final order respects those three matches but fails the local held-out test. A future comparison could use high-confidence relative order while generating proposals, keeping ambiguous associations and testing order separately from intensity-derived boundaries. No such filter was applied here.

## Gauge volume sensitivity at P05

2026-12-23 · [Strain and 2θ](../../results/s05-gauge-v1/strain.png) · [Motor rotations](../../results/s05-gauge-v1/motors.png) · [Values, software and hashes](../../results/s05-gauge-v1/summary.json) · [Calculation](../../experiments/s05_gauge.py)

Reproduce from the repository root with `.\.venv-darling\Scripts\python.exe -I -B experiments\s05_gauge.py s05-gauge-repeat1` using a fresh results name. Both sensitivities use the registered 54-bin P05 outer path (143.38 µm) as a length scale. The nominal straight beam is at 18.017274° and the 4 × 4 detector bin spans 1.839 µm in each transverse direction. The calculation assumes the plane of focus bisects this path. These are geometric sensitivities. They do not measure a probability distribution for the location of a grain.

**Strain.** Reconstruct both [slope subtractions](active-benchmarks.md#tf57-gradient-summary) from the archived moments. At fixed wavelength and fixed incident direction, take the nominal angle as a reference and assign a fractional spacing change ε along the reflection. Bragg's law gives sin(θ′) = sin(θ)/(1 + ε). A ray reaching the same object-plane point shifts normally by s tan(2θ′ − 2θ) at distance s along the nominal ray. This isolates the incremental strain term. The 5.96603° ccmth reference and the selected scan 8.1 wavelength differ. No absolute zero-strain alignment to the optical axis is inferred. A contributing population must still satisfy diffraction and objective acceptance. See [Poulsen et al.](../literature/Poulsen2021JApplCryst.pdf), PDF pp. 4 and 10.

Across 1,992 interior S05 bins the 95th percentiles of absolute residual are 496 and 510 µε. Positive perturbations of those sizes move the path edge 11.3 and 11.6 nm at 71.69 µm. A shift of about 55 µm at the objective for the first perturbation describes pupil illumination. The ccmth centroids combine populations and can conceal larger local strains.

**Motor motion.** Take the [ID03 stack](../literature/Isern2025SRI.pdf), PDF pp. 3 and 8, and [Poulsen et al.](../literature/Poulsen2021JApplCryst.pdf), PDF p. 4, Eqs. 4–6. Assume the recorded readings follow those axes and signs. With x downstream, z up, active rotations and column vectors, R = Ry(−μ) Rz(ω) Rx(χ) Ry(−φ). For each nominal lab ray point x and common pivot p, map to the midpoint pose as p + R₀ Rᵀ (x − p). Intersect with the cross section at each axial distance. The reference is the midpoint of each measured motor range. At ω = −90° and χ near zero the φ axis is nearly parallel to the outgoing ray, reducing its effect on inclination. Rotation of an off-axis pixel can still be substantial. Compare a centered pivot with one displaced −50 µm along the imaging normal. Neither pivot is calibrated.

Under the centered assumption the nine eligible peak centers reach at most 1.011 µm displacement at the ends. At the nominal odd-sheet matches above, #7, #4 and #5 give 0.753, 0.091 and 0.416 µm respectively. These shifts are relative to the reference pose. Layers also move during their angular scans, so shared rotations can cancel in relative comparisons. The historical registration may already absorb some effects. Avoid adding the full scan envelope to every match. Calibration would require pivot, encoder zeroes, translation and common-frame checks for both modalities.

Input digests, the Bragg identity, first-order derivatives and the two output images were checked. An independent forward rotation of the nine computed end points recovered the detector center within 3 × 10⁻¹⁴ µm numerical error. This tests the calculation under the assumptions. Neither the registered paths nor the solver were changed.

## Frozen comparison

Use [4C](s05-inclined.md) TF57 redo 8.1 at 5.973240°, 4×4, zero-based columns 2–253 and rows 88–112. The 25-row strip includes S05 proper at rows 98–102. Preserve the historical 12-count threshold, 13,881 DARLING domains, 8,832 eligible observations, reciprocal links and measured two-coordinate centers. Below-cut observations are censored. Assign length proportional to native assigned area under complete detection, equal yield and one segment per peak. Residual background, internal phase gaps and merged or missing populations violate these assumptions. No 4A inferred component replaces a peak.

Retain the outer span of [model C](stack-without-shear.md) PCT bins with at least half the sampled centers above 17.25. The envelope matches all 6,300 earlier spans. This uses the registered sample exterior and bridges internal gaps. It does not identify β. Each depth bin covers two native rows and 2.6552 µm along the registered ray in the envelope. D increases with saved layer row at fixed sheet height. Keep the [synthetic](sudoku-workbench.md#row-and-column-reassessment) column weight 1, feedback 0.25, conservative boundary rule, 2 µm margin and drift, and three rounds. Freeze the projection solution before opening the [4B](s05-populations.md) D23 layer catalog. Historical registration already used layers.

**Expanded search.** The initial six-peak solver leaves 204 of 2,053 occupied rays outside enumeration, including the nine-peak P05. Reproduce its assignments exactly before expansion. For each higher-count ray, transfer up to eight surviving midpoint vectors from each already modeled face neighbor using accepted angular links. Grow simultaneous shells of 182, 20 and 2 rays. Propose ranks for unmatched peaks by sampling their positions over the chord. Include cyclic orders and exact reversals so each peak can occupy any rank. Favor orders with small summed midpoint disagreement to the closest vector on each contributing face, capped at 8 µm per link. Fixed proposal seed 41321. Recompute both directions on both axes, allowing reassessment of every retained proposal. All 204 crowded rays now enter inference with all their peaks. For seven to eleven peaks the proposal list is incomplete. A single survivor cannot certify uniqueness.

## Scoring and priors

Register each eligible measured layer observation by the saved TF57 transform and round to the nearest detector site. Use the measured layer row to index the same depth grid. All 2,800 observations in rows 98–102 landed within their saved 4B footprints. This checks implementation only. The actual footprint, phase and angular response remain uncertain. Among 15,226 eligible observations in the strip and crop, 15,112 lie inside the envelope. Keep 7,509 even-sheet observations fixed for evaluation. Odd and even sets have no common ray–depth bins. These are development checks with correlated observations, previously studied scans and common registration.

Each supplied sheet contributes at most one vote per projected ray and bin. Pool eligible alternatives within 0.10° of a projection peak. For each order, let d be the nearest distance from the measured bin center to a matched segment. Add a cost of w × [1 − exp(−0.5 × (d / pitch)²)] with the local minimum removed. Sites without a compatible peak abstain. Use this cost in each outgoing message and once in the local decision. The width is one bin and the exploratory strength w is 8 µm equivalent. The proposal list stays independent of layer evidence.

Fill uses all 94,653 envelope bins. Coverage counts held-out observations with an assignment. Agreement counts predictions within Euclidean 0.10° in (φ, µ) divided by available predictions. Recovery divides matches by all 7,509 held-out observations. Multiple layer peaks at one site count separately. No full-volume truth is available. These measures differ from the synthetic β-cell scores.

| Supplied sheets | Envelope fill | Coverage | Agreement | Matches | Recovery |
|---|---:|---:|---:|---:|---:|
| None, six-peak limit | 47.17% | 44.84% | 20.23% | 681 | 9.07% |
| None, expanded | 55.17% | 54.71% | 18.28% | 751 | 10.00% |
| 31 | 61.17% | 60.59% | 23.01% | 1,047 | 13.94% |
| 29, 33 | 63.15% | 61.87% | 21.22% | 986 | 13.13% |
| 27, 31, 35 | 64.06% | 64.35% | 23.26% | 1,124 | 14.97% |
| 23, 27, 31, 35, 39 | 64.83% | 65.02% | 23.15% | 1,130 | 15.05% |
| All nine odd sheets | 68.52% | 68.96% | 25.09% | 1,299 | 17.30% |

Counts and placement vary together. The single central sheet outperformed the pair at 29 and 33 on recovery. Across all nine priors at strengths 2, 4, 8 and 16 the match counts were 1,208, 1,279, 1,299 and 1,284. These comparisons establish no universal optimum.

- On shared predictions, agreement increased from 20.35% to 25.85% with nine priors. Across all test observations the change includes 777 gained and 229 lost matches.
- On 2,731 observations also predicted after reversing the assisted depth assignment, nine priors gave 712 hits, projection alone 564, the largest eligible projection integral 622 and reversal 464. Even permitting any eligible peak at that pixel regardless of depth matched only 1,494. The nearest-pixel assumption and missed angular contributions limit what order inference can achieve.
- On 1,022 held-out observations from crowded rays only, unassisted agreement was 28/312 and assisted agreement 93/502. Doubling the proposal count from 128 to 256 changed 488 of 3,986 shared assignments there with priors. Overall assisted hits changed from 1,299 to 1,295.
- At P05 (125,100) the 128-order run retained three orders and assigned 6/54 bins without priors. At 256 it retained nine and assigned none. Both assisted runs assigned 46/54 bins with local IDs 7 → 15 → 4 → 12 → 13 → 5 → 9 → 8 → 11. Four of six withheld observations received predictions. All four were wrong under the angular test. Two observations at layer 30 fell in an unresolved bin. Check spatial footprint and missing components before interpreting boundaries.

## Reproduction

Use fresh directories. Manifest hashes guard the [inputs](s05-inclined.md). The [driver](../../experiments/s05_sudoku.py) saves eligible indices, source IDs, envelope, proposal banks, offsets, alternative costs, memberships, layer coordinates, per-peak reference errors and all sweep assignments. Owner values index the eligible array, with −1 unresolved. Proposal ranks use zero-based indices within that ray. The UI translates them to local observation IDs. See [proposal generator](../../src/dfxmproj2layer/sudoku_expand.py), [sheet costs](../../src/dfxmproj2layer/sudoku_priors.py), [review](../../experiments/review_s05_sudoku.py) and [tests](../../tests/test_s05_sudoku.py).

```powershell
.\.venv-darling\Scripts\python.exe -I -B experiments/s05_sudoku.py s05-lines-check --width 0
.\.venv-darling\Scripts\python.exe -I -B experiments/s05_sudoku.py s05-lines-a --width 128 --sweep
.\.venv-darling\Scripts\python.exe -I -B experiments/s05_sudoku.py s05-lines-b --width 256 --sweep
.\.venv-darling\Scripts\python.exe -I -B experiments/review_s05_sudoku.py s05-lines-a s05-lines-b s05-lines-review
.\.venv-darling\Scripts\python.exe -B -m unittest discover -s tests
```

All 152 tests passed, including exclusion of even-sheet labels from the prior and a zero-strength replay. Browser verification covered the preset sweep and a custom three-sheet selection. No production registration, phase or peak-selection convention changed.

## Linked inspection and exact reversals

2026-12-21 · [Pass counts](../../results/s05-reversals-v1/passes.csv) · [Final checks](../../results/s05-reversals-v1/reversal.json) · [Replay](../../experiments/s05_views.py) · [Independent enumeration](../../experiments/review_s05_reversals.py)

Start from **Projection only** at P05. Under **Remaining candidates**, choose **Pairs supported on all linked faces** and click **Next reverse pair**. With 128 proposals on crowded rays and the final pass selected, this takes you to (112, 101). The surviving orders are 6 → 4 → 5 and 5 → 4 → 6. The long central segment retains its identity. The ends exchange places. Three faces link only one peak each. The remaining face has four surviving neighbor orders and supports each direction with two of them. The two alternatives differ by 0.62 µm equivalent. A small gap has no probability interpretation.

**Counts after 12 directional passes.** All 1,983 rays with at least two eligible peaks start with symmetric proposal sets. A pair requires two distinct surviving permutations in exactly opposite sequence. Each pair counts once. A ray can contribute several pairs. These are different from the reversed-depth control, which reflects an entire inferred map for scoring regardless of which orders survived.

| Diagnostic | Projection only | Nine priors, strength 8 |
|---|---:|---:|
| Rays with several orders | 1,117 | 965 |
| Rays with any exact reverse pair | 529 | 69 |
| Exact pairs across those rays | 1,081 | 127 |
| Rays with a best order whose reverse survived | 440 | 58 |
| Rays with both directions tied at minimum cost within 1e−9 | 22 | 1 |
| Rays with a pair supported on every usable face | 51 | 5 |

The last row independently checks each survivor against each linked face with at least one compatible proposal pair. For each face, each orientation must be compatible with some currently retained neighbor order. The supporting order can differ between orientations and between faces. At least one usable face is required. This local check does not prove a globally consistent extension. It leaves all solver outputs unchanged. Soft penalties permit a broken link at cost 8 µm equivalent. Each retained order only has to finish within 2 µm equivalent of its ray's minimum. Messages also draw on alternatives outside the final retained set. Thus several surviving orders can have little direct support in the final neighborhood.

At P05 the unassisted three orders contain no exact reverse pair. The best order's exact reverse costs 8.14 µm equivalent more. With all nine priors the difference is 28.26, including 20.33 from the sheet cost. The local failure against held-out observations still applies.

### Reading the page

- Click a detector pixel in either map or use arrows in Projection. The row selects the inclined slice. The column selects the depth–height section. The displayed projection defaults to columns 69–178, with all 252 available. Layer mosaicity uses the largest eligible integral in each native layer pixel. The two teal lines mark the projected strip boundaries. **Follow D** chooses the nearest available sheet at the selected depth. Sheet display is independent of which priors were supplied.
- In **Angular observations**, select a measured domain to highlight its possible depth bins. Ineligible observations remain visible. Segment bars use local IDs and measured Darfix colors. Click a cost to compare that order with its exact reverse. Positive directional differences favor the selection. Each direction includes upstream evidence and feedback. The neighbor table shows final or current compatible counts on each face. Hover for linked IDs and click to navigate.
- **Start** displays all prepared orders before the four-direction reassessment. The crowded-ray shortlist already uses the initial low-count solution. Each **Step** replays one pass, starting with +U, −U, +v, −v. The displayed margin, counts and scores are conditional on that pass. The local column in the pass log tracks one pixel. The remaining columns summarize the field. The comparison history and P05 summary always describe the final pass.
- The 3D view is a nominal rendering of the registered strip's outer spans. Height is relative to layer 30 and the depth display uses native crop bins. The physical length scale for scoring remains the registered arc pitch. No α segmentation, unmeasured sheet intensities or experimental truth volume are synthesized.

Reproduce the archived check with a fresh output name using `./.venv-darling/Scripts/python.exe -I -B experiments/review_s05_reversals.py s05-reversals-v2`. An independent tuple comparison counted reversals in each of the six archived combinations. Replayed baseline and nine-prior costs agreed within 1e−9, with identical assignments. All 153 tests passed. Browser checks covered stepping, neighbor and sheet navigation, the preset sweep, the two pair maps and saved-view replay.

## Internal PCT support

2026-12-21 · [Workbench screenshot](../../results/s05-pct-sudoku-v1/workbench.png) · [Comparison CSV](../../results/s05-pct-sudoku-v1/comparison.csv) · [Manifest](../../results/s05-pct-sudoku-v1/paths.json)

**Keep the outer envelope as the default.** The linked PCT panel is available for every run. Click the same column and D bin in either inclined view. Select grayscale, corrected β score, candidate mask or mosaic over PCT. The depth–height panel can display the same field. In Measured sheet, choose **Layer vs β mask** to locate projected layer evidence admitted in teal or excluded in rust. Only the portion intersecting the S05 strip is sampled. The measured sheet display uses the nearest registered S05 bin, with the same mapping as the comparison.

The registered grayscale is the mean over model C tomo3 voxel centers in each [4C bin](s05-inclined.md), clipped to 17.25–52.75 for display. The [corrected 4C.4c edge score](phase-path-correction.md) is averaged over mapped centers separately. A low score may indicate α, exterior, artifacts or mixed material. The score does not supply phase truth. All modes use the original 94,653-bin outer span, the same projection-derived orders and fixed 7,509 even-sheet test observations. No threshold was calibrated to the held-out data.

Change **Use PCT**, then **Run selection** to change inference. Changing display panels alone preserves the solution.

- **Outer envelope only** allows the full span. With no layer priors this reproduces the earlier projection-only run.
- **Weighted β path** allocates integrated area along cumulative length weighted by 0.10 + 0.90 × score. The exploratory 0.10 floor preserves all bins. Convert endpoints back to physical coordinates before computing neighboring overlap and prior distance.
- **β mask** selects bins at or above the chosen score. Allocate area along the concatenated retained runs, then restore physical gaps. A peak can span separate runs. Shared length counts only material present in both paths. Drift uses the same 2 µm tolerance on physical support. Excluded sites give no prior. Reverse the order of available bins for the reversal control. A fully masked ray keeps its observations and receives no depth assignment. The segment bars show cumulative path fractions. The Order strip shows actual depth support including gaps.

At P05 the 0.50 cutoff left 32 of 54 bins in six runs. Across S05 it left 34,615 bins and excluded all depth support for 245 eligible peaks on 98 rays. The same cutoff masked 3,549 of 7,509 test observations. These observations stay in the coverage and recovery denominators.

| PCT mode | Hits without priors | Predictions with nine priors | Hits with nine priors | Agreement with nine priors | Recovery with nine priors |
|---|---:|---:|---:|---:|---:|
| Outer envelope | 751 | 5,178 | 1,299 | 25.09% | 17.30% |
| Weighted | 688 | 4,591 | 1,022 | 22.26% | 13.61% |
| Mask ≥ 0.30 | 518 | 2,537 | 722 | 28.46% | 9.62% |
| Mask ≥ 0.50 | 469 | 2,136 | 627 | 29.35% | 8.35% |
| Mask ≥ 0.70 | 409 | 1,699 | 492 | 28.96% | 6.55% |

With all nine odd sheets at strength 8, on the 1,578 observations predicted by both outer and 0.50 mask runs, matches rose from 488 to 499. Across the whole test set the mask gained 239 and lost 911 matches. At P05 it assigned 24 of 54 bins and matched zero of six test observations. The observed disagreement warrants checking registration, finite footprint and segmentation before making internal phase masks binding.

The [comparison driver](../../experiments/check_s05_pct.py) checks archived unmasked costs within 1e−9 and assignments exactly, writes per-order costs, memberships, masks, observation IDs and held-out errors, and preserves the earlier products. Run with a fresh name using `./.venv-darling/Scripts/python.exe -I -B experiments/check_s05_pct.py s05-pct-sudoku-v2`. See [material geometry](../../src/dfxmproj2layer/sudoku_material.py) and [regression checks](../../tests/test_s05_pct.py). All 157 tests passed. The browser reproduced the weighted and 0.50 results, selection, stepping, layer conflict view and saved-view replay.
