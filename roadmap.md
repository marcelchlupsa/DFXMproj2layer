# TF57 projection and ex situ mosaicity

2026-12-17 · [Stage 0B.4](docs/audits/stage-0b4.md) verification passed and awaits owner review. All eight checks passed. The TF57 and S05 replays reproduced the recorded products within the audit limits. See [D32](docs/DECISIONS.md).

2026-12-17 · [Stage 0B.3](docs/audits/stage-0b3.md) complete for review. Rechecked the four isolated TF57 outputs against preserved products. Stage 0B.4 awaits separate release.

2026-12-17 · [Stage 0B.3 checkpoint](docs/audits/stage-0b3.md). Tagged the promoted checkout locally as initial-promotion at 340b68a. Rebuilt both environments, verified versions and imports, and matched the TF57 input counts and four sweep products in isolation. Stopped for owner review per [D31](docs/DECISIONS.md). Stage 0B.4 awaits release.

2026-12-17 · [Stage 0B.2 verified](docs/audits/stage-0b2.md) in the promoted Git root. The owner confirmed the helper result. [D30](docs/DECISIONS.md) records the publication decision. The [handoff](docs/HANDOFF.md) summarizes the research context and pending scan 8.1 figure. Stage 0B.3 awaits explicit release.

2026-12-17 · [Stage 0B.2 transition](docs/audits/stage-0b2.md) prepared on main per [D29](docs/DECISIONS.md). Private copies and the historical 277-file checksum passed. Follow the [handoff](docs/HANDOFF.md) for acceptance at the new root. No new scientific results or Stage 0B.3 release.

2026-12-17 · Adapted [audit and compatibility rules](AGENTS.md) from PolyProc2. [0B.1 inventory](docs/audits/stage-0b1.md) complete. Verified public refs and inventoried the outer products and environment risks. Review 0B.2 before any move. No analysis changes.

**2026-12-17 · Stage 0A.** Use [the staged plan](docs/ROADMAP.md) and [handoff](docs/HANDOFF.md) for current work. The dated A–C log below preserves the original depth question, its priorities and experiment decisions. D24 updates the objective. No later experiments are released.

Updated 2026-12-16 · [Decision log](decisions.md) · Workspace rules (local only)

**Question.** How many angular populations in the ex situ layers can we recover from a single TF57 projection, and when can we associate them with particular depths?

**Current position.** The [S05 three-dimensional connectivity test](s05_connect/README.md) is complete for review. Eleven of 37 blends have strict local paths. Three also pass both projection shape checks. Retain distinct source identities. Full-field processing, C2–C3 and α inference remain pending.

## C1 · Slice comparison

**D23 · S05 layer connectivity complete, 2026-12-16.** [All 37 pairs](s05_connect/summary.png) and [paths](s05_connect/paths.png). At 0.15° 26 connect, including 18 short paths. Eleven pass the strict 0.10° rule. (121, 98), (96, 99) and (132, 100) also pass both projection shape checks. P05 fails at 0.15°. Keep graph labels provisional. No C2 release.

**D23 · Endpoints recovered, 2026-12-16.** All 71 unique endpoints (local only) match the full layer cache with native angular-profile cosine ≥0.985. The layer catalog (local only) contains 114,121 peaks across layers 16–47. At 0.15° neighbor tolerance, 26 pairs connect but only 18 have a short path. Large components contain multiple peaks per voxel. Check local paths against stricter limits and shuffled data.

**D22 · S05 follow-up complete, 2026-12-16.** Peak ranking (local only) combines shared intensity and neighboring-bin support. AUC is 0.805 at 6σ but only 0.570 for newly recovered 3σ secondaries. [DARLING example](s05_review/climb.png), [noise test](s05_review/noise.png), [merging tests](s05_review/joins.png) and [overview with scales](s05_review/overview.png). Keep weak candidates separate pending review. No change to the reference threshold or release of C2.

**D22 · Initial diagnostics, 2026-12-16.** The threshold sweep (local only) found 2,249 additional maxima at 3σ. Background resampling (local only) suggests about 1,720 background-like additions across the full slice. The fixed-pair tests (local only) show 8 of 37 pairs merged in the registered sum. A half-bin path shift changes 20 classifications in at least one direction. Check detector averaging next.

**D21 · S05 obscured peaks test complete, 2026-12-16.** The user selected 4×4. Reused D20 layers 24–36 and measured 8.1. The strict >10% screen selects evidence while preserving the full sum. [Overview](s05_hidden/overview.png) and [methods](s05_hidden/README.md). Stop before C2.

**D21 · First results, 2026-12-16.** Projection catalog (local only) gives 1,168 supported secondary peaks among 1,354 eligible. Blend test (local only) found 37 candidate domains. Removing the offset layer degraded shape agreement inside the peak and its immediate neighborhood in 19 cases. Shift checks (local only) reduce matches. Inspect P05 and its neighbor at (125, 101), plus a case that fails the removal check.

**D20 · S05 raw rerun complete, 2026-12-16.** [P05 angular comparison](s05_raw/angular.png) and [individual pixels](s05_raw/detail.png). Averaged raw detector samples at 1×1, 2×2 and 4×4, estimated a frame median in columns 32–159 and 864–991, removed a pixel median from every seventh exposure, then applied a six-standard-deviation cutoff estimated separately per scan and bin size. Native DARLING assignments precede projection. [Read-back](s05_raw/verify.py) reproduced all three predictions exactly from the stored peak contributions. P05 raw means summed over angles (local only) agree before processing. Thresholds affect retained signal. Reserved-angle cosine (local only) improved from 0.675/0.712/0.756 with nine layers to 0.679/0.719/0.765 with 13. Review before changing the window elsewhere.

**D19 · [P05 intensity audit](s05/intensity_audit.py) complete, 2026-12-16.** With preprocessing fixed, all three resolutions preserve the area-averaged angular sum of 2723.38. Raw maxima decrease from 700 to 651.5 to 531.6875. The earlier maxima describe area means after separate background and threshold choices. All DARLING labels conserve retained intensity within each run. Review preprocessing before attributing changes to resolution.

**D19 · P05 display check complete, 2026-12-16.** The original angular panel averages each resolution over the same footprint. Measured maxima vary by less than 0.4% after averaging. [Brightest angular samples before averaging](s05/p05_maxima.png) occupy 7, 4 and 1 distinct settings at 1×1, 2×2 and 4×4. Review rank sensitivity to noise before assigning physical meaning.

**D19 · S05 resolution test complete, 2026-12-16.** Compared no additional averaging and 2×2 against 4×4 with layers 26–34 around median layer 30, fixed A2–A3 transform and unchanged angular sampling. The acquired images already include 2×2 detector binning. [Results](s05/README.md) and [P05 detail](s05/detail.png) are ready for review.

**S05 motor audit, 2026-12-16.** Readbacks (local only) and all frames (local only) confirm alternating sweeps. Both μ axes have 40 settings. Layer μ starts one step higher, with 39 shared centers within 0.000129° after the index shift. The φ steps differ (0.1125° vs 0.1000°). Checked the existing interpolation and 37 × 39 common mask. Test noise-adjusted cutoffs alongside the original 12 counts.

**D17 · Scope, 2026-12-16.** Interpret slices as five-row horizontal bands centered at detector rows 41, 56, 71, 85, 100, 115, 130, 145, 161 and 176. Use all unmasked columns and test all 48 complete 2× layers. Preserve every nonzero modeled contribution. Keep the A2 transform and A3 gains fixed, show the effect of row weighting, and flag uncertain registration. Keep angular coincidence distinct from depth identification.

**C1 · Layer sets, 2026-12-16.** [One layer, central window and full stack](tf57_slices/subsets.png) compared on 352 reserved angular settings. In S03–S07, 7–9 layers selected on the training settings retain 90.1–95.4% of the full predicted test signal. All contributors give the best local angular agreement in these five bands. Exact sets (local only) and scores (local only) include both limits of the sampled stack. Read-back checks (local only) passed.

**D18 · Review point, 2026-12-16.** Inspect the [overview](tf57_slices/overview.png), [S04 angular maps](tf57_slices/S04_angles.png), [individual pixels](tf57_slices/rays.png) and [peak contributions](tf57_slices/peak_layers.png). Of 8,358 eligible S03–S07 peaks, 4,529 have multiple candidate layers at 0.15°. This drops to 2,728 if each layer must supply at least 10% of the screened overlap. Keep the thresholds exploratory and preserve all contributions. S01–S02 reach the stack end. S08–S10 draw heavily from layers with uncertain registration. Review sensitivity (local only) and coverage before interpreting depth or expanding the batch.

## B4 · Review point

**D15 · User decision, 2026-12-16.** Use DARLING segmentation. Missing shoulders are acceptable. This resolves D04 and supersedes D14 for the primary detector. Keep every native detection, including weak and competing observations. No extra Gaussian split is required.

**D16 · Proposed for review, 2026-12-16.** Keep the screened spatial links as provisional hypotheses alongside both original assignments. Keep weak detections and alternative links accessible. Review [neighboring pixels](tf57_links/neighbors.png), [competing matches](tf57_links/ambiguity.png), [spatial continuity](tf57_links/spatial.png) and [failure cases](tf57_links/stress_tests.png). A shared group via indirect links cannot settle a disputed match.

## Review point · B1–B3

1. **B1** · [Preprocessing](tf57_peaks/preprocessing.png) and [12 measured angular maps](tf57_peaks/panel.png).
2. **B2** · [One pixel in detail](tf57_peaks/example.png), [known synthetic peaks](tf57_peaks/controls.png) and [threshold and row-gain sensitivity](tf57_peaks/stability.png).
3. **B3** · Verified catalog (local only) and [reader example](tf57_peaks/README.md#b3--reading-the-catalog).

**D13 · User direction, 2026-12-16.** Assume no voids in the two-phase specimen for this analysis. A diffraction gap can still arise from limited coverage, orientation, thresholding or energy selection. Preserve absolute intensities and compare results with and without row gain. Gain belongs to the forward prediction. Keep the original TF57 measurement unchanged.

**D14 · For review, 2026-12-16.** Retain all native DARLING candidates and challenge possible splits and merges with weighted mixtures. Automatic component selection is unresolved. At P01 the tallest sample and the largest integrated intensity belong to different domains. Keep both rankings. See [evidence and limitations](tf57_peaks/README.md) and the initial [D04 proposal](decisions.md#d04).

## A · Match the acquisitions

| ID | State | Work and evidence for review |
|---|---|---|
| A1 | Done | Use 8.1 for the primary comparison. Record the small monochromator mismatch in [D01](decisions.md#d01). |
| A2 | Initial registration tested | 48 complete 2× layers, ffsel −60, samz steps near 5 µm. [Geometry and training](tf57_match/geometry/WORKFLOW.md). Held-out median shift discrepancy 0.51 bin in layers 16–47. Layers 0–15 are unresolved. Physical fiducials and absolute calibration remain open. |
| A3 | Pre-peak comparison complete | [Full results and D08–D10](tf57_match/full/FINDINGS.md). [Held-out comparison](tf57_match/full/heldout.png) gives spatial cosine 0.521 without and 0.763 with a smooth row gain. Local angular cosine stays 0.700. Peak-level comparisons await review. |

The same detector index can represent different sample positions in the two acquisitions. A vertical stack of layer pixels is the simplest hypothesis to test. Keep actual ray inclination, finite width and projection through depth explicit. Report any assumptions about attenuation, missing layers and exposure scaling.

## B · Preserve angular populations

| ID | State | Work and evidence for review |
|---|---|---|
| B1 | Pilot complete | 12 locations (local only) and measured inputs (local only) with measured grid, background, masks, retained distributions, COM and covariance. P12 has no retained 8.1 signal. |
| B2 | DARLING selected | Panel comparison (local only), synthetic controls (local only), two-component diagnostic (local only), gain comparison (local only). D15 accepts unresolved shoulders. |
| B3 | Prototype verified | Indexed catalog (local only) and peak table (local only). Read-back tests (local only) passed for all 105 IDs, unsampled versus empty pixels, zero, one and multiple detections, and a neighboring rank swap. |
| B4 | Local pilot complete | [Results and methods](tf57_links/README.md) cover 13 × 13 windows centered on all 12 B1 locations. Compared direct and contextual assignments, preserved candidates and tested crossings, discontinuities, rank swaps and branches. Group table (local only) and screened links (local only). |

### B3 · Proposed HDF5 layout

The [panel prototype](tf57_peaks/README.md#b3--reading-the-catalog) implements this layout for the sampled bins. The association table is empty. Threshold sensitivity is recorded separately from statistical uncertainty, which remains unavailable.

| Object | Content |
|---|---|
| Acquisition | Scan ID, detector geometry, axis order, angles in degrees, binning, preprocessing, method version and link to the local signal array. |
| Pixel index | Offsets of length pixel count + 1 in row-major order. Pixel i owns peak rows from offset[i] up to offset[i+1], exclusive. Equal offsets mean zero retained peaks. Store detection count, rejection flags and any cap hit. |
| Peak table | Stable detection ID, pixel ID, method, center, covariance, sampled maximum, fitted amplitude when available, assigned intensity sum, fitted integral with units, support size, fit status, uncertainty and edge flags. |
| Associations | Separate records for candidate neighbors, component groups and possible layer matches. Include score, reason, parent IDs and revision. Sorting by brightness leaves IDs unchanged. |
| Diagnostics | Background, residuals, reconstruction error, whole-distribution moments and parameter settings. Keep rejected candidates traceable. |

At fixed 8.1, ccmth is an acquisition setting. A peak-specific ccmth center or strain requires information from a sweep. Keep these fields missing for a single channel. Estimate angular widths separately from uncertainty in the fitted center.

### B4 · Which dimensions belong together?

Start with φ and μ per pixel. Use x and y to test spatial continuity across neighboring pixels. A component at one pixel and its counterpart next door are two observations of a possible common population. Preserve both. D15 retains the native segmentation within each pixel.

An optional experiment can fit (φ, μ, ccmth) using all 11 channels. Evaluate its 8.1 slice separately and label the extra information used. A joint spatial and angular model should scale distances by resolution and explicitly allow abrupt boundaries. Reserve layer depth for validation until the projection-only predictions are frozen.

## C · Test what the projection recovers

**C1 slice pilot only.** [D11](tf57_match/height_and_ccmth.md) proposes comparing 8.1 with all 11 ccmth settings. [D12](tf57_match/geometry/WORKFLOW.md) proposes a missing path fraction as a candidate α proxy. D13 supersedes the earlier void caveat. Include both gain conditions in validation on untouched regions. Check boundary shape, detectability and path length before interpreting intensity deficits as α.

| ID | Depends on | Deliverable |
|---|---|---|
| C1 | A2, B2, B3 | [Ten-slice pilot](tf57_slices/README.md), [nine-layer comparison](s05/README.md), [13-layer S05 rerun](s05_raw/angular.png), [obscured peaks](s05_hidden/README.md), [D22 follow-up](s05_review/README.md) and [D23 connectivity](s05_connect/README.md) complete. A single candidate cannot establish unique depth. Full-field work awaits review. |
| C2 | A3, C1 | Evaluate on held-out regions. Report precision and recall relative to observable layer peaks, angular error, intensity residuals, ambiguity rate and sensitivity to registration. Compare full COM, strongest-amplitude, largest-integral and all-peak representations. Separate missed detections from inadequate coverage. |
| C3 | C2 review | Test whether spatial continuity or additional measurements reduce depth ambiguity. Report candidate depth intervals and failures. Identical angular signals at different depths can remain indistinguishable. |

## Starting material and project practice

- 8.1 binned frames and angles (local only) and thresholded sparse signal (local only) are the starting pair. See [processing notes](tf57/README.md) for axis order, scaling and serpentine correction.
- Scan inventory (local only), midlayer results (local only) and [gradient study](gradient_report/CuAlMn_strain_gradient.pdf) give context. The midlayer Z-sums collapse φ and μ. They cannot supply the angular peak table needed for validation.
- For each released batch, record inputs, settings, outputs, checks and failure cases here. Track choices and reversals by ID in [decisions.md](decisions.md). End each batch with a review before expanding scope.
- Follow AGENTS.md (local only). Prior external paths are provenance only. Keep writes inside the project, link PNGs, and obtain external input locations in the specific prompt that authorizes their use.

## Progress log



**2026-12-16** · D23 closed for review. Pair results (local only) give nine strict cases also surviving all four 0.15° registration tests. Shuffling (local only) across 4×4 or 8×8 in-plane blocks yields 2.10 or 0.14 strict paths on average. [Checks](s05_connect/verify.py) passed. Review the three cases with both shape gains and strict paths before treating any as a common crystallite. One reflection and uncertain registration limit identification.

**2026-12-16** · D22 closed for review. Detector check (local only) found a split in at least one 2×2 sub-bin for 22 of 34 evaluable pairs. Illustrative angular blur (local only) at 0.10° joins 33 of 37 pairs while lowering mean neighborhood agreement. Preserve one measured label and separate source hypotheses. Optical calibration and evidence of spatial continuity are missing for crystallite identification.

**2026-12-16** · D21 closed for review. Of 37 possible blends, 19 improve in both comparisons with the offset layer included. [Examples](s05_hidden/contrast.png) include a failed test. The same source pair illuminates P05 and its neighbor. These pixels are correlated. Reproduced the original 6σ signal from the raw strip. Of 44 source contributions with no measured overlap, one matches at 4σ and eight at 3σ (local only), across seven bins at 3σ. Review threshold sensitivity before promoting any candidates. No C2 release.

**2026-12-16** · C1/D19 closed for review. S05 scores (local only) for 1×1, 2×2 and 4×4 are 0.673, 0.710 and 0.755 on reserved angles with noise-adjusted thresholds. At 4×4 nine layers retain 97.16% of full predicted test intensity. Reproduced the earlier nine layer contributions, checked peak intensity conservation and verified the [motor grids](s05/grid.png). Review [profiles](s05/profiles.png) and [angular agreement](s05/angular.png) before generalizing the window or choosing a resolution. Fine-grid alignment remains uncalibrated.

**2026-12-16** · A1 closed by user selection. B3 design direction accepted. Installed peak-processing paths reviewed. A2a and B1a proposed for discussion. No new reconstruction or fitting runs.

**2026-12-16** · A2–A3 initial analysis finished. See [layer-only projection](tf57_match/geometry/geometry_only.png), [example angular maps](tf57_match/full/example_angular.png), [gap example](tf57_match/geometry/gap.png) and [glossary](glossary.md). B1–B3 released. B1 started on project-local data.

**2026-12-16** · B1 panel frozen before method comparison. All 19,680 samples match the stored sparse 8.1 processing exactly. The 12 cases include the A3 example, its neighbor, strong, broad, boundary, weak and empty signals. B2 started.

**2026-12-16** · B2 ran 9 synthetic cases × 8 realizations × 3 thresholds. At 12 counts DARLING found 65 domains and the mixture selected 29 components across the panel. DARLING split a symmetric control once. The mixture selection rule merged resolved pairs. A fixed two-component check recovered their centers. B3 started with all three methods preserved.

**2026-12-16** · B3 catalog read back successfully. Background, assignments and discarded signal recover the binned input exactly. Using the smooth model and its residual closes to within 5.7 × 10⁻¹⁴ count. Sixteen native domains have fewer than three supporting angular cells. All selected mixtures converged. Review figures and evidence before method selection.

**2026-12-16** · B1–B3 pilot closed for review. At 8 and 16 counts, 62/65 native centers and 16/29 mixture centers stayed within 0.05° of the nominal 12-count centers in both comparisons. Additional detections can still appear. On the selected panel, A3 test-angle relative absolute brightness error was 0.926 without and 0.647 with row gain. Eight locations improved, three worsened, one was unchanged. No B4, C or α inference was run.

**2026-12-16** · B4 released following D15. Started from the existing 8.1 signal, measured motor grid and B3 identifiers. No new acquisition reads.

**2026-12-16** · B4 extraction reached 1,765 unique bins around the 12 anchors. Native catalog (local only) preserves 9,016 detections from 34,960 retained samples. All 65 panel detections match B3 exactly. Flagged 3,759 detections with fewer than three samples. Started comparison across 3,279 horizontal and vertical neighbor pairs.

**2026-12-16** · B4 associations (local only) stored all 123,255 adjacent detection pairs. Direct matching proposed 12,747 links and spatial prediction proposed 12,751. A conservative screen retained 6,635 shared links for provisional groups. Synthetic tests and consistency checks in progress.

**2026-12-16** · Initial B4 controls (local only) showed that agreement alone can bridge a 0.13° jump or link two blended observations. Preserving that first result and evaluating a stricter continuity check on fresh controls. A shared angular center cannot establish identity through a crossing.

**2026-12-16** · B4 revision 2 (local only) requires outside spatial support and limits the change of angular step to 0.10°. Retained 5,999 links in 348 provisional groups. Fresh tests (local only) preserved all 32 rank-reversal links and abstained at ambiguous crossings. A 0.06° identity change still passed as continuous. Verification and interpretation in progress.

**2026-12-16** · B4 local pilot closed for review. Checks (local only) recovered all 34,960 nonzero input samples and confirmed one detection per detector bin within each group. The grouped detections carry 86.04% of retained intensity in the selected neighborhoods. Of 5,959 links with multiple detections at both ends, 1,172 changed first-place status. Left 4,356 detections unlinked. No full-field pass or C work was run.

**2026-12-16** · C1 slice pilot started by request. Ten separated bands span both ends of the useful 8.1 field. Inputs are the cached 48 layers, measured 8.1 grid, B4 identifiers and A2–A3 registration and intensity scales. No raw-data access needed.

**2026-12-16** · Slice forward sums (local only) computed for all 12,600 positions, with all layer weights (local only) and fixed-model scores (local only). The registered sparse reconstruction agrees with A3 within 5.6 × 10⁻⁸ relative absolute error. Rows 83–87 draw most strongly from layers 32–39, while rows 159–163 draw almost entirely from the poorly registered end. Testing peak-level overlap next.

**2026-12-16** · DARLING slice catalog (local only) contains 21,058 measured and 59,802 source detections. Reused the B4 calculation for tied φ centers, preserving all 3,557 overlapping B4 IDs, centers and counts. Recorded all 147,841 pairs sharing positive angular support. Testing the sensitivity of apparent depth multiplicity and making per-slice comparisons.

**2026-12-16** · C1 slice pilot closed for review at D18. [Ten profiles and ten sets of per-layer angular maps](tf57_slices/README.md#ten-slices) cover all 48 layers. Verified the layer sums against A3 and independently reconstructed the unscreened angular overlaps to within 3.3 × 10⁻⁸ relative absolute error. Compared uniform and row gains, held gains fixed for all three layer sets, and checked 0.10°, 0.15° and 0.20° angular tolerances. No new alignment fit or phase inference.
