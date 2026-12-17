# S05 · What can 8.1 tell us about secondary peaks?

D22 · 2026-12-16 · [Roadmap](../roadmap.md) · [Previous definitions](../s05_hidden/README.md)

[How DARLING climbs](climb.png) · [Threshold and background](noise.png) · [Pair-by-pair merging](joins.png) · [Overview with intensity scales](overview.png)

This diagnostic covers the 1,260 S05 bins at 4×4 in TF57 8.1. The layer reference is the D20 stack (local only), layers 24–36. Layer detection remains at 6σ throughout. The projection threshold varies in the noise test only. These results describe S05, with no independent validation of a classifier or an optical calibration.

## Peak assignment

For each detector bin, the installed DARLING routine (local only) receives one thresholded φ–μ map. See local_max_label and _local_max_label_2D around line 699. There is no additional smoothing in this call. Starting at any positive angular cell, it visits the highest strictly brighter neighbor among eight, including diagonals. A path stops at a local maximum or a previously labeled cell. Every visited cell gets that label. Equal values do not trigger a step. Peak centers are intensity-weighted means calculated after labeling. The search does not use neighboring detector pixels, layer depth or a Gaussian mixture.

At P05, measured samples near (4.40°, 12.35°), (4.40°, 12.45°) and (4.30°, 12.55°) climb through 38.9, 56.1 and 219.0 counts/s. They get one label. In the [model](climb.png), both ends are local maxima. A monotonic shoulder cannot earn a separate label through this rule. Lowering a hard threshold can expose new maxima and enlarge existing domains. With this unsmoothed implementation it cannot split an already retained uphill path.

## Ranking with projection data alone

For each eligible secondary peak, let I be its integrated 8.1 rate on the common angular grid. Sum exactly the same angular cells in the four detector neighbors directly above, below, left and right. Let N be the mean of those sums over neighbors available within S05. The score is √(I N), in the same units as I. The 8.1 signal alone supplies the numbers, with the shared angular mask fixed. Use the score to prioritize inspection. It favors strong spatially persistent features, so real narrow domains and boundaries may rank low.

The target is passing the [D21 overlap checks](../s05_hidden/README.md), including the >10% local layer share. A negative example may reflect missing support, imperfect registration or energy mismatch. ROC AUC is the chance that a random supported peak outranks a random unsupported peak with half credit for ties.

| Projection cutoff | Eligible secondaries | Supported | AUC from height | AUC from I | AUC from √(I N) | Supported with score ≥200 |
|---|---:|---:|---:|---:|---:|---:|
| 6σ | 1,354 | 1,168 | 0.758 | 0.796 | 0.805 | 924 / 995 |
| 3σ | 1,954 | 1,593 | 0.771 | 0.813 | 0.821 | 1,132 / 1,218 |

At 6σ the example cutoff raises the supported fraction from 86.3% to 92.9% while retaining 79.1% of supported secondaries. The improvement over simply ranking by I is modest. Of the 72 eligible secondary maxima newly appearing at 3σ, 34 match. In that group the score gives AUC 0.570 and all scores are under 100. Applying the example cutoff would lose all 34. Keep a separate weak-candidate list.

Per-peak scores (local only) · Ranking comparisons (local only)

## Noise and threshold sensitivity

The starting σ is the original 1.92564 counts, estimated after background removal in columns 8–39 and 216–247. The central shape is close to Gaussian, but the tails are asymmetric. One extreme sample in column 238, row 100 is +267σ. Its cause is unknown. Removing this one sample gives 1.7896 counts. We keep the original scale for comparability. Among 524,800 side-strip samples, 477 exceed +3σ and 230 fall below −3σ. A zero-mean Gaussian with that original σ would give about 708 on each side. The outlier inflates the scale, so fewer observations cross the nominal cutoff than a unit Gaussian would suggest.

| Cutoff | All maxima | New vs 6σ | New single cells | New two cells | New ≥3 cells | New eligible | New layer matches |
|---|---:|---:|---:|---:|---:|---:|---:|
| 6σ | 2,674 | 0 | 0 | 0 | 0 | 0 | 0 |
| 5σ | 2,795 | 121 | 108 | 13 | 0 | 0 | 0 |
| 4σ | 3,007 | 333 | 269 | 50 | 14 | 12 | 6 |
| 3.5σ | 3,389 | 715 | 594 | 87 | 34 | 32 | 15 |
| 3σ | 4,923 | 2,249 | 2,013 | 158 | 78 | 73 | 34 |

Maxima are tracked by detector bin and exact angular apex. All 6σ apex locations survive. At 3σ an additional 545 old maxima qualify because their assigned domains or coverage now meet the checks. These are distinct from the 73 newly eligible maxima with new apex locations. The earlier eight [weak matches](../s05_hidden/weak.png) came from a narrower targeted test on 44 predicted contributions, with a different screen.

### Background estimate

For a rough count, treat the regions outside columns 85–167 as background. This assigns 1,209 of the 2,249 extra maxima to background. Two of those 1,209 have ≥3 cells. Real weak scattering outside the strip would make this estimate too high. In the 415 central bins, 1,040 extra maxima appear. We resampled full background angular maps within the same row 2,000 times, excluding putative maxima adjacent to an existing 6σ cell where they would lose the uphill comparison. A pool drawn from the side strips gives 577 expected central additions, and separate columns 40–72 and 180–215 give 452. The pooled estimate is 512.

Thus approximately 1,721 of 2,249 extra maxima (77%) are consistent with background, with 1,661–1,786 across reference choices. This range describes reference sensitivity. Signal-dependent noise, the detector edges, sample tails, and weak fluctuations on top of real scattering make it unsuitable as a confidence interval. The remaining peaks cannot all be assigned to diffraction. A practical screen is to retain all labels, distinguish new maxima from added cells around old maxima, and flag isolated detections. The three-cell screen also rejects true narrow peaks.

Background statistics (local only) · Control resampling (local only) · Full threshold counts (local only)

## The 37 candidate blends and the two shape checks

A blend candidate is one measured DARLING peak at one detector bin containing the projected maxima of at least two distinct native source peaks from different layers. The source centers must differ by ≥0.20°, projected maxima by ≥2 grid steps, and each source must put at least half its projected rate in that domain and contribute >10% of the total predicted rate there. One maximum is within 0.11° of the measured apex and the other at least 0.15° away. See the [full screen](../s05_hidden/README.md). The 37 domains admit 64 possible pairings. For each domain, we took the pair with the strongest weaker contribution. Repeated source pairs can occur at adjacent detector bins.

For each pair, remove the whole layer associated with the offset peak, keeping the fitted gain and geometry fixed. Compare the measured and predicted intensity vectors over two angular regions using cosine similarity, the dot product divided by the product of the vector lengths. This compares shape regardless of a positive overall scale.

1. The first region contains the measured label's cells.
2. The second adds a one-cell border including diagonals, clipped to shared angles. It penalizes predictions spilling into unsupported parts of the surrounding measurement.

A positive difference means the full stack fits better than the stack with that layer removed. Of 37 cases, 23 improve inside the peak, 21 in the neighborhood, and 19 in both. Requiring a gain above 0.02 in both leaves 16, and above 0.05 leaves 10. These are sensitivity checks on selected cases. They are correlated because the second region includes the first. They do not test uniqueness or identify a crystal. The original table (local only) also includes removal of a single source contribution.

## Can stacking or the optics create the appearance of merging?

Peak IDs survive projection. Each source domain is mapped to the detector with bilinear spatial weights and transferred to measured 8.1 angles using linear interpolation. The model sums intensities at common coordinates. Rerunning DARLING on that sum can give one label to two formerly distinct maxima. The measured 8.1 labels were computed independently of all these operations.

For each fixed pair, ask whether its two projected maximum positions lead to one label in the tested map. The native comparisons use common layer indices before angular interpolation, with maximum recorded grid differences below 0.00038°. All counts are conditional on selecting domains merged in 8.1.

| Test | Same label out of 37 |
|---|---:|
| Just the two source domains, native grid | 5 |
| Just those two, interpolated grid | 4 |
| All source contributions, native grid | 6 |
| Two complete layers, interpolated | 7 |
| Standard 13-layer stack | 8 |
| Standard plus illustrative Gaussian blur of 0.05° σ per axis | 12 |
| Standard plus illustrative Gaussian blur of 0.10° σ per axis | 33 |

With all contributions present, changing grids gives three joins and one split. Of 37 cases, 20 change status under at least one ±0.5-bin horizontal or vertical registration perturbation. These checks follow the same angular coordinates after shifting the source paths. The Gaussian experiments model a possible loss of angular resolution, without fitting the instrument. A 0.10° blur makes many labels coincide, yet mean neighborhood cosine falls from 0.756 to 0.656 and improves in only 5 cases. At 0.05° it is 0.761. A greater number of joins alone is poor evidence for an optical explanation.

The measured 2×2 data have both angular positions retained in at least one sub-bin in 34 cases. In 22 of those, at least one sub-bin resolves them separately. The corresponding 1×1 counts are 24 and 19. These comparisons mix spatial resolution and noise threshold effects. At P05 itself the two candidate positions never both clear the 2×2 threshold together. One row below, two sub-bins separate them and two group them. These observations make detector averaging plausible but cannot exclude beam divergence, objective acceptance, registration errors or genuinely distinct populations.

Stage tests (local only) · Angular blur (local only) · Detector comparison (local only) · [Individual cases](joins.png)

### A practical reporting rule

Record one observed peak when DARLING finds one label. Keep its source hypotheses separately. Reserve a same-crystallite interpretation for a connected volume with evidence of spatial continuity across intermediate samz, compatible orientation and strain within measured resolution, and stable assignments under plausible registration and optical perturbations. A single reflection may leave distinct crystallites indistinguishable. Independent reflections or a second view and a calibrated optical response would strengthen this interpretation. Adjacency in samz alone is insufficient. P05's two reference detections are at (109, 156) and (109, 159) on neighboring layers and their centers differ by 0.270°. We have no calibrated same-grain tolerance here.

## Reading the overview and reproducing the checks

In the [revised overview](overview.png), the two gray strips are the measured 6σ intensity divided by exposure then summed across 1,443 common settings. The linear gray display goes from white at zero to black at 9,267 counts/s (1.45 times the actual maximum of 6,391). The overlays are categorical. The bottom symbols still refer to the original targeted test. The upper panel counts supported secondary peaks per detector bin.

The analysis uses only the project caches. For a fresh sibling copy of the scripts, use the project DARLING environment and run counts.py, stages.py, detector.py, visuals.py, overview.py and joins.py in order. The original D20 and D21 files remain the reference. No C2 analysis or full-field extension was performed.

