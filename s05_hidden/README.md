# S05 · Peaks obscured in projection

[Slice overview](overview.png) · [P05 secondary peaks](secondary.png) · [P05 and its neighbor](neighbors.png) · [Contrasting cases](contrast.png) · [Signal below the cutoff](weak.png)

This C1 test uses TF57 redo 8.1, rows 98–102, columns 2–253 at 4×4 detector binning. Coordinates are zero-based (column, row). It reuses the 13-layer D20 reconstruction (local only) and [its angle grid](../s05/grid.png). The original measured data, registration and gains remain fixed. Layer numbers 24–36 are indices in order of increasing samz. Every nonzero contribution stays in the forward sum. The >10% criterion selects evidence for this report.

## 1. What would a tallest-peak map miss?

At P05 (125, 100), DARLING found 15 peaks. Ten pass the comparison checks. Peak 8 has the highest measured sample, 248.58 counts/s. Peak 7 reaches 248.33 counts/s and carries more integrated signal. Layers 28 and 27 respectively account for most predicted signal in those two peaks. **Eight of nine eligible secondary peaks have layer support.** Peak 9 illustrates why a large layer share alone is insufficient.

Across S05, DARLING returned 2,674 detections in 414 bins. Of 1,740 eligible peaks, 1,354 are secondary. **1,168 (86.3%)** of the secondaries pass the layer test, spanning 376 detector bins. They carry 50.5% of all retained measured intensity on the common grid, including weak and edge detections in the denominator.

- A measured peak is a DARLING label on the native measured grid. Its domain contains all angular cells assigned to the peak. The tallest peak contains the largest sample at that pixel across the full scan. All other labels are secondary, irrespective of their integrated intensity.
- Eligible measured peaks occupy at least three native cells, avoid the angular perimeter, and have their maximum in shared coverage. Layer peaks also require three cells and no edge contact. DARLING labels each source pixel before interpolation. Contributions from nearby source pixels remain individually identifiable.
- For a close match, the native intensity centers must be within 0.15° in φ–μ and have positive overlap after projection. Layer share means the fraction of predicted intensity inside the measured domain supplied by the layer. It is not a measured depth fraction. We require >10% of both the close-match overlap and the full overlap. At least one qualifying source peak must put its projected maximum and at least half its projected intensity in that domain. These extra checks help reject chance contact between weak tails.
- See all measured peaks (local only) and all positive overlaps (local only). Source and measured IDs refer to D20 bin4.h5. Counts in each class are local detections, not counts of distinct grains.

## 2. Can two layer peaks hide inside one measured peak?

**At P05, peak 13 is one measured label.** The layer model predicts separate angular maxima near (4.30°, 12.55°) from layer 30 and (4.40°, 12.35°) from layer 31. Their native centers are 0.270° apart. Layer 31 accounts for 21% of the prediction inside this measured peak and 36% at (125, 101). Including layer 31 improves angular similarity in the neighborhood from 0.897 to 0.940 and from 0.725 to 0.876 respectively. The same two source detections project into both pixels. They are correlated examples. The measured signal alone cannot certify two depths.

We searched independently of the 0.15° close-match rule to allow offset peaks. Each pair must come from different layers, with both projected maxima in the same eligible measured domain. Each source must put at least half its projected signal there and supply >10% of all predicted intensity in that domain. We require native centers at least 0.20° apart and projected maxima at least two angular grid steps apart in Euclidean distance. One maximum must lie within 0.11° of the measured maximum and the other at least 0.15° away. For multiple pairs we compare the pair with the largest smaller source share.

- **37 measured domains** admit 64 candidate pairs. Requiring 0.25° center separation leaves 17 domains. DARLING run on the 13-layer sum assigns both selected maxima to one label in 8 of the 37 cases. In the other 29, the modeled sum resolves them separately.
- Removing the entire layer of the offset peak worsens the measured-versus-predicted cosine in 23 domains and in 21 expanded neighborhoods. The neighborhood adds one angular cell on every side, including diagonals, clipped to shared coverage. **19 improve on both checks** with the layer present. Of these, 16 also improve in the neighborhood when comparing against removal of the individual source peak alone. These comparisons use the same data as selection, with no refit. A positive change is directional evidence, not a significance test.
- At (112, 99), removing layer 34 actually improves the neighborhood fit. [Examples and counterexample](contrast.png) · All 37 tests (local only). Peak 13 at P05 also counts as a supported secondary. The two categories overlap.
- With layer paths displaced by −8 or +8 detector columns, close matches drop to 267 or 238 and blended domains drop to 4 or 1. The shift checks (local only) probe registration dependence. Changes in sample coverage and neighboring orientations mean they cannot estimate a false discovery rate.

## 3. Is any signal missing because of thresholding?

Among 853 source-to-pixel contributions supplying >10% of the entire predicted pixel signal, 44 have no retained 8.1 intensity anywhere on their projected angular support. This test uses a **whole-pixel** denominator because there is no overlapping measured peak. The 44 contributions span 36 pixels and 37 source IDs.

We reconstructed the signed 8.1 signal from the raw strip (local only) and reproduced the original 6σ values. With all layer data unchanged, we reran DARLING on the full 8.1 angular grid for these pixels at several thresholds. A match requires a domain covering the predicted maximum, at least three cells, no perimeter contact and a center within 0.15° of the source.

| Measured cutoff | Matching contributions out of 44 |
|---|---:|
| 6σ | 0 |
| 5σ | 0 |
| 4σ | 1 |
| 3.5σ | 1 |
| 3σ | 8 |

**Layer 32 at (156, 99)** is the one candidate surviving at 4σ. Its three cells lie close to the predicted source center (0.098° difference). Eight matches at 3σ occupy seven bins. Lowering the threshold can also join nearby peaks or admit noise. Keep these candidates separate from the original catalog.

Missing contributions (local only) · Signed intensity checks (local only) · Threshold sensitivity (local only) · Displaced angular controls (local only). The signed profile score is the dot product of background-scaled intensity with the unit-length source profile. The percentile compares translations of that profile within the same pixel, excluding overlap with the original footprint and locations having retained 6σ intensity. The controls apply the three-cell test at translated locations. These placements are correlated and their percentiles are descriptive.

## Reproduction

Run evidence.py, show.py, below.py, weak.py and overview.py in that order using the project DARLING environment and local caches in a fresh sibling copy of the analysis code. Include the extensionless audit script, loaded by evidence.py. Outputs use exclusive creation. All data inputs are inside the project. The audit verifies source reconstruction, measured label coverage and overlap accounting. The plots use row gain only for brightness. A positive scalar gain at a fixed pixel leaves the layer fractions and shape comparisons unchanged. No C2 validation or phase assignment was performed.

