# Which layers contribute to TF57 8.1?

C1 slice pilot · 16 December 2026 · [Project roadmap](../roadmap.md)

Start with the [slice locations and layer weights](overview.png), the [held-out comparison](subsets.png) and [the angular patterns at rows 83–87](S04_angles.png). For the connection between a pixel and its corresponding column through the specimen, see [four individual pixels](rays.png) and [their DARLING peaks by layer](peak_layers.png).

**The dominant layer group shifts with detector height.** From S03 to S07 the median layer moves from 40 to 20, about 100 µm in measured samz. Seven to nine adjacent layers account for 90.1–95.4% of the modeled intensity on the reserved angles in each of these bands. Including every contributing layer gives the best angular agreement in all five. These fractions describe the forward model. The measured and predicted amounts of light still differ.

## Ten slices

Each slice covers five rows and all 252 unmasked columns (2–253) of the 256 × 256 analysis grid. Each bin combines 4 × 4 saved detector pixels. Rows, columns and layers are zero-based. The **profile** links show the intensity along the slice, contributions by column, the measured angular map and predictions with and without row gain. The **φ–μ** links show each of the 48 layers separately on the same color scale within a slice. Zoom in to inspect weak contributions.

| Slice | Rows and profile | Angular maps | Active layers | Strongest | Central group | Test cosine, one / central / all | Central share of prediction on test angles |
|---|---|---|---:|---:|---:|---:|---:|
| S01 | [39–43](S01.png) | [φ–μ](S01_angles.png) | 37 | 47 | 7–47 | 0.141 / 0.124 / 0.124 | 95.9% |
| S02 | [54–58](S02.png) | [φ–μ](S02_angles.png) | 37 | 45 | 42–47 | 0.306 / 0.684 / 0.707 | 94.9% |
| S03 | [69–73](S03.png) | [φ–μ](S03_angles.png) | 38 | 38 | 37–45 | 0.352 / 0.658 / 0.708 | 90.1% |
| S04 | [83–87](S04.png) | [φ–μ](S04_angles.png) | 44 | 33 | 32–39 | 0.269 / 0.693 / 0.744 | 92.3% |
| S05 | [98–102](S05.png) | [φ–μ](S05_angles.png) | 38 | 31 | 27–34 | 0.211 / 0.747 / 0.764 | 95.4% |
| S06 | [113–117](S06.png) | [φ–μ](S06_angles.png) | 36 | 26 | 22–28 | 0.200 / 0.720 / 0.754 | 90.9% |
| S07 | [128–132](S07.png) | [φ–μ](S07_angles.png) | 35 | 20 | 16–23 | 0.300 / 0.576 / 0.615 | 93.5% |
| S08 | [143–147](S08.png) | [φ–μ](S08_angles.png) | 37 | 14 | 11–17 | 0.278 / 0.495 / 0.531 | 95.3% |
| S09 | [159–163](S09.png) | [φ–μ](S09_angles.png) | 40 | 9 | 5–11 | 0.111 / 0.386 / 0.411 | 93.1% |
| S10 | [174–178](S10.png) | [φ–μ](S10_angles.png) | 32 | 4 | 1–6 | 0.191 / 0.509 / 0.505 | 94.5% |

- **Active** counts every layer with any positive predicted signal anywhere in the five rows over the shared angular grid, including tiny contributions. Exact layer lists (local only) also give the layers carrying at least 1% of each band.
- **Strongest** is the single layer with the largest predicted training intensity for the entire slice. **Central** spans the layer indices where cumulative predicted training intensity reaches 5% and 95%, inclusive. Both choices use the same 1,091 training settings. The overview and profiles instead describe all 1,443 shared settings, so their bounds and maxima can differ. S09 spans 5–12 on the full grid.
- **Test cosine** compares the shapes of the predicted and measured φ–μ distributions separately at each detector bin on 352 reserved settings. The mean is weighted by measured intensity. A missing prediction scores zero at a measured bin. A score of one means proportional patterns. **Central share** divides the central group's predicted intensity by the full prediction without row gain. These are deliberately chosen bands and the angular split is inherited from A3. This is an exploratory comparison.
- **Coverage** limits both ends. Layer 47 supplies 54.5% of S01's shared prediction. The full stack supplies only 4.4% of measured test intensity there without row gain and 16.0% with gain. S02 also reaches the last layer. S08, S09 and S10 draw 69.6%, 99.6% and 99.7% of their shared prediction from layers 0–15, whose alignment was uncertain. S09 and S10 also lack complete field-of-view coverage along the paths. The strongest evidence comes from S03–S07.

## From a band to individual peaks

For S04, 44 layers contribute somewhere in the band. The median count at a bin with measured signal is eight. At **P01** (column 89, row 85), six layers (34–39) supply the predicted signal and DARLING detects seven peaks in 8.1. One peak may coincide with signal from several layers, and a single layer may supply several peaks. The [four-pixel figure](rays.png) shows the complete signal and the [peak breakdown](peak_layers.png) keeps the unassigned remainder visible.

DARLING labels the native angular maps before interpolation. All native peaks enter the catalogs. To count plausible matches, a layer peak must project to the same detector bin, share at least one positive angular cell with the measured peak, and have its intensity center within 0.15° in the φ–μ plane. Both detections must occupy at least three native cells and avoid the angular perimeter. The measured detection must have shared signal. Each distinct layer counts once per measured peak. No overlap screen removes signal from the full forward sum.

| Screened projection peaks | Eligible | No candidate | One candidate layer | Several layers | Several each supplying ≥10% of screened overlap |
|---|---:|---:|---:|---:|---:|
| S04 | 2,235 | 159 | 887 | 1,189 | 739 |
| S03–S07 | 8,358 | 544 | 3,285 | 4,529 | 2,728 |
| All ten | 10,690 | 1,139 | 4,013 | 5,538 | 3,413 |

The last column counts a subset of the preceding column. Each layer's share uses the predicted intensity falling inside that measured peak's angular support, summed over the qualifying source peaks. For S03–S07 the apparent multilayer fraction drops from 54.2% to 32.6% when two or more layers must each supply at least 10% of that overlap. At radii 0.10° and 0.20° the unweighted counts with several candidates change to 3,558 and 5,117. See sensitivity by band (local only).

These coincidences provide possible depth assignments. A single candidate can result from missing coverage, thresholding or an unresolved shoulder. Several candidates can arise from similar orientations, interpolation or imperfect registration. An intensity deficit alone cannot identify α, even under the assumption of no voids.

## Acquisition and model

The cached 2× stack (ffsel −60, filenames marked 10×) has 48 complete layers ordered by increasing samz, −625.179 to −390.621 µm, with a median step near 4.99 µm. The incomplete terminal acquisition is excluded. The 8.1 and layer ccmth settings differ slightly (5.9732401° and 5.9738364°). Only 8.1 was tested.

The [A2 registration](../tf57_match/geometry/WORKFLOW.md) and [A3 model](../tf57_match/full/FINDINGS.md) were frozen. The calculation uses the existing 12-count threshold, exposure correction, measured depth spacing, angular interpolation, bilinear spatial deposition and global gain. There is no incident-monitor normalization or new fit. The geometry comparison keeps the nominal inclination and previously fitted translation.

The row gain multiplies the prediction at each detector row. It changes intensity and can improve or worsen agreement in counts. It leaves relative layer contributions and φ–μ cosine at a given pixel unchanged. For S04 it raises the test predicted-to-measured ratio from 0.405 to 0.847. The registered model's relative absolute intensity error decreases in S03–S10 and increases in S01–S02. The measured projection stays unchanged.

## Files and checks

- Layer weights (local only) contain all 48 rows per slice per model, including zeros, source folder, samz, intensity, both gain choices and the registration flag. Slice summaries (local only), model scores (local only) and subset scores (local only) give the corresponding statistics.
- Peak-to-layer table (local only) lists all 21,058 projection detections with their coordinates, native IDs, screening status and layer lists. Example weights (local only) give the contributions to the four displayed pixels.
- Slice data (local only) contain registered and nominal-geometry arrays in layer × slice × row × column order. The measured sparse matrix uses flattened pixel_id positions. For the layer_angular sparse matrix, row = 12,600 × layer + position. Each sparse group stores data, indices, indptr and a shape attribute. Use train and test masks to identify shared angular support.
- Peak catalog (local only) holds projection peaks, 59,802 native source peaks, their detector footprints and all 147,841 overlaps. Overlap matrices (local only) give predicted rates per projection peak × layer at successive screening levels.
- Read-back checks (local only) reproduced the A3 prediction to 5.6 × 10⁻⁸ relative absolute difference, the angular overlap sum to 3.3 × 10⁻⁸, and all 3,557 overlapping B4 detections. The angular sheets separately verify the totals for all 48 layers and the measured and predicted band sums.
- To reproduce in a fresh output subdirectory beside this one, copy the Python sources there and use the project DARLING environment with the same local caches. Run slices.py, trace.py, support.py, figures.py, examples.py, subsets.py, atlas.py and verify.py in that order. The trace.py entry point uses peaks.py and the original B4 summation order for tied projection centers. Outputs are created exclusively.

