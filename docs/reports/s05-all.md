# 4C.5 · S05 reconstruction with all intersecting layers

2026-12-23 · [3D mosaicity](../../results/s05-4c5-v1/review-v2/volume.png) · [Inclined sections](../../results/s05-4c5-v1/review-v2/inclined.png) · [Horizontal sections](../../results/s05-4c5-v1/review-v2/sections.png) · [Residuals](../../results/s05-4c5-v1/review-v2/residuals.png)

**A provisional angular volume is feasible. Individual subgrain boundaries remain uncertain.** The fitted volume has recognizable broad angular regions but more fragmentation than the measured layer maps. It fills 77.00% of the sampled outer envelope. Every contributing sheet entered the fit. Use these figures to inspect agreement with the inputs. Independent validation and subgrain segmentation remain open.

## What went into the volume

Use [S05](s05-sudoku.md) TF57 redo 8.1, 4 × 4 detector bins, zero-based columns 2–253 and rows 88–112. Preserve the 12-count projection catalog, 13,881 domains and 8,832 eligible peaks on 2,053 rays. Use the registered model C outer PCT span for each ray. This permits holes and α regions inside the envelope. Internal PCT scores remain diagnostic. A filled voxel carries the observed projection peak's φ and μ coordinates. It has no unique grain identity or full orientation.

Project all 48 sheet positions into the nominal strip at the saved layer-site centers within the depth crop. Indices 19–45 can reach the strip geometrically and are covered by the [D23 catalog](s05-populations.md). Only 22–39 contribute eligible observations. Of 15,226 such observations, 114 fall outside the envelope and are retained separately. Use all 15,112 inside, including secondaries. No odd/even exclusion applies here. The [interactive workbench](../../S05.cmd) retains its earlier split and scoring rules.

**Shared-bias assumption to revisit.** For this experiment assume the two scans experience the same angular-motion bias at matched motor poses. Keep the existing transform and nearest-site mapping in both modalities. No added motor correction or wider gate. The [P05 calculation](s05-sudoku.md#gauge-volume-sensitivity-at-p05) concerns motion relative to a reference pose. Cancellation between acquisitions remains unverified. Revisit the pivot, translations, zero offsets, finite sheet footprint and differential motion of corresponding poses before interpreting boundary positions.

## Comparison

| Method | Bins filled | Matches / predictions | Matches / all inputs | Matched layer intensity | Projection integral residual |
|---|---:|---:|---:|---:|---:|
| Projection only | 55.17% | 1,506 / 8,290 | 9.97% | 16.22% | 43.73% |
| All sheets, original proposals | 74.65% | 4,305 / 11,478 | 28.49% | 39.02% | 25.44% |
| Layer-informed orders | 75.26% | 4,457 / 11,572 | 29.49% | 39.65% | 24.25% |
| Adjusted boundaries | 77.00% | 5,888 / 12,575 | 38.96% | 50.90% | 30.08% |

Agreement on the same 6,257 observations predicted by all four methods was 21.26%, 37.81%, 38.15% and 44.29%. The last row matches 46.82% of its predictions. Count each eligible observation once for number fractions and weight by its layer integral for intensity fractions.

For each projection peak, predict its assigned integral as total eligible ray intensity times its fraction of all envelope bins. Sum absolute differences from observed peak integrals and divide by total eligible intensity. Unresolved bins contribute zero. This checks the equal-yield length model only. It cannot validate the depth order by itself. Moving boundaries improves sheet agreement at a measurable cost to intensity consistency. Preserve both solutions.

## Method and limitations

1. Verify lineage and reproduce the archived projection-only assignment exactly. Use the same nearest-site 0.10° Euclidean gate in (φ, μ), 8 µm equivalent soft depth strength per sheet, four directions, three rounds and 2 µm retention margin. Keep order costs distinct from probabilities.
2. Pool all compatible projection peak IDs at each ray and depth bin. A singleton union provides a provisional anchor. Missing matches abstain and multiple candidates remain available to the soft depth cost. Declare A before B only when every anchor for A precedes every anchor for B. Interleaved occurrences give no pairwise precedence.
3. Keep all permutations through six peaks. For crowded rays retain the 128 original orders and add up to 64 distinct interleavings per ray by replacing each anchored peak midpoint with its average observed depth and sorting. Prefer small rank changes if needed. Penalize the fraction of reversed precedence pairs with strength 8 µm equivalent, in addition to the soft distance cost. These two related terms reuse the same data. Their weights are exploratory.
4. Reassess every proposal using the existing angular neighbor links. Of 1,538 rays with pairwise constraints, 57 initially lacked a fully respecting proposal. Adding 9,099 proposals eliminated those omissions. After scoring, 1,325 rays retained at least one respecting order. A soft constraint can lose to competing evidence.
5. For each survivor separately, keep the order and require singly anchored bins to lie wholly within their segments when feasible. Reserve 10% of each original intensity-derived length as a minimum. Subtract cumulative minimum widths, propagate lower and upper bounds on the remaining boundaries, clip the original residual positions and restore the minima. This preserves order and total path length. Of 4,300 survivors, 1,961 changed and 656 were infeasible and retained their original intervals. This local sensitivity test does not recompute neighbor costs after changing boundaries.
6. Combine the positive-overlap footprints of all survivors. Assign only bins with one possible label. There were 72,882 assigned, 18,829 ambiguous and 2,942 without an eligible projection peak. Only 8,952 assigned bins contain a supplied observation. Most assignments therefore depend on propagation and length assumptions. Of 8,832 projection peaks, 6,959 have at least one assigned bin and represent 87.54% of eligible projection intensity.

### Principal failure modes

- 6,859 supplied observations have no compatible eligible projection peak at the registered pixel. Possible causes include registration, finite sampling, missing peaks and mixtures. These counts do not identify the cause.
- 3,413 bins contain multiple supplied observations. Even independently choosing the best single peak in each bin, ignoring spatial consistency and lengths, permits at most 7,059 matches. This loses a further 1,194 of the 8,253 individually compatible observations. This limit is conditional on the current catalog, pixel map and gate.
- Of the individually compatible observations, 1,065 remain unresolved and 1,300 receive an incompatible assignment. These categories include the single-label conflicts above.
- At P05, four singleton anchors give #7 → #4 → #12 → #5. Only 3 original orders respected all six pairs, increasing to 67 after augmentation. The surviving order is #7 → #15 → #4 → #13 → #11 → #12 → #5 → #9 → #8. Four of ten observations match, eight receive predictions and six have an eligible angular counterpart. These observations now participate in fitting.

## Local products and reproduction

[Volume](../../results/s05-4c5-v1/volume.h5) · [Comparison](../../results/s05-4c5-v1/comparison.csv) · [Sheets](../../results/s05-4c5-v1/sheets.csv) · [Ordering](../../results/s05-4c5-v1/precedence.csv) · [Manifest](../../results/s05-4c5-v1/summary.json) · [Checks](../../results/s05-4c5-v1/review-v2/review.json)

In schema `s05-all-1`, `volume/owner` is [25,252,101] in projection row, column, depth. Nonnegative entries index `peaks` and link to original IDs. Unresolved entries are −1 and the envelope mask distinguishes exterior. `volume/angles_deg` adds a final (φ, μ) axis with NaN for missing assignments. The registered ray step is 2.6552 µm. `pct/owner` is a cropped [253,268,92] native tomo3 YXZ grid with zero-based origin [96,118,478] and nominal 0.65 µm pitch. Exterior is −2. Of 2,831,358 mapped voxels, 2,179,645 inherit labels. These are repeated samples of the coarser measurement. The paired flat voxel and ray-cell indices retain the exact mapping.

`layers/local_matches` uses within-ray eligible indices, padded false. `orders/offset` indexes order records by ray. Each flattened permutation has one entry per eligible peak on that ray. Adjusted edges have one additional entry, in depth-bin units, for each adjusted order ID. The controls retain alternative owner maps, including `controls/ordered` before boundary adjustment.

Run from the workspace root with the preserved parents and fresh names. The display key uses the project Darfix environment.

```powershell
.\.venv-darling\Scripts\python.exe -I -B experiments/s05_all.py s05-4c5-repeat1
.\.venv-darling\Scripts\python.exe -I -B experiments/review_s05_all.py s05-4c5-repeat1 review-v1
.\.venv-darling\Scripts\python.exe -B -m unittest discover -s tests -v
```

Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0 and Matplotlib 3.11.2. Readback verified owner IDs, angles, missing values, native PCT labels, order layout, positive adjusted lengths and peak-integral accounting. Both figure reviews produced identical PNG hashes. All 163 tests passed with repository discovery. The initial isolated discovery omitted project imports. Preserve the untouched spatial reserve for later independent validation.
