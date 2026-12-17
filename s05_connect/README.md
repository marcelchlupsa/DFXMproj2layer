# S05 · Do the two layer peaks belong to one continuous population?

D23 · 16 December 2026 · [Decision matrix](summary.png) · [Paths through successive layers](paths.png) · All 37 pairs (local only) · [Project roadmap](../roadmap.md)

**Eleven of 37 measured blends have a short, angularly continuous path under the stricter rule.** Three also pass both projection shape checks. These are candidates for a common crystallite. A single reflection can leave separate crystals indistinguishable, especially across touching boundaries. No peak labels were collapsed.

## Which cases deserve the closest look?

| 8.1 (column, row) | Source layers | Separation in sample | Peak-center separation | Strict path steps | Largest step | Change in core / neighborhood cosine |
|---|---|---:|---:|---:|---:|---:|
| (121, 98) | 30 → 31 | 18.5 µm | 0.213° | 6 | 0.099° | +0.033 / +0.036 |
| (96, 99) | 32 → 34 | 37.0 µm | 0.223° | 12 | 0.086° | +0.029 / +0.024 |
| (132, 100) | 30 → 31 | 12.9 µm | 0.220° | 5 | 0.084° | +0.028 / +0.027 |

All three pass the four registration stress tests at 0.15° and the added profile-overlap test at 0.10°. In the middle example, a path through layer 33 spans the gap between layers 32 and 34. The shape gains are modest. All three exceed +0.02 in both tests and none reaches +0.05 in both. These gains test whether the second contribution helps explain 8.1. They cannot establish a shared crystal identity.

**P05, (125, 100), is a different case.** Layer 30 at (109, 156) and layer 31 at (109, 159) are separated by about 18.5 µm and 0.270° in φ–μ. At 0.15° they are in separate components. At 0.175° a 36.5 µm path goes out to layer 32 and back, with a 0.154° step. The profile-overlap filter removes this connection even at 0.20°. None of the four registration perturbations yields a short path at 0.15°. The [projection shape improves](../s05_hidden/neighbors.png) when layer 31 is included, but we have insufficient evidence to combine the two source identities. The neighbor at (125, 101) uses exactly the same source pair.

## Counts and interpretation

| Test | All 37 measured blends | Among 19 passing both shape checks |
|---|---:|---:|
| Any connected path at 0.15° | 26 | 10 |
| Short path at 0.15° | 18 | 7 |
| Strict path at 0.10° | 11 | 3 |

The [D21 test](../s05_hidden/README.md) found 64 possible pairings in 37 measured domains. Here each domain uses its previously selected pair, maximizing the smaller contribution. These give 36 distinct source pairs and 71 distinct endpoints. The duplicate is P05, which fails the main connectivity tests. The numerators above are thus unchanged for the 36 distinct pairs. In the projection checks, adding the offset layer must increase angular cosine within the measured label and in a region enlarged by one angular cell. Selection and shape evaluation share data.

The 0.15° graph contains a component with 14,903 peaks at 12,838 spatial voxels. It can connect multiple angular populations in the same voxel by long, indirect routes. This is why the 26 connected cases alone are weak evidence. Conversely, a disconnected result can be caused by thresholding, a diffraction gap or field truncation.

## Construction

1. Start from the [full native layer cache](../tf57_match/METHODS.md) at 4×4 resolution. Use layers 16–47 of the 2× stack where A2 alignment was supported. The cache uses a fixed 12-count threshold. D20 used scan-specific thresholds in narrow strips. Relocate each original source detection at its exact layer, row and column by highest angular-profile cosine. All 71 endpoint checks (local only) give cosine ≥0.985 and center differences below 0.017°. The endpoints are distinct in the remapped catalog.
2. DARLING labels local maxima on each native 33 × 40 φ–μ map. Preserve all 114,121 peaks. Allow 55,688 with at least three angular cells and no native angular edge contact to form links. Use the measured motor centers. Neither the projected intensity nor row gain influences linking.
3. A node is a peak at a voxel. Link only voxels sharing a face in column, row or layer index. Within each neighboring voxel pair, require each peak to be the angularly closest partner of the other, within the specified Euclidean φ–μ distance. This is a proxy for orientation differences. It is not crystallographic misorientation. There are no direct links within a voxel, no jumps over missing layers and no projection shear in the adjacency rule.
4. Compute path length with 1.839 µm per column, 5.941 µm per row, and measured samz, about 4.99 µm per layer. The physical X coordinate includes the recorded samx change from layer 30 with positive sign. The detector-stage sign is an assumption. The native grid defines neighbors and the physical coordinates weight the lengths.
5. **Short** means the minimum physical length is at most twice the straight-line distance with no repeated voxel along the selected path. **Strict** additionally caps each angular change at 0.10° and confines all centers to within 0.10° of the segment joining the two endpoint centers in φ–μ. The search finds a shortest route within that constraint. These are exploratory thresholds around the angular scan step, not calibrated grain boundaries.
6. The stress tests (local only) include wider and narrower angular limits, a 0.30 minimum native profile cosine, spatial diagonals across successive layers, nonreciprocal links and restricting the volume to 24–36. Restricting layers gave the same counts at 0.15°. Shifting even layers by one column or row in each direction relative to odd layers tests four alternative registrations at 0.15°. Nine strict cases also had short paths under all four shifts. These are stress tests, without a probability model for drift.
7. In 50 shuffles per block size (local only), hold the endpoint voxels, the active voxel mask and peak counts fixed. Permute other eligible peak centers within each in-plane block and layer. Rebuild reciprocal links. Against 18 short paths, the mean counts were 9.50 and 2.72 for 4×4 and 8×8 blocks. Against 11 strict paths, the means were 2.10 (range 0–6) and 0.14 (range 0–2). This tests local spatial ordering, not the probability that a given pair is one crystallite.

## Reading the files

Volume (local only) contains peak records, native profiles, measured samz and the D21 event-to-endpoint mapping. Components (local only) uses the same peak indices, with eligibility, coordinates and sparse graphs. The suffixes 10 and 15 denote hundredths of a degree. Component IDs identify graph regions only. Routes (local only) contains node sequences for each test and steps (local only) gives spatial and angular coordinates along baseline, strict and relaxed paths. Event numbers index the D20 measured peak array. Column and row values are zero-based.

For reproduction, copy the Python files to a fresh sibling folder. Run build.py, test_paths.py, controls.py, figures.py and verify.py in that order using the project DARLING environment and local caches. The graph.py module provides shared functions. [Verification](verify.py) checks counts, angular limits, adjacency, physical lengths, paths, native intensity sums and PNG integrity. All inputs are project-local.

