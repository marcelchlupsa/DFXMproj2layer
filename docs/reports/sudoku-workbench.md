# 4C.4f.1 · Synthetic inclined-ray workbench

The separate [experimental S05 page](s05-sudoku.md) uses bounded order proposals above six peaks. Open **S05 layer priors** in the header. The synthetic comparisons below retain their original scope.

Double-click [Sudoku.cmd](../../Sudoku.cmd) on Windows to start a loopback server and open a browser. Keep the terminal open and use Ctrl+C to stop. Alternatively run the following in the workspace, then open the printed URL.

```powershell
.\.venv-darling\Scripts\python.exe -I -B experiments/sudoku_workbench.py --port 8765
```

[Workbench preview](../../results/synthetic/workbench-v1/workbench.png) · [Observation audit](observation-audit.md) · [Projection tracks](projected-tracks.md) · [Benchmark inputs](sudoku-benchmarks.md)

## A first experiment

1. Start with the archived staggered 4×4 empirical 6σ case. The initial pixel (column 33, row 35) has four eligible peaks. Select a row or click a maximum. Inspect its track, measured centroid, thresholded and lower-domain integrals and possible depths. Keyboard arrows move the projection cursor. All native observations remain available, including small and boundary domains.
2. Look down the selected column of **Inclined · true gauge mosaic**. At fixed v the U–D section follows H = (v + D sin β) / cos β. Gray is α. The selected U is the gauge center ray. The full projection has finite detector footprints. Selecting D moves the horizontal sheet. Change height to see the independently modeled detector scan. A projection pick recenters the sheet near the mid-depth of the selected ray. Drag to rotate the specimen.
3. Use **Step** for seeds, length bounds, then one directional pass at a time. **Sweep ×4** executes through initialization if necessary and advances four directions. Compare true, provisional and multiplicity sections and click the map of remaining peak–depth pairs. The per-D map uses the depth slider. Turn on parent truth for a separate D–H resampling of the v–D grid. Truth-based displays never supply assignments.
4. Try the inclined slab with both depth orders. Also try the weak crop. Changing the geometry requires **Build experiment**. Solver edits require **Apply rules & reset steps**. Only automatic decisions are allowed. Undo replays the earlier deterministic state.
5. **Save session** stores applied settings, cursor, view, peak, selection and decision log in a fresh JSON under results/synthetic/workbench-sessions. Load restores these via replay in the same software version. Use one active experiment per server. Old incompatible versions remain on disk.

## Model and boundaries

The [adapter](../../experiments/sudoku_scene.py) uses the [Work B](sudoku-benchmarks.md) study and verifies the HDF5 digest against its review manifest on startup. Existing local DARLING and Darfix environments are required. Frozen cases use their original detector arrays and DARLING catalogs. Custom plates use repeat width + clear separation, alternating transverse spans and rotations of the normal in (D,U,H). The specimen remains a 100 µm diameter, 100 µm high cylinder with 15 parent orientations inherited across α interruptions. The slab and weak crop retain their 4×4 field. Only the inclined controls permit depth reversal.

Custom geometry uses exact clipped paths on a 2×2 detector quadrature. Archived coarse footprints use 8×8. Editing angles alone reuses archived lengths. The same .34° profiles, 41×40 grid, equal yield, full acceptance, common attenuation approximation and paired empirical perturbations apply. The layer scan uses an ideal horizontal top-hat, provisional .5 µm thickness, four subrays and no layer noise. Detection exposure scales by 20 sin β / thickness (µm), normalizing a central untruncated ray to a 20 µm reference. Sheet intensities display the unscaled integral. The model is illustrative and does not calibrate layer counts against experiment. Shared Darfix HSV uses colorstamps saturation 40, 256 samples and fixed φ 1.5–5.5°, µ 10.45–14.35°. The 3D volume is a schematic sample of the plate geometry, with schematic slab ends. The quantitative readouts use the numerical grid.

## Conditional Sudoku

[Stepping engine](../../src/dfxmproj2layer/sudoku_steps.py) · [Local server](../../experiments/sudoku_workbench.py) · [Regression tests](../../tests/test_sudoku_steps.py)

- Start with all sampled β depths available to each eligible observation on its ray. Counts describe remaining peak–depth pairs. They do not enumerate complete reconstructions. A peak may span disjoint intervals, and a continuous interval can admit several peaks. There is no grain-count prior. Missing observations are still possible.
- Initialize linked singletons on one run of at least two samples with short envelope or short α-restricted total β (default 20 µm). The constant-thickness controls use linked singletons on the two field ends, explicitly a crop heuristic.
- Optionally bound two eligible peaks separated by >.4° using unique lower integrals at 6σ or native integrals at 3σ. Use their ratio as a conditional β fraction with ±.12 absolute tolerance, rounding the cumulative β cut outwards. Assume complete occupancy and a single cut in cumulative β only for this control. Preserve both orders and prune infeasible cuts jointly. A weak or missing contributor can invalidate the model.
- Sweep +U, −U, +v, −v through the existing reciprocal face graph. Transfer reached support at fixed D, by intersected β run, with a bounded displacement (default 2 µm along ray, rounded up), or by relaxed reach. Union tied alternatives within each pass. Repeated passes intersect restrictions. Propagation is sequential and can depend on sweep order. A conflict loses a whole peak or leaves sampled β uncovered on a ray with eligible observations. Roll back the pass including dependent changes, protect conflicting rays, and retry up to twice. Stop on stability or the round limit. Earlier successful passes remain provisional. This is bounded rollback, without global search or uniqueness certification.
- Color a β cell provisionally only if exactly one surviving observation there has been reached, no other candidate remains and the ray is unblocked. Unobserved β and unreached singletons remain unresolved. The G0/G9 merger documented in 4C.4e.2 remains possible.

## Verification and limitations

With default settings the empirical staggered scene had 8590 eligible peaks, 250 seeds and 768106 initial pairs. After three rounds 751007 pairs remained, with 472 reached peaks, 646 protected rays and only 1684/265149 provisional β cells. Strong restrictions frequently conflict with curved or terminating material paths. These counts describe reach and conditional deductions, **not accuracy**. Compare the relaxed and support-only toggles before interpreting reach.

The mirrored and original slab yielded identical support masks with distinct true sections. The weak control had 936 eligible peaks and zero reached. The 1×1 3σ staggered catalog contained 128696 eligible observations. Browser checks included a custom plate rotation, selection, height, stepping, automatic completion, undo and save/replay. All 136 practical tests passed including nine focused controls. No experimental reconstruction, scientific default change or publication is included.

## Contiguous orders · 2026-12-21

Choose **Six-peak example** to load the β-only 4×4 empirical 6σ cylinder at column 27, row 43 (U −2.759, v 13.793 µm). Use Step, Sweep ×4 or Finish. The new map counts surviving orders per ray. The separate peak–depth map still counts the union of allowed cells per peak. Each bar lists measured peak IDs along increasing D. Selecting a segment only inspects it. The previous occupancy mode remains available.

[Order engine](../../src/dfxmproj2layer/sudoku_orders.py) assumes all constituents are detected, equal yield and one contiguous segment per eligible peak on a single sampled β interval. Normalize unique lower-support integrals to the sampled path length (160 × .625 / cos β here). Continuous estimated segments can cross the same cell. Missing support or more than six peaks skips the ray. No ray in the default six-peak example exceeded that cap. No α geometry enters this mode.

The four passes propagate constraints between face neighbors via accepted local links. Each order must have a surviving neighbor order preserving the sequence of shared peaks. Each shared segment must overlap or be separated by less than the drift allowance along the inclined path. Strict zero drift requires positive overlap. Unshared peaks can appear or disappear. No common order is imposed across disconnected regions. On contradiction, exclude the conflicting target, reopen previously eliminated orders and repeat. The final sets are locally consistent on retained edges. Individual orders may still have no globally consistent extension. The order of passes can affect exclusions. Seed and two-peak occupancy controls are inactive.

| Drift | Initial | Round 1 | Round 2 | Round 3 | Stable | Conflicting rays excluded across field |
|---|---:|---:|---:|---:|---:|---:|
| 2 µm | 720 | 512 | 253 | 102 | 55 after 11 rounds | 0 |
| Strict | 720 | 134 | 26 | 7 | 2 after 18 rounds | 37 |

Truth scoring after inference retained G4 → G8 → G0 → G3 → G12 → G1 in both cases. The second strict order exchanges G0 and G3. The strict result is sensitive to model conflict and does not identify a unique order. The mean absolute chord error was .789 µm. Click Finish with a sufficiently high round limit (24 in the example). To regenerate [the local trace and orders](../../results/synthetic/orders-v1/pixel.json), run `./.venv-darling/Scripts/python.exe -I -B experiments/check_sudoku_orders.py orders-v2` with a fresh output name. All 140 tests passed.

## Row and column reassessment

2026-12-21 · [Line solver](../../src/dfxmproj2layer/sudoku_lines.py) · [Scoring](../../src/dfxmproj2layer/sudoku_quality.py) · [Optimizer](../../experiments/sudoku_tuning.py) · [Checks](../../tests/test_sudoku_lines.py)

Choose **Row 7 example**. This loads the archived Work B 4×4 β cylinder with empirical noise, 6σ, a 0.10° link gate, minimum cosine 0.30 and 2 µm drift. Compare **Inclined · provisional mosaic** with **Inclined · true gauge mosaic**. Click Step through 4 and 6, then Finish. **Row + column** can also be selected under Sudoku rules. Apply rules after editing. Saving stores the applied settings and step for replay. The optimizer summary describes the last completed search and is transient.

### What changed

The hard comparator already swept transverse neighbors and restarted when orders contradicted one another. The new mode scores whole linked stretches of a detector row in both directions. For each pair of adjacent orders the cost is the best compatible total overlap of linked segments minus their actual total overlap along the inclined ray. Use the original relative-order and drift constraints. Breaking a link costs 8 µm equivalent, which caps the penalty. Missing links and edges with no compatible pairs carry no information. A lost short contribution can bias every normalized length on that ray.

Steps 1–2 enumerate and project the orders. For each direction, minimize upstream cost plus pair cost over all predecessor orders, subtract the local minimum, then sum the four directional messages. A fraction of the perpendicular messages supplies the prior for the next line. Each individual chain is solved exactly for its current prior. Repeated row and column updates approximate the coupled problem. All permutations re-enter consideration every pass. Retain those within the chosen margin of the best cost. Ties survive even at zero margin. The cost gap has no calibrated probability interpretation.

The log counts dropped and reopened orders across the field on each pass. Reached records initialization, and Conflicts counts hard exclusions only. The soft solver permits disagreement without hard exclusions. Stop after a complete round if messages change by at most 1e−7 or the limit is reached. Three rounds allow 2 + 4 × 3 = 14 steps. The rules slider permits up to 40 rounds.

### Selected pixels

At (23,7), U = −10.11 µm and v = −52.41 µm, both peaks are eligible. In increasing incident depth D the reference is G6 (#232) then G11 (#231), with a boundary at D = 28.30 µm. Of 53 β samples, hard propagation assigned 13 correctly. Rows alone at step 4 preferred the reverse by 11.04 µm equivalent and got only 13 of 52 assignments right. Both column passes by step 6 flipped the order, with 52 correct assignments and one unresolved boundary sample. That result survived to step 14. The initial large gap illustrates the risk of locking a row decision too early.

After tuning, row 7 had 2,054 of 2,084 cells filled and 2,012 correct. Columns 15–16 really do miss G6, with only G11 eligible. Their eight G6 samples are incorrectly assigned. No missing observation is synthesized. At (27,43) the tuned solver retained the reference six-peak order alone, with 152 of 155 assigned cells correct out of 160 total.

### Optimization and evaluation

**Filled** is the fraction of all sampled β cells with a unique reached observation on an unblocked ray. **Provisional correct** is the fraction of those assignments within Euclidean distance 0.10° in (φ, µ) of the synthetic center-ray label. This measures angular agreement. It cannot establish grain identity or exact boundary recovery. The denominator includes all β cells for recovery. With no assignments the percentage correct is undefined.

**Optimize & apply** uses the built cylinder, applied links, drift and boundary sampling. For three rounds it compares 48 combinations of column weight {0.5, 1, 2}, feedback {0.15, 0.25, 0.35, 0.65} and margin {0, 0.5, 2, 5} µm equivalent. It maximizes (correct − λ × wrong) / all β cells on calibration rows with exploratory λ = 2, adjustable from 0 to 10. Abstention scores zero. **Maximize filled only** instead maximizes coverage. Break ties by more correct, then more filled, then grid order. The search selects settings for this session only.

Rows 16–23 and 48–55 were withheld from parameter selection, along with examples 7 and 43. Only the former two blocks count toward held-out scores. All observations remain visible for propagation. Synthetic labels are used for calibration and evaluation only. Neighboring rows are correlated and share the same parents. This is a development check on one volume.

| Full field, 353,532 β cells | Filled | Correct among filled | Correct / all | Wrong |
|---|---:|---:|---:|---:|
| Hard orders, 2 µm | 16.23% | 96.69% | 15.70% | 1,902 |
| Hard orders, strict | 87.42% | 83.01% | 72.57% | 52,522 |
| Row + column, initial 0.5 µm margin | 98.30% | 97.55% | 95.89% | 8,502 |
| Tuned, λ = 2 | 98.09% | 97.66% | 95.79% | 8,111 |
| Coverage only | 98.37% | 97.50% | 95.91% | 8,706 |
| Coverage only, sample cell centers | 99.93% | 96.84% | 96.77% | 11,166 |

Both searches selected unit column weight and 0.25 feedback. The penalty chose a 2 µm margin and coverage chose zero. The penalized setting yielded 98.48% filled and 98.79% correct among filled on withheld rows. Relative to the initial setting, it lost six correct assignments there with unchanged wrong count. There is no demonstrated held-out gain from tuning.

With conservative coverage optimization, 5,520 unfilled cells touch two segments in one order, 10 have ambiguity across multiple orders and 229 have no coverage. Optional **Sample cell centers** evaluates half-open intervals at the midpoint and keeps outward support for segments containing no midpoint. It preserved prior assignments but only 3,062 of 5,522 added cells were correct (55.45%). At the selected pixel it filled the remaining cell incorrectly. Keep conservative boundaries for interpretation. The model still assumes one contiguous segment per eligible peak and equal yield. S05 and the α overlay remain deferred.

### Reproduction

[Conservative study](../../results/synthetic/lines-v3/study.json) · [Row 7 table](../../results/synthetic/lines-v3/row7.csv) · [Center sampling](../../results/synthetic/lines-centers-v1/study.json) · [Audit script](../../experiments/check_sudoku_lines.py)

Use fresh names for each run. The input digest is checked against the Work B manifest. The audit verifies full-field replay of the chosen setting. All 147 tests passed. Browser checks covered order reversal, both objectives, center sampling and session replay.

```powershell
.\.venv-darling\Scripts\python.exe -I -B experiments/check_sudoku_lines.py lines-v4
.\.venv-darling\Scripts\python.exe -I -B experiments/check_sudoku_lines.py lines-centers-v2 --centers
.\.venv-darling\Scripts\python.exe -B -m unittest discover -s tests
```
