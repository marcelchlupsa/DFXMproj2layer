# Active experiments

Each entry point selects a dataset or experimental setting and calls shared code in `src/dfxmproj2layer/`. The strain benchmarks read preserved products in the active workspace. See [example commands](../examples/README.md) and [benchmark results](../docs/reports/active-benchmarks.md).

| Command | Purpose | Environment |
|---|---|---|
| [inspect_tf57.py](inspect_tf57.py) | Check scan 8.1 shape, exposure and stored signal cells | DARLING |
| [compare_tf57_crl.py](compare_tf57_crl.py) | Compare thin and compound lenses with [TF57](../docs/reports/active-benchmarks.md#conditional-crl-comparison) and render both derivations | DARLING |
| [verify_s05_secondaries.py](verify_s05_secondaries.py) | Recompute conditional layer support and verify each peak's flags | DARLING |
| [benchmark_strain_gradient.py](benchmark_strain_gradient.py) | Fit the saved projection and midlayer strain maps and compare the TF57 slope with a centered aperture | DARLING |
| [render_tf57_mosaicity.py](render_tf57_mosaicity.py) | Generate scan 8.1 μ–φ mosaicity and its Darfix HSV key | Darfix |
| [render_tf57_strain.py](render_tf57_strain.py) | Compare TF57 Z-sums, ray geometry, fitted and predicted slopes and residual maps | DARLING |
| [render_tf57_overlap.py](render_tf57_overlap.py) | Illustrate angular overlap and compare its height dependence with the TF57 sweep | DARLING |
| [animate_tf57_overlap.py](animate_tf57_overlap.py) | Animate the convolution and its projected height derivative under uniform illumination | DARLING with [optional Manim packages](../examples/README.md#angular-overlap-animation) |
| [animate_cube.py](animate_cube.py) | Scan a synthetic perfect cube in wavelength and height with linked detector rows | DARLING with [optional Manim packages](../examples/README.md#angular-overlap-animation) |

See the [archive guide](../docs/REPOSITORY_LAYOUT.md#historical-experiments) for the frozen midlayer, S05 and TF57 workflows.

## PCT registration

Review the existing [report and outputs](../docs/reports/pct-registration.md) first. For a fresh replay only, set `$processed` to the approved read-only directory containing the three MATLAB workspaces. Use the project-local cache settings in [setup](../SETUP.md), an existing local `results/pct_registration` parent and a new run name. The first command extracts several GB of private arrays. The original v1 provenance record separately inventories the MATLAB files and candidate Nabu headers.

```powershell
$run = '.\results\pct_registration\v2'
$env:OPENBLAS_NUM_THREADS = '1'
.\.venv-darling\Scripts\python.exe -I -B .\experiments\replay_pct.py $run --source $processed
.\.venv-darling\Scripts\python.exe -I -B .\experiments\refine_pct.py $run
.\.venv-darling\Scripts\python.exe -I -B .\experiments\export_pct.py $run
.\.venv-darling\Scripts\python.exe -I -B .\experiments\check_pct.py $run
```

### Stage 2C

See the [existing comparison](../docs/reports/pct-contrast.md) first. These commands use the private 2B v1 files and their hashes. The scripts share the RUN constant in fit_pct_contrast.py. Use a fresh run name there for any authorized repeat. Each command expects its predecessor to have succeeded. The independent interpolation and depth checks in verification.json were separate checks on the exported data.

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
.\.venv-darling\Scripts\python.exe -I -B .\experiments\fit_pct_contrast.py
.\.venv-darling\Scripts\python.exe -I -B .\experiments\fit_pct_contrast.py --affine
.\.venv-darling\Scripts\python.exe -I -B .\experiments\fit_pct_contrast.py --wider
.\.venv-darling\Scripts\python.exe -I -B .\experiments\score_pct_contrast.py
.\.venv-darling\Scripts\python.exe -I -B .\experiments\render_pct_contrast.py
```

### Stage 3A

See the [S05 mixture study](../docs/reports/s05-mixture.md) and existing local run `results/synthetic/3a-v1/`. For a repeat use the project cache settings in [setup](../SETUP.md), the preserved 0B.4 numerical manifest and local inputs. Set a fresh run path. The renderer reads the numerical run and creates its figures subdirectory.

```powershell
$env:NUMBA_CACHE_DIR = "$PWD\.dfxm\numba"
$env:NUMBA_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MPLCONFIGDIR = "$PWD\.dfxm\mpl"
$run = 'results/synthetic/3a-v2'
.\.venv-darling\Scripts\python.exe -I -B .\experiments\s05_mixture.py $run
.\.venv-darling\Scripts\python.exe -I -B .\experiments\render_s05_mixture.py $run
.\.venv-darling\Scripts\python.exe -I -B .\experiments\explain_s05_mixture.py $run
```

The last command reads the saved 3A arrays and S05 catalog, verifies parent hashes and checks domain integrals against the COM. It creates the P05 evidence map and three-panel blend explanation under `explanation-v3/` inside a fresh run.

### Single-pixel replay and continuous projection

See the [3A and 3B.2 results](../docs/reports/s05-interface.md). The first command reads the original 3a-v1 profiles and the historical 1×1 cache. Use the local cache settings above and fresh run paths for a repeat. The renderer saves both sets of figures under the slab run.

```powershell
$single = 'results/synthetic/3a-1x1-v2'
$slab = 'results/synthetic/3b2-v2'
.\.venv-darling\Scripts\python.exe -I -B .\experiments\s05_single.py $single
.\.venv-darling\Scripts\python.exe -I -B .\experiments\project_s05_interface.py $single $slab
.\.venv-darling\Scripts\python.exe -I -B .\experiments\render_s05_interface.py $single $slab
```

### Synthetic sheet sampling

See the [3B.3 report](../docs/reports/s05-sheets.md) and existing `results/synthetic/3b3-v1` first. The run uses the frozen 3B.2 projection and checks the 3A parent header. It has no experimental registration dependency. With the workspace cache settings, use a new destination for any repeat.

```powershell
$sheets = 'results/synthetic/3b3-v2'
.\.venv-darling\Scripts\python.exe -I -B .\experiments\sample_s05_sheets.py $sheets
.\.venv-darling\Scripts\python.exe -I -B .\experiments\render_s05_sheets.py $sheets
```

In `sheets.h5`, `continuous/<plane>/truth_um` and `pitch_<p>/<plane>/{sheet_um,estimate_um}` store the A and B coefficients. For any pair and ratio reconstruct the full angular signal with `(coefficients * [1, r]) @ profiles[pair]`. Use the stored axes and µ-fast flattening. The nominal `pitch_5/height/example` group also stores explicit close-pair angular arrays. For every pitch, `height_um`, `support_t_um` and `gap_um` preserve center heights, clipped ray intervals and total unsampled length. Zero-width intervals indicate no illumination. The independent Gauss–Legendre check in the v1 report was performed separately.

### Synthetic error budget

Review the [3B.4 report](../docs/reports/s05-budget.md) and saved `results/synthetic/3b4-v1` first. The three commands use the frozen 3b3-v1 inputs, check producer hashes and create fresh outputs. Use project-local cache settings from [setup](../SETUP.md).

```powershell
$budget = 'results/synthetic/3b4-v2'
$env:NUMBA_NUM_THREADS = '4'
.\.venv-darling\Scripts\python.exe -I -B .\experiments\score_s05_budget.py $budget
.\.venv-darling\Scripts\python.exe -I -B .\experiments\review_s05_budget.py $budget
.\.venv-darling\Scripts\python.exe -I -B .\experiments\render_s05_budget.py $budget
```

In `budget.h5`, `index[ratio,plane,scan,v,u]` selects one row of `weights` and of each per-map catalog in `results/<pair>`. Scan 0 is continuous. The next 56 scans follow the stored pitch order, with phase varying fastest. Native domain labels 1 and 2 index the two domain slots after subtracting one. Zero denotes missing assignment or a tied rank. `cells` indexes flattened φ-major, μ-fast angular cells. `mass` resolves domain by true component. Per-ratio groups r0, r1 and r2 correspond to 0.5, 1 and 2. Row metrics follow plane, scan, v with final pairs for brackets or midpoint and width. True references omit scan. Per-pitch hit counts and bounds follow phase, v, u, component. The v1 label replay and figure hash check in verification.json were separate checks.

### Synthetic volume and gradient check

See the [3D view and results](../docs/reports/s05-volume.md). Use the [local cache settings](../SETUP.md) and a fresh output directory. The first command uses the existing 3b4-v1 catalog. The second uses the Darfix environment for the HSV key and writes two PNGs and a standalone HTML viewer.

```powershell
$volume = 'results/synthetic/volume-v2'
.\.venv-darling\Scripts\python.exe -I -B .\experiments\s05_geometric_gradient.py $volume
.\.venv-darfix\Scripts\python.exe -I -B .\experiments\render_s05_volume.py $volume
```

### Synthetic polycrystal tests

See the [3B.5 report](../docs/reports/grain-cube.md). Use the [local cache settings](../SETUP.md) from the repository root. Keep the saved 3b5-v1 run intact. Choose a fresh directory. The first command creates the cube independently. The slab and angular commands require the local 3a-1x1-v1, 3b2-v1 and 3b3-v1 parents as a set. These private products are excluded from Git. The geometry tests run without them.

```powershell
$cube = 'results/synthetic/3b5-v2'
$env:NUMBA_NUM_THREADS = '4'
.\.venv-darling\Scripts\python.exe -I -B .\experiments\build_grain_cube.py $cube
.\.venv-darling\Scripts\python.exe -I -B .\experiments\review_s05_slab.py $cube
.\.venv-darling\Scripts\python.exe -I -B .\experiments\orient_grain_cube.py $cube
.\.venv-darling\Scripts\python.exe -I -B .\experiments\render_grain_cube.py $cube
.\.venv-darling\Scripts\python.exe -B -m unittest discover -s tests -v
```

In grains.h5, initial and extended contain face meshes by zero-based grain ID. Vertices and seeds use D,U,H in µm. The uint8 labels use H,U,D with cell centers in centers_um. ID 0 denotes the center grain. In row.npz, lengths_um uses column then ID, profiles use ID,φ,μ and intensity and labels use column,φ,μ. Domain labels are local to each column. In slab.npz, mae uses pitch, slope, phase and intensity holds the continuous and two weighted μ profiles. These are synthetic fixtures outside the persistent observation schema.
### Stage 2D

See the [stack displacement report](../docs/reports/stack-displacement.md). Run from the project root with [local caches](../SETUP.md) and a fresh output name. Use the preserved Stage 0B.4 inventory, sparse inputs and training maps, 2B v1 and 2C contrast-v1. The last script verifies the saved results and outputs its figures to a new review directory.

```powershell
$stack = 'results/pct_registration/stack-v2'
$env:OPENBLAS_NUM_THREADS = '1'
.\.venv-darling\Scripts\python.exe -I -B experiments/stack_displacement.py $stack
.\.venv-darling\Scripts\python.exe -I -B experiments/score_stack_displacement.py $stack
.\.venv-darling\Scripts\python.exe -I -B experiments/check_stack_motors.py $stack
.\.venv-darling\Scripts\python.exe -I -B experiments/render_stack_displacement.py $stack
.\.venv-darling\Scripts\python.exe -B -m unittest discover -s tests -p test_stack_geometry.py
```

Local stack-v1 uses CPython 3.11.15, NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0 and Matplotlib 3.11.2. See coordinates.json for parents and geometry, rigid.json for optimization histories, scores.json for numerical hashes, motor_frame.json for the positioner check and review/verification.json for verification and figure hashes. The 2D logs are in .dfxm/tmp/2d-*.log. Isolated mode omitted the workspace from unittest imports on the first attempt. The repository discovery command above passed four tests.
### Stage 2D.2

Use the verified `stack-v1` run and its project-local parents. Use the local cache settings from [setup](../SETUP.md). Select a fresh output path.

```powershell
$stack = 'results/pct_registration/stack-noshear-v2'
$env:OPENBLAS_NUM_THREADS = '1'
.\.venv-darling\Scripts\python.exe -I -B experiments/fit_stack_without_shear.py $stack
.\.venv-darling\Scripts\python.exe -I -B experiments/review_stack_without_shear.py $stack
```

See the [report](../docs/reports/stack-without-shear.md). In stack-noshear-v1, fit.json records matrices, fixed models, training histories, software versions and hashes. The reslices use native section, row and column sampling. A repeated rendering can use a fresh directory with `--review review-v2` or another unused name. Logs are under .dfxm/tmp/2d2-*.log.

### Stage 3C

See the [evaluation](../docs/reports/s05-blind.md). Use the local protected D20 strips, .dfxm/stage-0b4/run-v1 hash manifest and existing 3a-1x1-v1, 3b2-v1 and 3b5-v1 runs under results/synthetic. The recorded run is 3c-v1. Use a fresh name to reproduce with the local environment. Stop on any nonzero exit.

```powershell
$env:TEMP = "$PWD\.dfxm\tmp"
$env:TMP = $env:TEMP
$env:MPLCONFIGDIR = "$PWD\.dfxm\mpl"
$env:XDG_CACHE_HOME = "$PWD\.dfxm\cache"
$env:NUMBA_CACHE_DIR = "$PWD\.dfxm\numba"
$env:OPENBLAS_NUM_THREADS = '1'
$env:NUMBA_NUM_THREADS = '4'
$env:MPLBACKEND = 'Agg'
$run = 'results/synthetic/3c-v2'
$python = '.\.venv-darling\Scripts\python.exe'
& $python -I -B experiments/s05_noise.py $run
& $python -I -B experiments/run_s05_blind.py $run
& $python -I -B experiments/score_s05_blind.py $run
& $python -I -B experiments/plot_s05_blind.py $run
& $python -B -m unittest discover -s tests
```

- `noise.h5` holds signed projection maps and both subtracted medians for every scan/bin. Reconstruct signed layers by averaging the original strip and subtracting the stored medians in order. `noise.csv` records tails. `noise.json` records parents, versions and hashes.
- In `blind.h5` the parent ID is case/signal/replay/observations + zero-based row index, with trace index into the 4×4 background library. The motor grid, per-case mask and position are shared. Each threshold adds t3 or t6/native plus the DARLING label. Domain columns are site, label, cell count, integral, maximum, φ and μ. Winners use −1 for absent and 0 for a tie. Links retain those columns excluding site, with zero ID for no unique match within min(0.16°, half separation). All domain IDs survive. Inferred components reference the same site, entire label map and both eight-site flanks. Separate truth and known-template control groups never seed the estimator.
- Trim each end's largest and smallest value per cell. Label means above 3.5/√8 σ. Keep domains with ≥3 cells and ≥20% of the strongest eligible integral on that flank. Exclude coincident pairs within 0.14° then take the closest remaining pair. Fit all valid cells within 0.36° of either center plus template support. Normalize profiles to unit mass. Candidate shifts use ±0.05° along one motor. Flexible singles also allow averaged shifts, 30% adjacent μ shoulders or their symmetric mean. Four folds use (φ index + 2 × μ index) modulo 4. Favor flexibility for held-out squared-error gains above 4 for singles or 8 for pairs. Require a pair gain above 12, in-sample gain above 12 against the flexible single, positive coefficients and detection. Nonpositive predictive gain favors a single. Preserve intermediate cases as ambiguous.
- Under each threshold, `inference` records flank IDs, empirical bank, mask, four alternatives' variant IDs (−1 means inactive), coefficients, residuals in row-major ROI order, held-out and in-sample scores, candidate centers and decision state. Only state 3 accepts two. State 0 is missing, 1 single and 2 ambiguous. Angle units are degrees and signal units are projection σ. Divide by trial scale for original synthetic units.
- Use `score-v2` for counts, per-replay metrics and models, U8 and crossing diagnostics. It separates excluded pure sites from missing pair evidence. Rank on the nearest anchor within 0.2° for global COM and winners. Crossings of these discrete ranks use bracket midpoints. For linked domains and inferred weights interpolate signed differences only between adjacent supported sites. Keep observed ties, multiple crossings, disconnected runs and absent evidence. The earlier score files at run root are superseded. Current PNGs are in `score-v2/figures-v2`. Logs are local under `.dfxm/tmp/3c-*.log`.

### Stage 4A

[Report](../docs/reports/s05-experimental.md) · private run `results/s05-4a-v2`. The initial open-window pilot in s05-4a-v1 is superseded. Reuse the local cache variables and interpreter from Stage 3C above. Use a fresh directory, inspect the initial CSV before expansion and stop on errors.

```powershell
$python = '.\.venv-darling\Scripts\python.exe'
$run = 'results/s05-4a-v3'
& $python -I -B experiments/s05_panel.py $run initial
& $python -I -B experiments/s05_panel.py $run development
& $python -I -B experiments/check_s05_panel.py $run
& $python -I -B experiments/s05_ray_context.py $run
& $python -I -B experiments/review_s05_panel.py $run
& $python -B -m unittest discover -s tests
```

Each panel JSON freezes input and output hashes. In schema s05-projection-1, observations/bK/X_Y contains signed counts, native D20 peak IDs and assigned samples. Pair IDs with resolution and scan. Motor and frame provenance uses s05/motor_points.csv, tf57_match/inventory.csv and the 3c-v1 noise parent. Train/test masks are registration metadata only. Under patch or domain, key each case by native ID. The target is xy index zero. Anchors record donor IDs and inference stores template banks, fold selections, weights, centers, predictions via weights and variants, and residuals in mask order. Variant −1 is inactive. Model indices 0–3 follow 3C. Divide rates by no additional exposure. HDF5 profiles are counts, solver weights and residuals are in σ units, and fine weights are counts.

Group ≥3-cell non-edge neighbors within 0.38° of the target using 0.10° clusters from ≥2 distinct sites. Use inverse detector distance weights and retain up to four templates separated by ≥0.16°. Fit within 0.36° plus target cells. The domain sensitivity excludes other assigned labels and requires ≥35% template capture before fitting. Use the 3C margins plus same pair with positive amplitudes in ≥3 folds and >10% per component. Interpret only internal pairs as proposed splits. The signed fine reconstructions reuse the selected shapes. Layer link shift strings follow nominal, +column, −column, +row, −row. Review tables and PNGs reside under review. Logs are local under .dfxm/tmp/4a-*.log.

#### 4A spatial check

After freezing the development panel, run the following once per fresh panel with the same environment.

```powershell
& $python -I -B experiments/s05_continuity.py $run
& $python -I -B experiments/verify_s05_continuity.py $run
```

The saved check is in results/s05-4a-v2/continuity-v1. The scripts verify parent hashes and use only the saved 4×4 projection observations. In folds.h5 each target ID and direction references the parent domain window. The held site is excluded before clustering. Native indices address native_ids with the target last. Trial indices address trial_centers, retaining the other eligible IDs in order and appending the fitted pair only for internal splits. Unmatched indices are −1. Directions refer to detector indices, with up decreasing row. The verification file recounts maximum matching cardinality independently and checks donor exclusion. Counts across edges can reuse sites.

### Stage 4B

[Population and depth report](../docs/reports/s05-populations.md). Use the cache settings from Stage 3C above, the verified local 3C and 4A products and the registered PCT and historical numerical parents. The recorded run is `results/s05-4b-v1`. Choose a new directory and stop on errors.

```powershell
$python = '.\.venv-darling\Scripts\python.exe'
$run = 'results/s05-4b-v2'
& $python -I -B experiments/build_populations.py $run
& $python -I -B experiments/match_populations.py $run
& $python -I -B experiments/depth_order.py $run
& $python -I -B experiments/score_populations.py $run
& $python -I -B experiments/verify_populations.py $run
& $python -I -B experiments/plot_populations.py $run
& $python -B -m unittest discover -s tests
```

- In `layers.h5` and `projection.h5`, populations-1 is an experimental association product. Use the run, acquisition, method, rule and population ID together. The population array follows observation order. −1 denotes ineligible. Each method stores zero-based sites and a CSR of angular samples. The projection parent is an index into peaks. Branch 0 retains DARLING, 1 and 2 distinguish split children. Consult fits by original ID for donor IDs, variants, angular folds, centers, weights and residuals in σ units. Assigned profile samples are counts. Use the 4A convention for model alternatives. In edges the rule-specific status is 1 for retained links, −1 for collision and 0 for screened out. Original native profiles remain accessible.
- `forward.h5` joins layer indices to flattened S05 pixels (252 columns, origin 2,98) with projected angular rates. In `matches.h5`, each rule and region has layer population–site rows and profiles, with a separate link table per method. Observation points to the projection method catalog and reference indexes this region’s layer rows. Check links_per_obs and links_per_reference for zeros. No layer association is required for a measurement to survive.
- Use `layer-statistics.csv` for sampled sections and `statistics.csv` for projected footprint statistics. In `matrix.csv` the dice column uses compatible common sites in the numerator. The `unique` flag requires exactly one selected partner on each side within a region. Support changes in `paired.csv` concern unique correspondences, while `site-support.csv` counts compatible population–site links. The split fine checks use distinct non-edge ≥3-cell neighbors within 0.10° in each fine footprint.
- Section 45 and the S02 pixel use the registered PCT and preserved TF57 angular products. `depth.h5` retains the cuts, ray arrays and signal profiles. The example angular display uses the average motor coordinates along each grid direction for plotting only. Use `review-v2` for figures. JSON headers record parent and output hashes. Local logs are in .dfxm/tmp/4b-*.log.

### Stage 4C.1–4C.4

[Inclined bundle report](../docs/reports/s05-inclined.md). Use the local cache settings above. Recorded results are in `results/s05-4c-v2` and `review-v1`. The incomplete v1 stopped on ordering of nearly tied φ coordinates. The corrected check matches original IDs by pixel and angular support and verifies all assigned values. Use a fresh path and stop on errors.

```powershell
$python = '.\.venv-darling\Scripts\python.exe'
$run = 'results/s05-4c-v3'
& $python -I -B experiments/s05_inclined.py $run
& $python -I -B experiments/review_inclined.py "$run/review-v1"
& $python -B -m unittest tests.test_ray_assignment tests.test_populations tests.test_registration tests.test_stack_geometry tests.test_pct_contrast tests.test_s05_continuity tests.test_projection_panel
```

- `rays.json` records versions, code and parent hashes. Local logs are in `.dfxm/tmp/4c-*.log`. Requires the archived scan08 grid and sparse intensities, tf57_slices projection reference, 4B projection, tomo3 and 2D.2 transforms. No new layer measurements enter the analysis.
- In `rays.h5` schema s05-rays-1, projection/ray indexes projection/pixel (absolute zero-based row × 256 + column). Observation rows index profiles in CSR order on the measured φ, μ grid. Identify a peak by run, scan and uid. The 4B D20 IDs are separate. Populations and edges are derived.
- For model C or wider, unravel voxel in shape_yxz with C indexing. Divide cell by 101 for ray and use remainder for nominal depth bin. Depth in µm equals (bin − 50) × depth_pitch_um. For each upper cut, require both the bin window and the voxel's own contrast strictly between 17.25 and the cut. Assignment indexes projection/angle_deg for a single reachable parent, −1 indicates none and −2 denotes competition. For each reachable alternative, peak and depth index the parent and bin with its cost. Unreachable eligible candidates remain implicit in the same-ray window. No additional intensity is generated.
- `checks.csv` compares cases. Stable counts use the same parent, ray and depth bin as C at cut 42. `review-v1/review.json` includes all-case intersections and geometry checks. Stable voxel counts refer to baseline voxels in stable bins.

### Phase and partition challenges

[4C.4a/b report](../docs/reports/phase-partitions.md). Use the project cache settings above and fresh directories. Stop after any error. Keep 4B depth, 4C rays, 3B.5 geometry and angular row and 3C noise with their manifests. Recorded products are results/s05-4c4a-v1 and results/synthetic/{4c4b-beta-v1,4c4b-plates-v2,4c4b-review-v1}. The first plate attempt stopped on analytic slivers lost by discretization. The revised scorer keeps missing pieces at zero IoU and adds on_ray and sampled counts. The code hashes of the earlier β-only run predate this change. Its 15 pieces were all sampled and review reproduced its overlap and angular scores.

```powershell
$python = '.\.venv-darling\Scripts\python.exe'
$phase = 'results/s05-4c4a-v2'
$beta = 'results/synthetic/4c4b-beta-v2'
$plates = 'results/synthetic/4c4b-plates-v3'
$review = 'results/synthetic/4c4b-review-v2'
& $python -I -B experiments/refine_phase.py $phase
& $python -I -B experiments/partition_challenge.py $beta --baseline-only
& $python -I -B experiments/partition_challenge.py $plates
& $python -I -B experiments/review_partitions.py $review $beta $plates $phase
& $python -B -m unittest discover -s tests
```

- phase-paths-1 in phase.h5 uses the voxel order of C in s05-4c-v2/rays.h5. Numeric groups under each material method store reselected seeds and assignments in the existing ray convention. Fixed holds sparse direct candidates scored by highest surviving threshold, with the source support restricted to overlapping bins. The five summary counts use levels .3 through .7. Section45 contains the illustrative separate 2D PCT analysis.
- planar-challenge-1 in challenge.h5 uses µm and degrees. Flatten V,U in C order. D indexes incident depth. Width, angular step and clean or empirical identify a case. Empirical noise_index points to 3C background rows normalized by scan-1/bin4 sigma. Parts, chord length in µm along the diffracted ray, truth, centers and templates belong to simulation and scoring. Truth −1 is outside β. Assignments index local angular observations, with −1 unreached and −2 competing. Hybrid uses both saved path sets. Component −1 is unassigned. The spatial overlap score is separate from angular accuracy. Fragmentation counts true pieces with multiple components each covering ≥5% of the piece. Merges count components overlapping multiple pieces each contributing ≥5% of that component.
- Review audit.csv counts sampled positions on rays with one or multiple eligible observations. The saved phases, challenges and review have separate JSON hashes. Execution logs are in .dfxm/tmp/4c4*.log.

### Stage 4C.4c

[Phase path correction](../docs/reports/phase-path-correction.md). Use the local interpreter and cache settings above. The audit verifies the phase, ray and section manifests, loads the archived scorer from the `sudoku-method-groundwork1` tag and checks its digest. The pre-correction 4C.4a baseline is in results/s05-4c4a-v1. Running refine_phase.py on current main uses the corrected scorer. Preserve historical products and choose a fresh output path. The recorded audit is results/s05-4c4c-v3 with review-v2. The first two attempts stopped on replay roundoff before coverage metrics were written.

```powershell
$python = '.\.venv-darling\Scripts\python.exe'
$run = 'results/s05-4c4c-v4'
& $python -I -B experiments/reassess_phase.py $run
& $python -I -B experiments/review_phase_correction.py "$run/review-v1"
& $python -B -m unittest discover -s tests
```

- `comparison.h5` uses the saved section image indices and the exact C voxel order in s05-4c-v2/rays.h5 for S05. Mask datasets identify morphological proxies. Score and candidate arrays preserve the old and corrected runs. An assignment of −1 denotes no reached parent, and −2 denotes competition. Peak and depth arrays retain all reached alternatives and their costs.
- `scores.csv` uses corrected minus original scores and counts changes greater than 3×10⁻⁷ in magnitude. `classifications.csv` and `components.csv` use the full numeric thresholds on native PCT samples or section pixels. `intervals.csv` uses registered ray arc lengths of thresholded bin runs in µm. Interval endpoints in HDF5 are inclusive.
- `propagation.csv` reports reselected and fixed policies. Candidate voxel denominators are the whole mapped region, eligible rays, and passing bins. Each distinct native voxel is counted once per policy, threshold and model. Observations and voxels retain their original IDs through the archived ray catalog. Local logs are in .dfxm/tmp/4c4c-*.log.

[4C.4d commands and results](../docs/reports/cylinder.md) use `cylinder_challenge.py` then `review_cylinder.py`. Supply fresh directories under results/synthetic and preserve the 4C.4b archives.

[4C.4e commands and suite](../docs/reports/lamella.md) use `lamella_challenge.py` then `review_lamella.py` with the verified cylinder reference. Preserve the input-only groups, scores and prospective reserved cases. No new solver is authorized.

## Work Package A

Use [the export and verification procedure](../docs/reports/registered-volumes.md) with `export_registered_stack.py` and `pack_registered_stack.m`. The [MATLAB example](../examples/view_tf57_registered.m) opens the v7.3 workspace and generates matched sections. Keep all derived experimental products under ignored results.

## Work Package B

Follow the [benchmark report](../docs/reports/sudoku-benchmarks.md) for the observation-only experiment, scoring, replay paths and the reserved cases. Work Package B does not release solver development.
