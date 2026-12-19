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
