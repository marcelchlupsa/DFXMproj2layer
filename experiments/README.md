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
