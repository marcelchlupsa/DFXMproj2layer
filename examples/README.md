# Examples

From the workspace root, inspect the cached TF57 redo 8.1 projection using the DARLING environment.

```powershell
.\.venv-darling\Scripts\python.exe -I -B .\experiments\inspect_tf57.py .\data\legacy-stage-0b4\tf57
```

The command reads the existing sparse signal and measured motor grids. It prints their dimensions, median exposure and stored cell count. Supply a project-local directory with the two scan08 files if the original workspace archive is unavailable. Use `--help` to see the command without opening data.

## Reproduce the active benchmarks

From the same root, choose a new directory under results/. The commands create separate results and refuse to overwrite existing files.

```powershell
$inputs = '.\data\legacy-stage-0b4'
$output = '.\results\benchmark-example'
New-Item -ItemType Directory -Path $output
.\.venv-darling\Scripts\python.exe -I -B .\experiments\verify_s05_secondaries.py $inputs (Join-Path $output 's05_secondary_support.json')
.\.venv-darling\Scripts\python.exe -I -B .\experiments\benchmark_strain_gradient.py $inputs $output
.\.venv-darfix\Scripts\python.exe -I -B .\experiments\render_tf57_mosaicity.py $inputs $output
```

Use the workspace-local cache settings described in [setup](../SETUP.md). The [benchmark report](../docs/reports/active-benchmarks.md) records the observed results and assumptions.

Run the public tests without experimental inputs using `.\.venv-darling\Scripts\python.exe -B -m unittest discover -s tests -v`.

## TF57 gradient summary

This command creates its own new run directory. It requires the TF57 moments, profile CSV and projection inventory. See the [figure notes](../docs/reports/active-benchmarks.md#tf57-gradient-summary).

```powershell
$env:MPLCONFIGDIR = "$PWD\.dfxm\mpl"
 .\.venv-darling\Scripts\python.exe -I -B .\experiments\render_tf57_strain.py .\data\legacy-stage-0b4 .\results\tf57-strain-example
```

## Strain-free cube

Use the same project-local cache settings and optional Manim packages as the [angular overlap animation](#angular-overlap-animation). This version needs no acquisition files. The argument must name a new directory. For a quick draft append `--preview`.

```powershell
.\.venv-darling\Scripts\python.exe -I -B .\experiments\animate_cube.py .\results\cube-example
```

See the [cube experiment](../docs/reports/active-benchmarks.md#strain-free-cube) for the intensity scale and scan conventions.

## Angular overlap animation

Use the DARLING interpreter with the optional packages under `.dfxm/manim-v1`. The animation script appends that directory to its own import path. Other experiments continue to use the original environment. Choose a new run directory. Pass `--preview` for a 960 × 540 draft.

```powershell
$env:MPLCONFIGDIR = "$PWD\.dfxm\mpl"
$env:TEMP = "$PWD\.dfxm\tmp"
$env:TMP = $env:TEMP
.\.venv-darling\Scripts\python.exe -I -B .\experiments\animate_tf57_overlap.py .\data\legacy-stage-0b4 .\results\tf57-manim-example
```

The optional package list below records the additions for the locked Windows DARLING environment. Manim 0.22.1 uses Cairo and PyAV here. The srt distribution required a local wheel build. Run installation only for an authorized fresh setup, with the project-local cache settings from [setup](../SETUP.md).

```powershell
.\.dfxm\uv.exe pip install --python .\.venv-darling\Scripts\python.exe --target .\.dfxm\manim-v1 --no-deps av==18.1.1 beautifulsoup4==4.15.0 click==8.5.1 cloup==4.1.0 decorator==5.3.2 glcontext==3.2.0 isosurfaces==0.1.2 manim==0.22.1 manimpango==0.7.1 mapbox-earcut==2.1.0 moderngl==5.13.0 moderngl-window==3.1.1 networkx==3.6.1 pycairo==1.29.2 pydub==0.25.1 pyglet==2.1.19 pyglm==2.8.5 screeninfo==0.9.0 skia-pathops==0.9.2 soupsieve==4.1.5 srt==3.5.3 svgelements==1.9.6 typing-extensions==4.16.0 watchdog==7.1.1
```
