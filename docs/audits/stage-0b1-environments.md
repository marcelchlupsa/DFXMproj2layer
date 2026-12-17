# 0B.1 evidence · Python environments

2026-12-17 · [Audit](stage-0b1.md). W is the current outer darfix directory. R is the nested Git checkout. All paths below are relative to W. Both environments and the only configured local runtime live in W. R contains the matching setup files without the installations.

| Evidence | Darfix and Orange | DARLING |
|---|---|---|
| Executable | `.venv-darfix\Scripts\python.exe` | `.venv-darling\Scripts\python.exe` |
| pyvenv.cfg | CPython 3.11.15, uv 0.11.14, system packages disabled | Same |
| Requirements | `requirements-darfix.txt` pins darfix[full]==7.1.1 | `requirements-darling.txt` pins darling-pypi==2.0.0 |
| Logical size | 947.8 MiB | 498.2 MiB |
| Files in Scripts containing the old absolute path | 70 including python.exe and darfix.exe | 18 including python.exe |
| Hashed RECORD entries checked | 26,905 | 6,207 |

The common pyvenv.cfg home is an absolute path to `.dfxm\python\cpython-3.11-windows-x86_64-none`. The reparse point has an absolute in-workspace target ending in `cpython-3.11.15-windows-x86_64-none`. Both launchers have SHA-256 `3bac4417bd766df0c508388e307daa8b31b92b5a5f18aa2933dc44a4b0330ea4`. The analysis interpreter reported 3.11.15. Darfix version evidence comes from metadata. No scientific package imports or GUI tests were run.

### Execution and rebuild

- Preferred invocation from W uses an explicit executable, for example `.\.venv-darling\Scripts\python.exe -I -B --version`. Optional PowerShell activation in separate shells uses `. .\.venv-darling\Scripts\activate.ps1` or `. .\.venv-darfix\Scripts\activate.ps1`. Continue to use explicit paths after activation.
- Both copies of `.vscode/tasks.json` invoke `powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File .\dfxm.ps1 <Action>` using the opened workspace folder. Setup targets both environments. Orange starts darfix.exe, optionally with -Workflow. Darling opens an interactive session. Both launch tasks allow eight instances. Check invokes uv pip check and imports. Compatibility compiles a joint dependency set and may need the network. These tasks can write caches. No project interpreter selection in settings.json or .code-workspace was found. Editor state stored outside W was out of scope.
- The launcher sets the working directory to its own folder, redirects common profile, temporary and plotting paths, uses local uv with managed Python and copy mode, and avoids registry installation. It creates supporting directories even for checks. W has about 1,058 MiB in .dfxm/cache, 70.8 MiB of managed Python and 64.7 MiB of uv.exe. Preserve the original .dfxm with its Orange settings, logs, registries, matplotlib, Numba, secondary uv cache, Stage 0A pypdf 7.4.0 target and private extracted paper text. Rebuild tools in a clean location. Do not publish these caches.
- After a move, provision a fresh local runtime and reinstall **all distributions below** into their respective environments. Existing Setup skips installation for existing directories and requests the 3.11 series. Neither this nor the two top-level pins guarantees the recorded patch and transitive versions. Before migration, prepare reviewed constraints and compatible wheel hashes, verify availability of 3.11.15 and preserve the old runtime until both replacements pass checks. No package or environment changes were made.

### Integrity limits

Read distribution METADATA, direct URL markers and RECORD statically. Both scans agreed. No direct_url.json, editable evidence, egg links or Git installation metadata appeared. No missing hashed entries or unexplained digest mismatches remained. Seven qasync 0.28.0 digests initially differed from base64url encoding. All seven matched hex SHA-256 and the local cached copies byte-for-byte. Each environment has the expected unlisted _virtualenv.py and _virtualenv.pth bootstrap pair. No other unlisted Python, PTH, DLL or PYD files were found in site-packages. This checks consistency with local records. It cannot authenticate upstream artifacts, resolve original package provenance in the absence of metadata or exclude edits to unhashed files.

## Installed distributions

Observed metadata for reconstruction planning. These lists lack build hashes and platform markers. Review them before treating them as install inputs.

### Darfix and Orange · 107 distributions

```text
annotated-types==0.8.0
AnyQt==0.2.2
asttokens==3.0.2
attrs==26.1.0
cattrs==26.2.1
certifi==2026.11.20
charset-normalizer==3.5.3
cloudpickle==3.1.3
colorama==0.4.6
colorspacious==1.1.2
colorstamps==0.1.3
comm==0.2.3
commonmark==0.9.2
contourpy==1.3.3
cycler==0.12.1
darfix==7.1.1
debugpy==1.8.22
dictdiffer==0.10.0
docutils==0.23.1
esrf-pathlib==1.1.0
eval_type_backport==0.4.0
ewoks==6.0.0
ewokscore==5.0.0
ewoksorange==5.0.1
ewoksutils==1.10.0
executing==2.3.0
fabio==2026.6.0
filelock==4.6.1
flexcache==0.3
flexparser==0.4
fonttools==4.69.1
h5py==3.16.0
hdf5plugin==7.1.0
idna==3.22
ImageIO==2.38.2
ipykernel==7.4.0
ipython==9.19.1
ipython_pygments_lexers==1.2.0
jedi==0.20.2
joblib==1.6.0
jupyter_client==8.10.0
jupyter_core==5.9.1
kiwisolver==1.5.1
lazy-loader==0.6
llvmlite==0.50.0
lxml==6.2.1
Mako==1.4.3
MarkupSafe==3.0.4
matplotlib==3.11.2
matplotlib-inline==0.2.2
narwhals==2.31.0
nest-asyncio2==1.7.4
networkx==3.6.1
numba==0.68.1
numpy==2.4.6
opencv-python-headless==5.1.0.95
orange-canvas-core==0.2.11
orange-widget-base==4.29.0
packaging==26.4
parso==0.8.8
pillow==13.0.0
Pint==0.25.3
pip==26.3.1
platformdirs==4.15.1
pooch==1.9.0
prompt_toolkit==3.0.53
psutil==7.2.2
pure_eval==0.2.4
pydantic==2.14.4
pydantic_core==2.50.5
Pygments==2.21.0
pyopencl==2026.1.5
PyOpenGL==4.0.0
pyparsing==3.3.3
PyQt6==6.12.1
PyQt6-Qt6==6.12.1
PyQt6_sip==13.13.1
pyqtgraph==0.14.0
python-dateutil==4.0.0
pytools==2026.1.1
PyYAML==6.0.5
pyzmq==27.3.0
qasync==0.28.0
QtAwesome==1.4.2
qtconsole==5.7.2
QtPy==2.4.3
requests==2.34.2
requests-cache==1.3.3
scikit-image==0.26.0
scikit-learn==1.9.1
scipy==1.17.1
silx==3.1.3
siphash24==1.9
stack-data==0.6.3
tabulate==0.10.0
threadpoolctl==3.8.0
tifffile==2026.3.3
tornado==6.6.2
tqdm==4.70.1
traitlets==5.16.1
truststore==0.10.5
typing_extensions==4.16.0
typing-inspection==0.4.5
tzdata==2026.6
url-normalize==4.0.0
urllib3==2.8.1
wcwidth==0.9.6
```

### DARLING · 24 distributions

```text
colorama==0.4.6
contourpy==1.3.3
cycler==0.12.1
darling-pypi==2.0.0
fonttools==4.69.1
h5py==3.16.0
hdf5plugin==7.1.0
kiwisolver==1.5.1
llvmlite==0.50.0
markdown-it-py==4.3.0
matplotlib==3.11.2
mdurl==0.1.2
meshio==5.3.5
numba==0.68.1
numpy==2.4.6
packaging==26.4
pillow==13.0.0
Pygments==2.21.0
pyparsing==3.3.3
python-dateutil==4.0.0
rich==15.0.0
scipy==1.17.1
tqdm==4.70.1
tzdata==2026.6
```
