# Darfix and DARLING on Windows x64

Open this directory in VS Code. Press **Ctrl+Shift+P**, select **Tasks: Run Task**, then choose **DFXM - Set up both environments**. The task needs access to PyPI, files.pythonhosted.org and GitHub release downloads. It uses Windows PowerShell and does not require a VS Code Python extension.

Setup verifies the [uv 0.11.14 Windows x64 wheel](https://pypi.org/project/uv/0.11.14/#files) against its SHA-256 checksum, extracts uv and installs a local Python 3.11 under `.dfxm`. It skips Python registration and PATH changes. Each environment gets a separate set of packages. Only the two top-level releases are pinned.

| VS Code task | What it does |
| --- | --- |
| Darfix - Launch Orange | Runs `.venv-darfix\Scripts\darfix.exe` to open the [Darfix Orange canvas](https://darfix.readthedocs.io/en/latest/). Repeat to request another window. |
| DARLING - Open Python | Opens `.venv-darling\Scripts\python.exe` with [DARLING](https://github.com/AxelHenningsson/darling) imported as `darling`. Type `exit()` to close. |
| DFXM - Check both environments | Runs dependency and import checks. Setup also runs these automatically. |
| DFXM - Check shared dependencies | Resolves both requirements lists together for the Darfix Python interpreter without installing the combined set. |

The two launch tasks can run at the same time. Each allows up to eight task instances. Give concurrent workflows distinct output paths to avoid overwrites. For a quick GUI check, open **Help > Example workflows** in Darfix.

To open an existing workflow from a PowerShell terminal in this folder, run

```powershell
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File .\dfxm.ps1 Orange -Workflow ".\example.ows"
```

Replace `example.ows` with your workflow path. The task execution policy applies only to the child PowerShell process.

## Compatibility and scope

[Darfix 7.1.1](https://pypi.org/project/darfix/7.1.1/) and [darling-pypi 2.0.0](https://pypi.org/project/darling-pypi/2.0.0/) both allow Python 3.11. A successful shared dependency check means the declared versions can be resolved together. A combined environment still needs import, workflow and GUI tests. Separate environments allow either package to change its scientific dependencies independently.

Setup checks existing environment directories without reinstalling into them. If an install fails after creating a directory, a rerun will report the incomplete environment. Keep that directory for inspection. A download failure before uv is extracted can simply be retried when network access is available.

The tasks direct temporary files and common Python caches into `.dfxm`. They do not enforce a sandbox. VS Code, Qt and third-party applications may use Windows profile or registry settings when run outside a sandbox.
