# Repository layout

| Directory | Contents |
|---|---|
| [src/](../src/dfxmproj2layer/) | Reusable code that can be imported without opening an experiment. |
| [experiments/](../experiments/README.md) | Active dataset entry points and their settings. |
| [tests/](../tests/README.md) | Small, local checks for the public code. |
| [examples/](../examples/README.md) | Usage with explicit input paths. |
| [docs/](../README.md#using-the-code) | Decisions, scientific methods, run records and report links. |
| [data/](../data/README.md) | Ignored private inputs and preserved products. |
| [results/](../results/README.md) | Ignored outputs in a fresh directory per run. |

From the workspace root, run the focused tests with `.\.venv-darling\Scripts\python.exe -B -m unittest discover -s tests -v`. These tests use a small generated scan and require no experimental inputs.

## Historical experiments

The published [Stage 0B.4 snapshot](https://github.com/marcelchlupsa/DFXMproj2layer/tree/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9) contains the original midlayer, S05, TF57 and supporting experiment sources, reports and figures. Use the pinned links in the [evidence guide](reports/README.md) to find specific results.

The historical workspace at `projects/darfix` is read-only for Codex. The published snapshot supplies the original entry points and their relative paths. The active checkout keeps its already preserved private files under `data/legacy-stage-0b4/` in their original relative layout. This ignored directory contains the products and local guards. It does not contain a second copy of the historical source tree.

If an old entry point is needed, use the tagged sources and the preserved inputs in a fresh workspace-local run directory. Keep sibling directories together because the old scripts share imports and caches. Review side effects before running a historical script with an explicit project-local interpreter.

The active workflows cover the cached TF57 inspection, S05 peak support, the strain comparison and mosaicity rendering. See the [experiment index](../experiments/README.md). Extract further code when an active experiment needs it. Use the [0B.4 regression record](audits/stage-0b4.md) as evidence for the historical products and test the behavior affected by each extraction.
