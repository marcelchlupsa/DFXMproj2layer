# Stage 0B.4 · Active repository layout

**2026-12-17 · Ready for review.** The owner asked to reduce the active code footprint and use focused tests instead of replaying historical experiments for this layout change. See the [decision register](../DECISIONS.md) and [layout guide](../REPOSITORY_LAYOUT.md).

## Migration

The work began on main at `58c60ad`, the commit published under the [stage-0b4 tag](https://github.com/marcelchlupsa/DFXMproj2layer/tree/stage-0b4). Remote main was last verified at `340b68a`. The worktree was clean at entry. The historical darfix workspace was neither accessed nor modified.

- Retired 204 tracked files whose paths and worktree content matched the tag in the 14 experiment directories and three root scripts. The tag retains 97 Python scripts, the extensionless S05 audit, 92 PNGs, one PDF and 13 experiment Markdown files. Active Markdown links now point to the exact published checkpoint for those files.
- Moved 308 ignored files, totaling 4,459,290,474 bytes, into `data/legacy-stage-0b4/` with their relative paths intact. Files were moved in the same workspace. Inventory and sizes were verified. The two inputs exercised by the new command also matched their Stage 0B.4 SHA-256 records. The ignored pre-move inventory is `.dfxm/layout-v1/private-inventory.csv`.
- Extracted the saved scan read from the old projection module into [src/dfxmproj2layer/scan.py](../../src/dfxmproj2layer/scan.py). The [experiment command](../../experiments/inspect_tf57.py) selects the two scan08 files with an explicit project-local path. The reader preserves the CSR signal, measured motor grids in phi and mu_center order and median exposure. It checks format and dimensions without applying new masks or running a fit. The historic entry points retain their prior imports, CLI and paths at the tag.

## Focused checks

Using the DARLING environment, CPython 3.11.15, h5py 3.16.0, NumPy 2.4.6 and SciPy 1.17.1, both [synthetic tests](../../tests/test_scan.py) passed. They checked saved angular order, sparse signal, exposure and rejection of a missing signal row. The [example command](../../examples/README.md) ran against the moved TF57 data and reported 41 by 40 angular settings, 256 by 256 detector bins, 206,232 stored cells and a median exposure of 0.49995584 s. The command's help also ran independently of the data. Historical numerical workflows were not replayed for this change.

Verified 177 local Markdown targets, 122 pinned historical file paths against the tag, and 19 heading anchors. The Git whitespace check passed. Both the scan inputs and a sample results path matched ignore rules.

Main remained at 58c60ad. There was no environment change, scientific product rewrite, commit, new tag or push. Elevated execution was used for the retirement of the verified tracked files. A PowerShell version command initially lost its embedded quotes and was rerun with its source on standard input. An initial docs edit failed before reaching the shell and was replaced by a patch and a targeted link update.

Files added outside the ignored data and tool trees include the layout guide and this audit, README files for data, results, experiments and examples, the active experiment, the package initializer and reader, and the focused tests. The root README, setup, handoff, roadmaps, decision register, bibliography, data model, glossary and audit and report indexes or records have updated layout wording or historical links. Review the working tree before any commit or publication.
