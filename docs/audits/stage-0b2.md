# Stage 0B.2 · Workspace promotion

**2026-12-17 · Promotion verified.** The owner confirmed that Promote.ps1 reported PROMOTION VERIFIED. The preparation record below describes the earlier state. The promoted checkout is now the sole active workspace. [Handoff](../HANDOFF.md) · [Decision D29](../DECISIONS.md) · [Prior inventory](stage-0b1.md) · [Products](stage-0b1-products.md) · [Environment records](stage-0b1-environments.md).

## Verification at the promoted root

- Codex working directory, authorized project write root and Git root agreed. One worktree, main at 3c2b868, origin as recorded, ancestry intact and baseline-pre-consolidation at 4f1dd08. The index matched all 227 HEAD paths. The eleven unstaged edits and untracked migration report matched the expected inventory. No staged paths or tracked files matching ignore rules.
- All 320 copies were readable through the end of each file, totaling 4,516,832,552 bytes. All 25 large intermediates matched the recorded sizes. The 277-file digest and nine individually recorded hashes matched. The 13 paper names matched the bibliography. Git ignored all 320 copies and both local guards. This check used only the promoted tree. The original source comparisons are recorded under preparation.
- At the transition, 366 local Markdown references resolved, including 14 heading fragments. Four linked to this then-untracked report. The counts precede the updated handoff. No external acquisition, recovery or companion files were read.
- The owner subsequently supplied discussion notes and authorized publication of the condensed context with this checkpoint. The private original stays local. [D30](../DECISIONS.md) records the scope. No installation, numerical replay, scientific correction or tag operation took place. Wait for explicit release of Stage 0B.3.

## Preparation history

Started clean on main at `3c2b868b7249adee5be9ae3354088187f3f53281`. The owner's seven-file audit commit descends from afac2d6, 2ec980e and the original `4f1dd082840e5a73119317810b4774724e581c28`. The original baseline-pre-consolidation tag is unchanged. The local main and origin/main matched the public main. A sandbox network failure required a read-only, unauthenticated ls-remote retry outside the network sandbox. Only main and the original tag were advertised by [origin](https://github.com/marcelchlupsa/DFXMproj2layer).

The local dev ref still existed at the exact main commit with its upstream gone. Verified ancestry, then retired only that local ref using the owner's approved git branch -d dev. No remote changes, new repository, integration replay, history rewrite, new tag, staging or commit. Git fsck passed. The checkpoint for review remains the same main HEAD with eleven modified files and this new report untracked. The owner requested that they remain uncommitted through transition review.

## Prepared filesystem

| Location under the owner's projects directory | State and purpose |
|---|---|
| `darfix/DFXMproj2layer` | Sole Git worktree, all 227 tracked files, new report, 320 private copies and two private ignore files. The directory, including .git, will move as one unit. |
| `DFXMproj2layer` | Intended final root, absent at preflight. Same volume, approximately 442 GiB available before copying. No parent rename. |
| `darfix` | Temporary recovery after promotion. Original experiments, scripts, variant reports, all 321 originally local-only files, local settings, tasks, .dfxm runtime and caches, and both virtual environments remain here. Recovery markers were added to the outer README, working agreement, bibliography pointer and roadmap. |
| `darfix/.dfxm/stage-0b2` | Private transition helper, inventories and backups. The verified checkout-3c2b868.zip contains the pre-change checkout and Git metadata, including the former local dev ref. The outer note snapshot captures the preparation state before recovery markers. Neither archive belongs in the public checkout. |
| `PolyProc2` | Checked its origin and package location read-only. [Updated references](../INTEROPERABILITY.md) point to the renamed repository while retaining the inspected commit and MATLAB namespace. No shared dependencies directory is needed for this move. |

### Copies and checks

Each copy used a new destination at the same relative path. No tracked path was replaced. The 320 files total 4,516,832,552 bytes. They comprise 277 smaller numerical products and tables, 25 large HDF5 intermediates, two survey galleries, 13 papers and three gradient report pages. The only omitted outer-only file is tf57/__pycache__/signal.cpython-311.pyc. Keep the installations and old tool caches in recovery because their paths depend on the former root. No experiments, environment repairs or external raw-data reads were performed.

SHA-256 matched the source stream against the reopened copy for every file. The 277-file set matched the [original digest](stage-0b1-products.md#checksums-before-any-migration) at both roots, `85527838a5a4b88377bc7037c24b3440480e46422fb27f8a147ecd23e6ca96a3`. The transition helper checks originals, checkout contents and the numerical digest again. File integrity alone does not establish reproducibility.

### Publication and documentation

- Strengthened .gitignore for papers, the three gradient report page renders, caches, experimental and private trees, local settings and credentials. Preserved the report PDF and all 92 published PNGs. Verified every transferred path and both local guards were ignored, and no tracked file matched exclusions.
- Ignored local .gitignore files in docs/literature and gradient_report also protect those paths if a historical root ignore file reappears. Keep these guards. Inspect git ls-files, ignored paths and the staged inventory before every publication. Avoid forced or broad staging. The [prior publication finding](stage-0b1.md#publication-safety) remains limited to the inspected material.
- Reviewed local Markdown paths and heading anchors against the earlier 473-reference inventory. Updated the changed roadmap anchor and the enclosing recovery log's links to published historical paths. All 480 current local links passed, including 366 in the checkout and 114 in the recovery roadmap. The count changes with added audit links and removed local cross-root links. Recheck after the editor transition. Local checks do not validate remote URLs.

## External transition gate

The private Promote.ps1 helper used a preparation manifest specific to the uncommitted checkout. Check mode covered the expected edits, backup, original products, tag, history, origin and exclusions. Promote mode added a single same-volume directory move and final verification. The owner observed the success message.

Never repeat the move into an existing target. Investigate any later discrepancy in place. VerifyFinal applies to the original transition state only. The published documentation changes invalidate the old checkout manifest for subsequent comparisons. Recovery access requires explicit authorization. No restoration over existing files or deletion is authorized.

The [environment work](../ROADMAP.md#0b--workspace-consolidation) remains separate. Keep the recovery workspace through Stage 0B.4 acceptance and a unique-file review. Its deletion requires a separate owner decision.
