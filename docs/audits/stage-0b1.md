# Stage 0B.1 · Workspace and repository audit

**2026-12-17 · Complete for owner review.** Promote the intact nested checkout to the intended sibling location after approval. Keep the outer workspace as a rollback copy of the experiments and environments. Separately back up the repository and its uncommitted changes before that move. No migration has started.

[Products, dependencies and checksums](stage-0b1-products.md) · [Environment versions and launchers](stage-0b1-environments.md) · [Roadmap](../ROADMAP.md)

## Which root owns what?

Paths use the owner's Windows profile variable to keep this report portable. All current DFXM writes belong under W. Future sibling paths are proposals only.

```text
%USERPROFILE%\projects\
  darfix\                           W, current VS Code workspace, no .git
    .dfxm\  .venv-darfix\  .venv-darling\
    docs\Literature\                13 local papers
    tf57*\  s05*\  ...              scripts, reports and private products
    DFXMproj2layer\                 R, sole DFXM Git root
      .git\  docs\  tf57*\  s05*\ ...
  PolyProc2\                        separate project
```

One DFXM worktree, no submodules or linked worktrees. The two extra .git entries under .dfxm/{cache,uv-cache}/sdists-v9 are zero-byte regular files. They contain no worktree pointer. Directory traversal skipped reparse points. Only the managed Python alias was encountered.

**Git evidence.** Fetch and push origin are `https://github.com/marcelchlupsa/DFXMproj2layer.git`. A direct public ls-remote query confirmed both branches and the tag. The network sandbox blocked the first attempt. The approved read-only retry used no credentials or fetch. No other advertised heads or tags. No local branch commits ahead of the advertised tips.

| Local and public ref | Commit |
|---|---|
| main, origin/main and baseline-pre-consolidation | `4f1dd082840e5a73119317810b4774724e581c28` |
| dev, origin/dev and current HEAD | `afac2d676865057c4d55e164bd3df4695d81c1dd` |

The intervening commit is 2ec980e. Main has 214 tracked paths. Dev has 224. Changes since the original checkpoint affect only Markdown and ignore rules. No post-consolidation tag exists.

**Start and finish on dev.** Initially four unstaged modifications in AGENTS.md, roadmap.md, docs/HANDOFF.md and docs/ROADMAP.md. No staged, untracked or ignored checkout files. The audit adds three untracked Markdown files in docs/audits (this report and both appendices) and updates status in the three already-modified tracking files. Preserve the earlier edits, including AGENTS.md. The outer roadmap is outside Git. No staging, commits, pushes or ref changes.

## Copy comparison at entry

Compared W excluding R, .dfxm and both environments with R excluding .git. SHA-256 compared each shared path and a second comparison normalized CRLF to LF. Counts refer to the working copies, including the four pre-existing edits.

| Comparison | Count | Authority and treatment |
|---|---:|---|
| Byte-identical | 93 | All 92 published PNGs and the strain report PDF. Keep R and verify W before retirement. |
| Line endings only | 101 | 95 Python scripts, s05_hidden/audit, glossary.md, dfxm.ps1, two requirements files and VS Code tasks. Prefer tracked bytes. |
| Other differences | 21 | Two Python defaults, 18 Markdown files and .gitignore, detailed below. |
| R only | 9 | SETUP.md and docs/{DATA_MODEL,DECISIONS,GLOSSARY,HANDOFF,INTEROPERABILITY,ROADMAP}.md plus docs/{audits,reports}/README.md. Keep R. |
| W only | 321 | 4,516,835,146 bytes. W is the sole source of these local products, literature, three extra page renders, two galleries and one bytecode cache. No extra Python source or standalone Markdown. |

- All 97 .py files and the extensionless audit have counterparts. W uses the owner's absolute acquisition tree at `ccm_survey/index_scans.py:3` and `tf57/bin_scan.py:4`. R uses data/CuAlMn_nov2025_remount relative to process working directory. Neither tree includes that raw acquisition folder. Keep R portable. Propose a validated, explicitly supplied input root for a later change. Local survey manifests also contain absolute paths. Saved paths confer no read authority.
- Keep R's README, bibliography, ignore rules and historical public reports. W's docs/LITERATURE.md is only a pointer. Reconcile W's machine restrictions, private evidence links and progress notes before retiring its AGENTS.md, roadmap.md, decisions.md or README.md. Preserve the local versions of all thirteen differing experiment documents. These are the READMEs under s05, s05_connect, s05_hidden, s05_review, tf57, tf57_links, tf57_peaks and tf57_slices plus tf57_match/{CHECKPOINT,full/FINDINGS,geometry/WORKFLOW,height_and_ccmth,METHODS}.md. Local links include private outputs. Keep a private crosswalk instead of overwriting published versions.
- The protected original inputs and results outrank filenames or timestamps as evidence of a run. Static similarity does not establish replay equivalence. See the [producer and consumer table](stage-0b1-products.md#producer-and-consumer-evidence) for divergent drafts and import-time side effects.

## Publication safety

**Finding requiring action before co-location.** Dev's rules ignored 318 of 321 W-only paths in a direct Git check. The exceptions are gradient_report/page_1.png, page_2.png and page_3.png. The initial Windows stdin test distorted path matching and was discarded. Rechecking native arguments also showed ordinary Markdown, PNG and Python files can be added from unprotected folders. Main and the original tag explicitly allow PDFs and lack the literature exclusion. An older checkout can therefore expose papers placed in the working tree. W's short ignore file alone leaves numerical products exposed.

**Published material.** The reachable three-commit history contains the approved derived figures, strain PDF, scripts, reports, portable tasks, requirements, bibliography and acquisition identifiers. No raw scan files, local papers, numerical caches, environments or private configuration were identified in the tracked inventory. A limited text and credential-pattern check found no apparent secret or private drive path. PNG text keys were Software only. The report metadata names the analysis. This review cannot certify every binary payload, visible label, hidden ref or past external upload. Ignore rules do not remove tracked files.

Keep private copies outside the checkout until a persistent checkout-local exclusion and reviewed repository rules protect them. Cover papers, generated pages, scratch trees, tools, private configuration and numerical outputs across branch switches. Test real paths with check-ignore --no-index and confirm with ls-files. Avoid broad staging and forced adds.

## Companion project

The owner confirmed PolyProc2 as the intended directory and repository name, superseding the former repository name in the draft layout. The authorized sibling contains .git/config pointing to marcelchlupsa/PolyProc2.git and the framework's MATLAB package at `polyproc2/+polyproc`. The package namespace remains polyproc. [Interoperability notes](../INTEROPERABILITY.md) retain the revision pinned at 74f3b71 with URLs updated to PolyProc2 in Stage 0B.2. No hardcoded PolyProc2 filesystem location surfaced in the project text scan. For future integration, use a caller-supplied PolyProc2 root or a session-only POLYPROC2_ROOT and verify the package and revision. No MATLAB path, companion files or remote settings changed.

## Proposed 0B.2 sequence · requires approval

1. **Freeze and protect.** Review all pre-existing and new edits. Obtain permission for a local checkpoint or verified backup of the entire checkout including Git metadata, unstaged and untracked work. Preserve W and the [product checksums](stage-0b1-products.md#checksums-before-any-migration). Approve a destination and rollback location, confirm sufficient space, verify owner and permissions, and check that the destination is absent. No parent-directory inspection occurred during this audit.
2. **Promote R intact.** With a new write boundary explicitly authorized, close VS Code and active processes and move the whole R directory once to `%USERPROFILE%\projects\DFXMproj2layer`. Open it as the workspace. Keep `projects\PolyProc2` separate. Reserve `projects\dependencies` for approved shared dependencies if needed. Do not initialize Git, transplant .git alone, copy W over R or rename W in place. Renaming W alone leaves the extra level and breaks absolute launchers. Moving products into R first would place private material under Git before protections and still require a second path change.
3. **Restore local controls.** Verify Git root, HEAD, history, tag, remotes, ownership, status and every preserved edit against the backup. Merge the workspace restrictions into the final working agreement, replace stale root references, protect private paths across branches and check the VS Code workspace. Obtain separate approval for changes to tracked policies and local Git exclusions.
4. **Restore inputs without overwrites.** After approval, copy only inventoried local inputs and outputs into missing relative paths where the legacy scripts need them. Keep the original W intact. Preserve the literature privately, preferably outside the checkout until exclusions are verified. Avoid junctions, caches that embed the old path and duplicate code. Validate size and content, private tracking status and old-versus-new links. Retain old setup and analysis copies for rollback.
5. **Rebuild and verify separately.** With installation and download permission, provision fresh local Python environments at the final path. Use the [installed inventory](stage-0b1-environments.md), compare versions, test both launchers and run the [proposed checks](stage-0b1-products.md#checks-to-run-only-after-release) in isolation. Require separate permission for access to each external dataset or experimental replay. If a check fails, stop switching consumers and use the preserved originals. Move back only after checking paths and protecting intervening edits.
6. **Review.** Require owner acceptance of the evidence before code consolidation, any cleanup, further tags or publication. No algorithm, calibration, conventional data layout or numerical product was changed in this audit.
