# Stage 0B.3 · Environment restoration

**2026-12-17 · Work complete for owner review.** Started clean on main at 340b68a7ee4792879ffe0bf3549cbe3795500eb7. Before reconstruction the owner requested a historical marker. The local annotated tag `initial-promotion` points to that commit. The original tag remains at 4f1dd08. There was no publication. See [D31](../DECISIONS.md), [handoff](../HANDOFF.md) and [setup](../../SETUP.md).

## Restoration and evidence

The [earlier inventory](stage-0b1-environments.md) provided versions without original wheel hashes. The recovery copy, external acquisitions and PolyProc2 remained untouched. All installations, scratch data and tool configuration went under the promoted root.

1. Verified the uv 0.11.14 Windows x64 wheel against the SHA-256 in [dfxm.ps1](../../dfxm.ps1) before extracting only uv.exe. Used the launcher's workspace-local environment settings, copy mode, managed Python, no bin registration and no registry or PATH changes. Elevated access covered Git tag creation and networked tool provisioning, dependency resolution and installation.
2. Extracted both inventories into ignored `.dfxm/stage-0b3/*.in`, preserving the Darfix full extra. Used the local uv executable with `pip compile --python-version 3.11.15 --python-platform x86_64-pc-windows-msvc --only-binary :all: --generate-hashes --no-strip-extras`. Resolution provisioned CPython before the explicit install reported it already present. The managed build is 20260510. Its python.exe SHA-256 is `79da12a25593240a25a214c3de88bcec67c93d2641d8a9bfd1d329bfdf7a27b5`.
3. The first literal pin comparison flagged the resolver's silx full-no-qt extra. Comparing distribution names and versions confirmed silx 3.1.3 and no added distributions. uv also normalized an old wildcard version specifier. No package was patched. Created fresh environments with the managed executable and used `pip install --require-hashes --only-binary :all:` with the generated locks. The process used the project-local uv binary throughout.
4. Cross-checked selected wheel hashes in the local cache against the generated locks. The compact [Darfix](../../requirements-darfix-win-amd64-py311.txt) and [DARLING](../../requirements-darling-win-amd64-py311.txt) lists each specify one wheel digest per distribution. Offline dry runs against empty targets resolved 107 and 24 packages respectively. These hashes identify the rebuild artifacts. Historical wheel identity remains unknown.

## Runtime checks

Both isolated interpreters reported CPython 3.11.15. Metadata matched all 107 Darfix/Orange and 24 DARLING pins. Both disabled system packages. The managed 3.11 junction resolves to the project-local 3.11.15 directory. Both virtual environment launchers embed this checkout's path and have SHA-256 `740ca74e548ecebb9fa264c330b37839633326e8dce7f404bceb26c184ecc5bf`. Their hashes differ from the old launchers. The path change is expected, and binary equivalence has not been established.

The local integrity check verified all 26,905 hashed Darfix RECORD entries and 6,207 DARLING entries. Seven Darfix-environment entries used hexadecimal hashes, consistent with the previous audit. No old root string was found in 75 Darfix or 23 DARLING launcher and configuration files. Local RECORD consistency cannot establish upstream provenance.

All five VS Code tasks resolved to the current dfxm.ps1. Its offline Check action passed dependency checks, Darfix 7.1.1, Orange Canvas and entry-point imports, and DARLING 2.0.0 imports. Orange returned the expected version via the launcher. The DARLING interactive task started and exited. Offline Compatibility resolved 112 packages without installing a joint environment. No interactive GUI workflow was tested.

The ignored .vscode/settings.json specifies DARLING as the default, disables terminal autoactivation and points to .dfxm/vscode.env for local paths. Darfix uses its separate launcher. Editor session state was outside scope. A narrow Git search returned no matches (exit 1). A follow-up scan of 102 tracked scripts, tasks and requirements found no old workspace paths. Historical acquisition path strings confer no external access.

## Historical execution

Copied 59 files into the new ignored `.dfxm/stage-0b3/replay-v1/` tree. The input manifest `replay-inputs.sha256` in the parent directory has SHA-256 `1418bd6de5b8087edbfa794e5f736fcb81fe38cf873a703ec51b4f58dee985e6`. Used the explicit DARLING interpreter with `-I -B`, Agg and local caches. Only copies were used by the historical scripts.

- [verify_full.py](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/verify_full.py) with `--input` passed motor ordering, sparse matrix and split assertions. The five counts matched full/checks.json exactly. There were 48 complete layers, 63,360 frames, 685,708 retained entries before border masking, 1,443 common angular channels and 352 reserved channels.
- [tf57_results.py](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_results.py) read the copied moments_intermediate.h5. It reported a reference of 5.96603° and 1,490 edge exclusions among 14,300 valid bins. SHA-256 matched the preserved TF57_DARLING.h5, TF57_profile.csv, TF57_maps.png and TF57_sweep.png individually. The comparison required byte equality with zero tolerance. The original and copied inputs still matched all 59 hashes afterward. The [277-file digest](stage-0b1-products.md#checksums-before-any-migration) also matched.

## Completion and review

The wrap-up rechecked all four output hashes against their preserved counterparts, and all four still match. Stage 0B.3 is ready for owner review. This replay begins at cached moments and checks a subset of the historical workflow. Raw reconstruction, full independent [regressions](stage-0b1-products.md#checks-to-run-only-after-release), scientific validation and the separate scan 8.1 mosaicity figure remain outstanding. Preserve the replay tree. Use a fresh destination for future runs. Await owner review before Stage 0B.4. No recovery cleanup or post-consolidation tag.
