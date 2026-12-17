# Stage 0B.4 · Regression and reproducibility review

**2026-12-17 · Verification passed for the preserved inputs.** The owner released this stage after [0B.3](stage-0b3.md). All eight historical checks passed on copies. The TF57 and S05 replays reproduced the numerical products listed below. Owner review is pending. See [D32](../DECISIONS.md) and the [handoff](../HANDOFF.md).

## Inputs and software

- Start and end on main at `340b68a7ee4792879ffe0bf3549cbe3795500eb7`. The local origin/main reference matched HEAD. The seven modified tracked files and three untracked files at entry were preserved. The Stage 0B.4 documentation is uncommitted. No local commit, publication or tag operation took place. The existing tags remain at their recorded targets.
- Used the project-local CPython 3.11.15 interpreters. Offline dependency checks and comparisons with the wheel lists passed for all 24 DARLING and 107 Darfix packages. Analysis used DARLING 2.0.0, NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0, Numba 0.68.1, Matplotlib 3.11.2 and Pillow 13.0.0. There were no downloads, package changes or elevated operations.
- Copied 392 files into ignored `.dfxm/stage-0b4/run-v1/checkout/` and verified each copy against the original before use. The private `fixture-inputs.sha256` manifest has SHA-256 `ded86720afe6478561a981e76d1795f8c4b3e9c62f145eff81335b28b36597c9`. The `numerical-originals.sha256` manifest covers 302 files and has SHA-256 `0305bcf777e5b3e38535f9ec52519dfc6cb7929d078e9e21bc750645e3bb881d`. The historical subset of 277 matched `85527838a5a4b88377bc7037c24b3440480e46422fb27f8a147ecd23e6ca96a3`. Rechecking both manifests after execution found every source file unchanged.
- Ran the scripts with the explicit DARLING interpreter and `-I -B -X utf8`, with Agg and workspace-local caches. Moved only copied results into reference folders inside the ignored run directory. Logs, the run drivers, manifests, original copies and fresh outputs remain there for review. No acquisition drive, recovery or PolyProc2 files were accessed.

## Read-back checks

| Entry point | Observed result |
|---|---|
| [TF57 full verifier](../../tf57_match/verify_full.py) | 48 layers, 63,360 frames, 685,708 retained samples before border masking, and 1,443 common angular settings including 352 reserved. All five input counts match. The output check also passed with 1,658,626 registered sparse entries and a volume relative L1 error of 1.6070723339982047e−7 against the existing 2e−5 limit. |
| [Catalog verifier](../../tf57_peaks/verify_catalog.py) | Exact motor and detector index mapping, masks and stable offsets. The 11 single, 65 DARLING and 29 mixture rows yield 105 unique IDs. Assigned signal closed within the existing 1e−9 count limit. The largest model closure error was 5.68e−14 counts. |
| [Link verifier](../../tf57_links/audit.py) | Exact sparse signal recovery for the analyzed pixels. All 9,016 detections and 123,255 candidates accounted for. There were 5,999 retained links and 4,356 unlinked peaks. Identity and graph assertions passed. |
| [Slice verifier](../../tf57_slices/verify.py) | 12,600 positions, 21,058 projection peaks and 59,802 layer peaks. Layer agreement passed at the existing absolute tolerance of 1e−4 and relative tolerance of 2e−5. Relative L1 errors for prediction and overlap were 5.571122418895271e−8 and 3.2248053392177405e−8. |
| [S05 intensity audit](../../s05/intensity_audit.py) and [strip verifier](../../s05_raw/verify.py) | Area-averaged retained signal was 2,723.381154, 3,480.932436 and 4,240.874554 counts/s at bin factors 1, 2 and 4 for the selected patch. The fixed processing control conserved its area-normalized sum across all three bin sizes. Reconstruction from stored per-layer angular and footprint matrices had zero absolute L1 residual at each bin size against the existing 1e−5 limit. |
| [S05 support audit](../../s05_hidden/audit) | Recomputed 1,740 eligible peaks and matched 1,168 of the 1,354 eligible secondaries, or 86.26%. The sampled height ranking, eligible mask and support flags were preserved. |
| [S05 connectivity verifier](../../s05_connect/verify.py) | The 37 candidates include 36 unique endpoint pairs. Eleven passed the strict path rule and three also passed both recorded shape checks. The 100 control rows were present. Adjacency, angular bounds, assignment conservation, physical path bounds and figure checks passed. |

The four regenerated JSON check reports matched their historical values exactly. The full verifier also passed on the regenerated registration, with the same report bytes. Pillow emitted a deprecation warning for the verifier's PNG pixel reader. The check and generated figures remained valid with the installed version.

## Product replays

| Replay | Result |
|---|---|
| [TF57 signal](../../tf57/signal.py), [moments](../../reconstruct_tf57.py) and [sweep report](../../tf57_results.py) | Starting from the 11 preserved binned HDF5 scans, regenerated all 11 sparse scans, the moments HDF5, the final TF57 HDF5, the profile CSV and two PNGs. All 16 are byte-identical. The independent sparse centroid comparison gave 0° maximum error against the existing 1e−4° limit. |
| [48-layer registration](../../tf57_match/evaluate_stack.py) and [volume](../../tf57_match/volume.py) | Refit with `--full` from the saved layer sparse data and motor grids with no pre-existing correlation maps in the replay folder. All 48 maps, the comparison HDF5, prediction NPZ and both offset CSVs matched byte for byte. So did the layer volume, layer table, coverage record and coverage PNG. Fourteen spatial or blurred cosine values in metrics.json differed by at most 5.56e−16, or five units in the last place. All other values matched exactly. The audit applied an absolute comparison limit of 1e−12 to those dimensionless metrics. This comparison limit changes no historical threshold. The held-out registered spatial, angular, local angular and joint cosine values were identical. |
| [S05 evidence](../../s05_hidden/evidence.py) and [path tests](../../s05_connect/test_paths.py) | Regenerated the five support and control CSVs from stored strip assignments. Regenerated the four path CSVs and components HDF5 from the saved graph volume. All ten products matched byte for byte. The regenerated peak and pair tables retained the same IDs, eligibility, support and selection flags. |

Across the producer replays, 82 of 83 compared files matched byte for byte. The registration metrics were the sole byte difference. The results reproduce the tested computations with the stated inputs and software. The evidence does not establish unique depth, physical continuity or a phase fraction.

## Review boundary

The TF57 replay starts with preserved 4×4-binned scans. Raw detector ingestion and independent optical calibration need their own checks. The catalog, link and slice products passed read-back checks. Their original extraction and fitting were outside this replay. S05 strip assignments and the graph volume were inputs. The 100 stored controls were checked for row count. The separately requested 8.1 Darfix mosaicity figure and interactive GUI workflow are still open.

Acceptance, any commit, publication and the proposed post-consolidation tag remain owner decisions. Recovery cleanup requires an authorized unique-file audit and separate deletion approval. No scientific methods, source files or environment settings changed.
