# 0B.1 evidence · local products and dependency checks

2026-12-17 · [Audit and recommendation](stage-0b1.md). W is the enclosing darfix workspace. R is the nested checkout. The counts are from the start of the audit. Sizes are logical bytes divided by 1,048,576. No external acquisition tree was opened.

## Product inventory

The first three numeric columns cover only paths in W absent from R, excluding tool trees. The last column counts **all** W PNGs, including published copies. Directories appear in alphabetical order.

| W directory | Only in W | MiB | File counts by extension | PNGs in W |
|---|---:|---:|---|---:|
| `a2a3/` | 5 | 2.41 | 1 npy, 2 csv, 2 npz | 2 |
| `ccm_survey/` | 57 | 415.62 | 52 npz, 2 html, 2 json, 1 csv | 15 |
| `docs/` | 13 | 54.88 | 13 pdf | 0 |
| `gradient_report/` | 3 | 0.80 | 3 png | 3 |
| `midlayer/` | 1 | 1.15 | 1 h5 | 2 |
| `s05/` | 17 | 1011.36 | 13 h5, 4 csv | 5 |
| `s05_connect/` | 8 | 5.39 | 6 csv, 2 h5 | 2 |
| `s05_hidden/` | 8 | 4.95 | 8 csv | 5 |
| `s05_raw/` | 12 | 434.01 | 7 h5, 5 csv | 2 |
| `s05_review/` | 8 | 0.41 | 8 csv | 4 |
| `tf57/` | 28 | 2266.64 | 14 h5, 2 csv, 11 npz, 1 pyc | 6 |
| `tf57_links/` | 14 | 9.72 | 4 h5, 5 json, 5 csv | 4 |
| `tf57_match/` | 124 | 76.09 | 48 npy, 7 json, 5 h5, 53 npz, 11 csv | 16 |
| `tf57_peaks/` | 11 | 4.56 | 3 h5, 1 json, 6 csv, 1 npz | 5 |
| `tf57_slices/` | 12 | 19.59 | 8 csv, 1 json, 3 h5 | 24 |

Across these directories, 52 HDF5 files occupy 3,736.55 MiB, 119 NPZ archives 434.32 MiB and 49 NPY arrays 59.42 MiB. NPZ includes both ordinary and sparse arrays. No MAT file was found in the project copies outside tools. The 13 literature PDFs are local. Of 95 PNGs, 92 are already published. Preserve the three gradient report page renders privately. Do not infer that a cache is expendable from its extension.

## Checksums before any migration

SHA-256 covered 277 outer-only H5, NPY, NPZ, CSV and JSON files. Excluded the 11 dense TF57 scan H5 files and 14 raw strip H5 files to limit I/O. This comparison can detect a future byte change, without asserting scientific correctness. For a repeatable set digest, sort the original case-sensitive W-relative paths by Unicode code point, using forward slashes. For each, concatenate lowercase SHA-256 hex, two spaces, path and LF. Hash the complete UTF-8 stream. Set digest `85527838a5a4b88377bc7037c24b3440480e46422fb27f8a147ecd23e6ca96a3`. Use the original inventory before adding new outputs.

| W path | SHA-256 |
|---|---|
| `tf57/TF57_DARLING.h5` | `b71ad90beff15d5635b5ffe7bdd3d513f74f47da519487aed71a106e896b1c0b` |
| `tf57_match/full/layer_volume.h5` | `69c4efb935153ff27fe4c336a43c0d54190224c16c93cde319a8952766f4eae6` |
| `tf57_peaks/catalog.h5` | `9e9b48aa47389ec8d8efb6a2ee7a0023b142c918ea256cb170eed32cc2bcbae0` |
| `s05_raw/bin4.h5` | `25898ab4002b95bac495fbcc49ce43d866368de8fddf988bc3dd2068f606c349` |
| `s05_connect/volume.h5` | `81d1c99a3e8adbab1ddf7301692517b6ce95d5874a4a8bfa0dfa5b157a1b62f5` |
| `s05_connect/components.h5` | `25749dcded91b8e58fdf3e64a42187f962784e570bde6b2d63bf3cdf722e593c` |
| `tf57_match/inventory.csv` | `fe2d52f1b75d2fc19bf32e83b299954f012906f2ca75487683b4da2dbcda31fc` |
| `tf57_links/associations.h5` | `b63f0f9a23460f7441062d05b6a391791adcdbeea033eff71e7b85c3d6db33f8` |
| `tf57_slices/support.h5` | `39542aba870ae7a4e42ff7f3d530d19969b93151c8afd6bf446e54c7bd1e7210` |

### Size checks for large intermediates

- `tf57/scan01.h5` through `scan11.h5` each have 215,044,992 bytes. Keep the matching eleven sparse NPZ files.
- `s05/raw-1.h5` has 67,183,008 bytes. `s05/raw26.h5` through `raw34.h5` and `s05_raw/raw24.h5`, `raw25.h5`, `raw35.h5`, `raw36.h5` each have 108,141,728 bytes. The two directories jointly supply the 13-layer run. Verify all 25 large files byte-for-byte during an authorized copy.

## Producer and consumer evidence

Line references use the Stage 0A checkout. Both code trees agree on the calls below. These are static dependencies. No historical driver was executed.

| Chain | Call sites and preservation rule |
|---|---|
| Raw inputs → survey → midlayer | `ccm_survey/index_scans.py:3` selects the master tree. Keep index.json, selected.json, survey.csv and both galleries. Cached path strings may resolve to the acquisition drive. `verify_survey.py:13,37` opens source files and creates a CSV. `midlayer/render.py:13–19,43` consumes the series sum and individual NPZ planes and creates midlayer.h5. |
| TF57 → strain report | `tf57/bin_scan.py:4–9` → `tf57/signal.py:5–12` → `reconstruct_tf57.py:7–21`. Its default maps.h5 differs from the moments_intermediate.h5 read by `tf57_results.py:8`. The [reproduction notes](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57/README.md) pass --output moments_intermediate.h5. The temporary median reference precedes the final weighted histogram mode in tf57_results.py:16. `tf57_diagnostics.py:6,22` creates a separate row diagnostic. `gradient_report/analysis.py:14–15,145–146` needs the project working directory, TF57_DARLING.h5 and midlayer.h5. Preserve its existing PDF. |
| Layer selection → full prediction | [Checkpoint](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/CHECKPOINT.md) selects metadata.py and read_layers.py. `tf57_match/metadata.py:20–37` reads the survey index and reconstructs master paths from a supplied root. `read_layers.py:7–8,27` consumes inventory.csv and checks 33 detector files. Keep motors.npz, layers/L00–L47.npz, correlation/00–47.npy, geometry/projection.h5 and distinct pilot, six_layers and full directories. `projection.py:12–15,70–94` also requires TF57 scan08 H5 and NPZ. |
| Layer variants | `sources.py:30` counts encoder values while `metadata.py:30` counts detector frames. The final record has 343 encoders and 342 frames. `extract.py:27` expects 41 files while all 48 complete layer rows have 33. Retain these historical alternatives. `evaluate.py:73` defaults to pilot and lacks the json import used in evaluate_stack.py. `evaluate_stack.py:73` defaults to six_layers. Both target full with --full. Their shared writes need isolation. Keep the earlier a2a3 1 µm trial separate from the accepted 5 µm stack. |
| Peak catalog → links | `tf57_peaks/panel.py:23–44` checks scan08 and TF57_DARLING.h5. Preserve panel.h5, controls.h5, catalog.h5 and predictive.npz. `tf57_links/extract.py:20–30` reads the catalog and sparse scan. Keep native.h5, associations.h5, screened.h5 and controls.h5 with their tables. |
| Full prediction → slices → S05 | `tf57_slices/slices.py:9–11,27,64–86` imports projection and evaluate_stack and uses full/row_profile.csv, comparison.h5, layer_volume.h5 and TF57_predicted.npz. Retain slices.h5, peaks.h5 and support.h5. `s05/compare.py:4–15` imports the slice code. `s05_raw/run.py:4–16` imports compare and reads strips from both directories. Each has a separate bin1, bin2 and bin4 H5. Preserve their relative paths. |
| S05 → continuity | `s05_hidden/evidence.py:4` dynamically executes the extensionless Python file `audit`, which binds s05_raw/bin4.h5 at line 8. `s05_review/counts.py:4–9` imports below and peak routines. `stages.py:43` reopens the raw workflow. `s05_connect/build.py:4–7,34–35` uses that chain and full layer profiles. Preserve anchors, pairs, routes, steps, settings and controls with volume.h5 and components.h5. |

## Checks to run only after release

1. Use a new isolated working tree of inputs and empty output destinations. Keep the preserved originals read-only. Many modules load data at import. Generic test discovery could run plot or analysis code. Inspect file creation and cache behavior first.
2. Test `tf57_match/verify_full.py --input` for motor grids, canonical sparse matrices and the train/test split. The full mode writes full/checks.json. Match the existing checks record of 48 complete layers, 63,360 frames, 1,443 common and 352 reserved angular channels. Inspect --check branches individually. For example, volume.py selects the six-layer case in check mode.
3. Run `tf57_peaks/verify_catalog.py`, `tf57_links/audit.py` and `tf57_slices/verify.py` only with isolated destinations for checks.json. Compare offsets, IDs, mask and intensity conservation, assignment sums and layer reconstruction. Reuse recorded tolerances, including atol 1e−4 and rtol 2e−5 for the layer volume comparison at slices verifier line 26.
4. Review `s05/intensity_audit.py`, `s05_raw/verify.py` and `s05_connect/verify.py` for bin-area accounting, assignment conservation, adjacency, path bounds and the 100 control rows. The raw verifier can create detail.png if absent. Compare with the [historical evidence](../reports/README.md), including 1,168 of 1,354 eligible secondaries and 11 strict paths among 37 blend candidates. Compare masks and denominators as well as totals.
5. Record missing prerequisites, differences and the exact interpreter in a new verification record. Only a separately authorized rerun can test a raw-data dependency. Absence of a reference product is an unverified comparison.
