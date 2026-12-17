# A2 and A3 checkpoint · 2026-12-16

Paused by request. No running jobs. The user released A2 and A3 only. A1 remains TF57 redo 8.1. This note supplements the original roadmap and decisions without changing existing files.

## Selection and geometry

Use this folder, **tf57_match**, for the 5 µm series. Ignore the earlier a2a3 trial (1 µm stack, wrong for this comparison). Both carry 10x folder names and an x2 optic entry. The user selected ffsel = −60 and samz for z. The relevant inventory is inventory.csv (local only) with 8.1 first, 48 complete 33 × 40 layers in increasing samz and an excluded partial terminal scan (342 images, 343 encoder readings). The reused suffixes continue the sequence. Median step 4.992 µm. Full stack centers range from −625.179 to −390.621 µm.

Use [metadata.py](metadata.py), [read_layers.py](read_layers.py), [projection.py](projection.py) and [align.py](align.py). Superseded drafts sources.py and extract.py are unused. Detector headers confirm 2048 native, 2 × 2 hardware binning, 1024 saved, pitch 6.5 µm. Magnification (abs(mainx) − obx) / obx = 14.13775, multiplied by 2. Layer pitch = 0.45976 µm per saved pixel and 1.48521 µm along the layer using obpitch as 2θ. Each analysis bin is 4 × 4 saved pixels. Confirm obpitch against the alignment before final use.

## Saved work

- All selected motor grids for complete scans in motors.npz. 1,443 of 1,640 TF57 channels in common using 0.001° endpoint tolerance, containing 98.36% of masked 8.1 signal. Strict support is 1,386 channels. Split by 5 × 5 angular tiles into 1,091 training and 352 held out.
- Six verified sparse arrays in layers for indices 0, 5, 10, 15, 20, 25. Each is 1320 × 65536. Training-only translation scores in correlation. The small subset favors decreasing detector row as samz increases, with inconsistent individual offsets. No transform accepted.
- A3 has no measured full-stack prediction yet. The older 61-layer scripts in a2a3 use different geometry and must not be used to evaluate this stack.

## Resume

AGENTS.md requires a fresh prompt naming the external remount directory. The existing inventory grants no access. Use the project-local DARLING interpreter and local cache environment. From project root run tf57_match/read_layers.py with the authorized directory argument. The reader skips the six saved arrays. Then run projection.py and align.py. Check any truncated outputs before resuming. No new raw reads are needed for the cached six.

Review rigid offsets and residual shifts versus samz, test registration of the 3D stack, compare the fixed-column and inclined-path predictions and evaluate angular and Z-sum errors on held-out data. Fit scale and registration on training channels only. Keep unsupported regions explicit. Save new outputs locally and link PNGs. Stop for discussion before B or C.
