# Stage 3B.5 · Synthetic polycrystal tests · 2026-12-19

[Construction and section](../../results/synthetic/3b5-v1/figures/construction.png) · [Angular profiles and row counts](../../results/synthetic/3b5-v1/row.png) · [Slab review](../../results/synthetic/3b5-v1/figures/review.png) · [Reproduction](../../experiments/README.md#synthetic-polycrystal-tests)

**Five grains contribute to a single ray, but the sampled signal contains four maxima.** In the separate two-grain control, shifting the sheets alone can remove a contribution before peak detection. The distinction matters when comparing measured peak counts to the number of grains along a ray.

## From a first shell to a cube

Place grain 0 at the origin. For a body-centered cubic seed lattice of pitch 30 µm, the first shell consists of six axial sites at distance 30 µm and eight sites with coordinates (±15, ±15, ±15) µm. Start with a regular truncated octahedron at each site. Each has six square faces, eight hexagonal faces, 24 vertices and volume 13,500 µm³. This seed arrangement defines synthetic grain geometry independently of the crystal lattice.

For the outward extension keep the half-spaces closer to each seed than to any of the other 14. Clip to ±50 µm on each axis. Continuing shared planes this way assigns the outer space once and retains each starting solid. The center stays intact. The six axial grains finish with six faces each and the eight diagonal grains with ten each. All 50 contacting pairs survive. Their interface areas can change. The total volume is 1,000,000 µm³. The chosen side length, lattice pitch and 0.5 µm label spacing are modeling assumptions.

The section uses incident depth D, transverse coordinate U and height H. At fixed U, D = t cos β − v sin β and H = t sin β + v cos β, as in the [sheet study](s05-sheets.md) and its frame reference [Poulsen et al.](../literature/Poulsen2021JApplCryst.pdf), PDF pp. 3–4. Use nominal β = 18.01727°. At v = 0 the cube spans 100 µm in D and 105.16 µm along t. The slab control spans 100 µm along t. Dots in the cube section show sheet-center crossings for context. The cube angular projection integrates the continuous chords.

## The ray at U = 8 µm and v = 0

| Grain in ray order | Length (µm) | φ (°) | μ (°) | Result at the component maximum |
|---|---:|---:|---:|---|
| 4 | 28.42 | 3.50 | 10.9500 | Separate |
| 9 | 12.65 | 3.50 | 12.9111 | Shares a domain with 0 |
| 0 | 23.01 | 3.50 | 12.6500 | Shares a domain with 9 |
| 14 | 12.65 | 3.50 | 13.6500 | Separate |
| 1 | 28.42 | 3.50 | 11.9323 | Separate |

Each of the [15 fixed angular centers](../../experiments/orient_grain_cube.py) has an isotropic Gaussian profile with illustrative FWHM 0.34° normalized to unit sum on the saved 41 × 40 φ–μ grid. Multiply each profile by its exact chord length and sum. This assumes equal integrated scattering per µm, full objective acceptance and no added noise or threshold. The angles are two synthetic motor coordinates. They do not specify a full crystallographic orientation.

DARLING 2.0.0 local_max_label operated on the two-dimensional maps for 199 columns at 0.5 µm intervals. The displayed profiles sum over φ for readability. See [Henningsson et al.](../literature/Henningsson2026Riso.pdf), PDF pp. 6–7, for the method. Keep all domains. The isolated G4/G1 pair has two maxima at 0.9823° input separation. G0/G9 has one at 0.2611°. These distances came from [3B.2](s05-interface.md). The Gaussian shapes differ from its measured templates. Width, sampling and relative weight all affect resolution. No universal cutoff or new grain identity follows.

## Two-grain control

For the [3B.3 slab](s05-sheets.md) use v = 0, equal yield, 0.5 µm Gaussian sheet FWHM with ±4σ support and the original close-pair profiles. At U = −9 µm and projected boundary slope s = 0.2, B occupies 5 µm along t. At pitch 5 µm, the weighted estimate is 15.94 µm with a sheet at H = 0 and zero after a 2.5 µm shift.

Normalize B by the sampled total on each ray. Average the absolute difference from the continuous B fraction over all 61 columns. The heatmap plots this error against arctan(s) in the t–U plane and the offset within one pitch. The convergence curve takes the largest such mean over seven slopes and eight offsets per pitch.

| Pitch (µm) | 10 | 5 | 2.5 | 1 | 0.5 | 0.25 | 0.125 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Worst mean absolute error (percentage points) | 12.26 | 4.66 | 1.71 | 0.406 | 0.0142 | 9.33 × 10⁻⁶ | 2.39 × 10⁻⁶ |

## Checks and limits

- All 47 tests passed. The first test fixture used a 10 µm raster with no exact tie. The revised 5 µm fixture includes a known tie. The production grid stayed unchanged.
- Independent nearest-site queries matched all 8 million voxel labels. Direct matrix multiplication reproduced the saved angular row within 10⁻¹². An independent eight-neighbor maximum check gave 2, 1 and 4 for the two isolated pairs and the full example. The initial strict label check found one unlabeled tail cell at U = 49.5 µm. Its 2.59 × 10⁻¹⁰⁵ intensity remains in the data and falls below the recorded 10⁻¹² total tolerance.
- The sharp step gave zero error within 10⁻¹³. Mirroring the slope and reversing the offset modulo one pitch preserved errors within 10⁻¹². The normalized 3A ramp agreed within 5.56 × 10⁻¹⁷ per cell. Replaying the three shared slope cases matched saved sheet lengths exactly. Worst dense mean error was 2.39 × 10⁻⁸ as a fraction, below 10⁻⁶.
- CPython 3.11.15, NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0 and Matplotlib 3.11.2. See local geometry.json, row.json, slab.json and figures/verification.json for provenance and hashes. Figures, numerical products and private papers remain local.

Stop before 3C. No mixed-peak decomposition, GND correction, experimental inversion or PCT integration was attempted.
