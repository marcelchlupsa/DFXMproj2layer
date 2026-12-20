# 4C.4d · Does a cylindrical boundary help?

**Yes for some partitions, very little for β alone. No internal depth split was recovered.** The 6.25 µm case gains 20 percentage points of correctly assigned β with seven fewer seeds. Their distribution across disconnected bands matters more than their count. No reconstruction rule changed.

[Specimens](../../results/synthetic/4c4d-cylinder-v1/review-v2/specimens.png) · [peaks, seeds and sections](../../results/synthetic/4c4d-cylinder-v1/review-v2/recovery.png) · [comparison and individual rays](../../results/synthetic/4c4d-cylinder-v1/review-v2/diagnostics.png). Figures and tables are local. Sections at fixed detector v are inclined through the object.

## Paired result

Hybrid, inherited angles and empirical noise. Percentages use all sampled β except precision (assigned only). Access floods six-neighbor material support from accepted rays without angular restrictions. IoU is the mean one-to-one spatial score including zeros.

| Specimen and width (µm) | Pieces | Seeds | Access % | Assigned % | Precision % | Correct % | IoU | Pieces ≥ .50 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cube β |15|450|100|83.2|40.8|33.9|.109|0|
| Cylinder β |15|419|100|81.6|43.7|35.6|.167|0|
| Cube 10 |46|237|40.0|17.4|70.4|12.3|.059|4|
| Cylinder 10 |44|211|100|41.3|67.3|27.8|.136|4|
| Cube 6.25 |69|102|25.0|13.4|65.6|8.8|.037|4|
| Cylinder 6.25 |67|95|84.3|40.4|71.2|28.8|.140|12|
| Cube 3.125 |137|1|6.3|1.7|58.0|1.0|.004|1|
| Cylinder 3.125 |131|0|0|0|—|0|0|0|

The β-only cylinder had 748 short rays versus 784 in the cube. Of these 61 versus 97 lacked an eligible peak. The cylinder added 86 sidewall seeds, yet fewer total seeds. It seeded six true angular signatures versus four. Of 419 accepted observations, 94 had multiple contributors. All matched the largest integrated signature within .10°. Correct fractions within 5 µm of the surface and ≥15 µm inside were 36.4% and 35.8%. Success is not confined to a shell.

At 6.25 µm every cylinder seed was cap limited. Of 748 short rays, 29 contained no β and 85 more lacked an eligible peak. The cylinder changes cap intersections and which bands can seed. These paired comparisons cannot attribute a causal fraction to seed placement alone. Clean hybrid correctness was 28.63%, empirical population/direct/hybrid 28.78/28.77/28.77%. Empirical .12° and .40° challenges gave 28.62% and 18.11% hybrid. Even at 3.125 µm, 96.5% of sampled β had a compatible eligible observation. No seed survived there in the cylinder. The solitary empirical cube seed vanished in clean data.

The β-only cylinder has 5,274 sampled internal depth transitions. Hybrid assigned both neighbors at 4,051 and missed every split. In 86.5% of β rays a continuous interval crosses multiple parents. Only 33.5% of samples on these rays were correct. At 6.25 µm the corresponding rates are 55.3% and 24.0%. Across all 120 method rows there were zero localized changes and zero false splits. Localization error is undefined. A continuous interval carries the same reachable candidates along its length. Eligibility alone cannot resolve the order. Initialization fails first for fine plates, angular propagation and subdivision dominate elsewhere.

## Geometry and controls

Retain [3B.5](grain-cube.md) sites, bisectors and IDs. Clip the [4C.4b](phase-partitions.md) cube by D²+U² ≤ 2500 µm². At β = 18.01727° intersect ±√(2500−U²) with (±50 cos β−v)/sin β and every parent interval. H = (v+D sin β)/cos β, Δt = ΔD/cos β. Summed D agrees to 1e−8 µm. Matched U = −48…48 and v = −62…62 µm by 2, D = ±49.6875 µm at .625 pitch. Center samples have equal volume 2×2×.625/cos β µm³, so volume fractions on this lattice equal count fractions. Absolute per-ray β length errors reach .634 µm. The symmetric D-normal controls have exactly half α by inversion, verified by continuous ray sums. Two pieces in each partitioned cylinder miss all rays. Two cube 10 pieces intersect rays but miss depth centers.

| Parents | Cube each (µm³) | Cylinder estimate each | Retained |
|---|---:|---:|---:|
| G0 |13,500|13,500|100%|
| G1,2,4,5 |50,896|43,135|84.75%|
| G3,6 |50,896|50,896|100%|
| G7–14 |85,141|62,195|73.05%|

All 15 remain with ≥191 rays and ≥5,138 depth samples. Inner and outer 512-sided prisms bracket π×50²×100 = 785,398.16 µm³ within a relative span <4e−5. Independent .5 µm raster gives 785,700 µm³. All 50 contacts survive, with G7/8, 9/10, 11/12 and 13/14 retaining only 65.2% area. G0 volume and contact areas agree within 1e−7. See parents.csv and contacts.csv for bounds.

The last horizontal chord is still 28 µm. In edge.csv we vary center offset at fixed width and square footprint width at fixed position separately. Integrate cap overlap exactly along v and use 1,024 vs 4,096 midpoint nodes in arcsin(U/50), differing by ≤4.3e−6 µm. At U = 49.99, v = 0 the center path is 2.10 µm (isolated reference peak 3.68σ, below 6σ). Widths 2, 1 and .5 µm average 7.09, 5.10 and 3.71 µm. Exactly tangent, a 2 µm pixel is half illuminated with 6.99 µm mean path. These are flux controls, without simulated resolution-dependent noise or a new propagation run.

## Reproduction

Use the local DARLING environment and fresh siblings. Pilot before full execution. One 3,087 × 1,640 float64 stack occupies 40.5 MB, so run sequentially with sparse observations. Pilot took about 12 seconds, full matrix budget about one minute and under 1 GB working memory (estimate).

```powershell
$py = '.\.venv-darling\Scripts\python.exe'
$env:OPENBLAS_NUM_THREADS='1'
$env:NUMBA_NUM_THREADS='4'
$env:MPLBACKEND='Agg'
$dir = 'results/synthetic/4c4d-cylinder-v1'
& $py -I -B experiments/cylinder_challenge.py results/synthetic/4c4d-pilot-v1 --pilot
& $py -I -B experiments/cylinder_challenge.py $dir
& $py -I -B experiments/review_cylinder.py $dir "$dir/review-v2"
& $py -B -m unittest discover -s tests
```

95 tests passed. Verified 3B.5 geometry/row, 3C noise, 4C.4b beta-v1 and plates-v2 manifests, axes, noise indices and common reconstruction hashes. The early cube producer and partition module differ from plates-v2. Pilot empirical β replay recovered identical catalog angles, seeds and assignments. All archived assigned counts, ceilings, correct fractions, interfaces and mean IoU matched within 1e−12. Keep review-v2 (v1 stopped at manifest writing).

Use the original 41×40 φ–μ grid, normalized .34° FWHM Gaussian, mass agreement 1e−9, full acceptance, constant equal yield and no depth dependence. Calibrate once to 35σ for 20 µm of G0. Seed 4404 draws one standardized [3C](s05-blind.md) background per detector index including empty rays. One paired realization cannot estimate run-to-run uncertainty. Use unchanged 6σ DARLING, ≥3 interior cells, bottom quartile envelope, one sampled β run ≥2 bins and one linked eligible peak. The original observe function sees signal, grid and masks only. No hidden grain constraints.

study.json records versions, hashes and base. In study.h5 use only inputs/{case}/{step}/{noise} for cylinder replay. This links the axes, masks, sparse profiles and native labels. Cube observations stay in their archived challenge.h5 groups. Outside inputs, case groups preserve true pieces, continuous lengths, sampled truth, centers, assignments, reachable costs and diagnostics. scores.csv retains all methods. Unreached (−1) and competing (−2) sum to unassigned. Reached includes competition. Score per-ray neighboring sampled β faces, require two correct labels and a component change for distinction, match predicted changes one-to-one within .625/cos β µm of sampled faces, and count changes on unchanged faces as false. These are depth faces only. Spatial matching retains analytic misses at zero, with the historical 5% fragment and merge tests. distribution.csv covers occupied specimen rays, spatial.csv bins support by geometry and observability, and seeding.csv separates cap sides and unclipped rays with overlapping α interruption flags. No defaults adopted.
