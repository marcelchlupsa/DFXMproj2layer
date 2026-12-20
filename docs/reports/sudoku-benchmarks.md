# Work Package B · Synthetic Sudoku benchmarks

[Detector and threshold comparison](../../results/synthetic/work-b-v3/review-v1/factorial.png) · [Intensity censoring](../../results/synthetic/work-b-v3/review-v1/censoring.png) · [Spherical and lamellar controls](../../results/synthetic/work-b-v3/review-v1/morphology.png) · [Internal boundary and depth ambiguity](../../results/synthetic/work-b-v3/review-v1/boundary.png)

## Results

### Detector sampling and threshold

Empirical-noise hybrid results. The ceiling is the fraction of sampled β with a compatible eligible observation. Coverage and correct percentages use all β as the denominator.

| Geometry | Bin | Cut | Maxima | Eligible | Seeds | Ceiling % | Coverage % | Correct % | Volume IoU |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| β cylinder | 4 | 6σ | 9,156 | 8,962 | 522 | 98.7 | 81.3 | 35.7 | .176 |
| β cylinder | 4 | 3σ | 15,928 | 9,460 | 500 | 99.3 | 79.9 | 34.9 | .173 |
| β cylinder | 1 | 6σ | 121,281 | 108,982 | 8,293 | 89.7 | 18.2 | 12.0 | .107 |
| β cylinder | 1 | 3σ | 357,334 | 136,519 | 8,553 | 97.2 | 23.1 | 13.4 | .112 |
| Full plates | 4 | 6σ | 8,535 | 8,241 | 116 | 97.2 | 46.5 | 31.3 | .224 |
| Full plates | 4 | 3σ | 15,685 | 8,953 | 180 | 98.8 | 47.7 | 31.6 | .222 |
| Full plates | 1 | 6σ | 82,599 | 54,544 | 0 | 57.2 | 0 | 0 | 0 |
| Full plates | 1 | 3σ | 361,388 | 113,858 | 327 | 89.9 | 28.0 | 21.9 | .181 |
| Inclined staggered | 4 | 6σ | 8,829 | 8,590 | 250 | 98.0 | 57.4 | 34.2 | .319 |
| Inclined staggered | 4 | 3σ | 15,766 | 9,203 | 287 | 99.0 | 57.0 | 33.5 | .313 |
| Inclined staggered | 1 | 6σ | 107,905 | 92,531 | 1,221 | 82.5 | 38.4 | 29.7 | .255 |
| Inclined staggered | 1 | 3σ | 357,091 | 128,696 | 3,170 | 95.6 | 54.6 | 34.4 | .278 |

At 1 × 1, lowering the cut substantially improved angular observability. The blank-grid control yielded **207,395 maxima and 94 eligible peaks at 3σ**, compared with **303 and zero at 6σ**. At 4 × 4 the counts were 6,312 and 8 maxima, with zero eligible peaks at both cuts. The 1 × 1 full-plate 3σ result had 83 seeded groups but only four dominant true signatures. Seed reliability was 96.0%, 6.1% had multiple true contributors, and none seeded in the clean run. A peak can therefore be near the correct angle while the initialization depends on noise. The β cylinder seeded 10 dominant signatures at native 3σ compared with six at coarse 6σ. Its mixed-seed share was 37.7% and 36.4%, respectively. The native footprint has better nominal spatial localization. These experiments showed no general improvement in uniquely placing seeds in depth.

For the inclined staggered geometry, native 3σ kept 99.5% seed reliability and 100% geometrical access. Compared with coarse 6σ its correct fraction changed only 0.24 points, while competition rose from 5.6% to 28.1% and reconstructed components merging true pieces rose from 10 to 197. Native 3σ median accepted profile cosine was .936, compared with .992 at coarse 6σ. The β-only cylinder had 76.6% competition at native 3σ. The same graph rules at both pitches have different physical neighborhood distances, and the fine grid increases the number of opportunities to link competing populations. Keep all alternatives in the scores and comparison.

### Integrated intensity

On common matches in empirical inclined staggered plates, median fractional bias was:

| Grid | 6σ discovery and integration | 3σ discovery and integration | 6σ discovery, unique lower support | 6σ discovery, signed aperture |
|---|---:|---:|---:|---:|
| 4 × 4 | −17.4% | −7.8% | −7.8% | −1.1% |
| 1 × 1 | −49.9% | −22.1% | −22.1% | +0.5% |

At 4 × 4 the 6σ median was −26.3% for isolated matches and −17.2% for multi-contributor matches. These groups have different path lengths and peak amplitudes. Among coarse chords below 5 µm the 6σ median was −72.6%, improving to −33.4% with lower integration. At ≥30 µm the analogous values were −9.8% and −4.4%. In the subset of closely spaced resolved coarse peaks below 0.4°, lower integration produced +8.4% median error, consistent with residual cross-contamination. See intensity.csv for amplitude and separation strata and review-v1/integration_by_contributors.csv for exact contributor counts. Signed aperture results use 368 coarse and 4,018 native matches and depend on aperture and angular separation. They should be used alongside the 10th–90th percentile spreads, never as a universal correction.

### Spherical versus lamellar morphology

Place 23 radius-10 µm spheres at 12.27% α and 93 radius-8 µm spheres at 25.40% α, with seeds 462510 and 462508. The matched tilted lamellae are 25.44% α. The jittered cubic grid places only disjoint spheres entirely inside the cylinder, with no parent identities in placement. Candidate sites crossing the sidewall or caps are rejected before drawing. The realized centers and radii are stored in scoring truth. Both physical β matrices stay connected on 1 and 0.5 µm lattices. Per-parent artifacts vary with grid pitch. At 0.5 µm each parent has one sampled connected component above 1 µm³. Small islands are unresolved by that check, so the sphere comparison uses parent-level spatial IoU. Two independent 1,048,576-point scrambled quadratures estimate each surviving parent volume and agree within 2%. Exact sphere volumes, quadrature fractions, raster totals and parent volumes remain in the manifest.

| Morphology, 4 × 4 at 6σ | Seeds | Geometric access | Coverage | Correct / all β | Volume IoU | Multi-population sampled intervals |
|---|---:|---:|---:|---:|---:|---:|
| β cylinder | 522 | 100% | 81.3% | 35.7% | .176 | 85.4% |
| 10 µm spheres | 522 | 100% | 79.7% | 36.2% | .184 | 61.4% |
| 8 µm spheres | 522 | 100% | 81.3% | 36.9% | .185 | 34.7% |
| Inclined staggered plates | 250 | 100% | 57.4% | 34.2% | .319 | 35.6% |

Spheres provided more seeds than the matched plates but the same number of dominant true signatures (six). With 8 µm spheres, the algorithm correctly reconnected **1,336 of 3,448** gaps that have the same true parent piece on both sides. It also made 1,352 joins between different true pieces across sampled gaps. The matched lamellae yielded 0 correctly connected paths among 1,560 pairs. Near α, coarse 6σ correctness was 35.9% for the matched spheres versus 32.4% for the lamellae. The relatively high lamellar IoU uses a different piece partition, so the score is sensitive to morphology as well as recovery. Neither geometry yielded a recovered internal depth interface.

### Two-population boundary and next solver

The two selected angular templates are separated by 1.947°. Use a 90 µm incident-depth slab and D = 1.65U (58.8° normal inclination magnitude) before clipping to the slab. It has 728 pure coarse rays on opposing sides and an approximately 54.5 µm wide angular overlap in U. Reversing both depth ordering and the boundary slope preserves lengths for both populations at every footprint. The clean and empirical observations and hybrid assignments matched exactly between the two orderings. At 4 × 4, 6σ empirical detection, the hybrid recovered 52.7% of all β correctly, with 47.2% competing and **zero internal depth splits**. The cropped weak-seed control preserves two resolvable peaks but has no pure rays. Native compatibility is 100%, with no accepted seeds and no recovered assignments.

On 712 common resolved pairs, mean absolute log ratio error fell from **.207 to .075** using 6σ discovery and a unique lower integration domain. The signed aperture reference was .018 on 30 sampled pairs. The wide spread at weak chords argues for retaining missing contributions and measurement uncertainty. Amounts alone cannot resolve the depth ordering in the mirrored case. These controls support starting 4C.4f.1 with coarse 6σ discovery, separately integrated resolved peaks, configurable directional support and a simple two-population length constraint. The β-only, full-plate, native inclined finite, inclined boundary and weak-seed cases are development inputs. Keep the coarse lower cut, matched spherical morphology and mirrored order reserved prospectively alongside the previous reserved suite. No new solver or production cut was adopted.

All 132 method scores contain zero predicted internal depth faces. The 115-test practical suite passed. On selected rays, 2 × 2 footprint quadrature differed from 8 × 8 by ≤0.028 µm per parent path. Averaging preserves coarse total path and angular signal integration agrees within 1e−4 µm-equivalent. The largest observed Python working set was about 6.1 GB during native comparison. One dense native stack occupies 438 MB in float32. Native scene runs took roughly 8–35 seconds per noise condition, and the final run with reuse took about 79 seconds. Its compressed HDF5 is 2.31 GB. Geometry precision and localization error are consequently undefined for these baselines. The tests exercise exact and displaced faces, additional false positives, missing predictions, fragmentation and angularly identical spatial joins.

## Paired sampling and noise

The main matrix pairs 4 × 4 and native 1 × 1 at both 6σ and 3σ on the β-only cylinder, full 6.25 µm D-normal plates and the inherited-angle inclined staggered plates. Retain clean and empirical-noise cases. The original [2 µm benchmark](cylinder.md), [finite and inclined panels](lamella.md) and earlier [partitioned cube](phase-partitions.md) are historical references with their original observations. The proposed suite appends to their frozen manifest.

Native saved pixels already include hardware binning. The [TF57 projection calibration](tf57-registration.md) gives object-plane pitches 0.459761869 and 1.839047476 µm, with 232 × 288 and 58 × 72 transverse × inclined-height samples over the same field. Native footprints average four exact subrays on a 2 × 2 midpoint quadrature. Coarse footprints average their 16 corresponding native means. The latter identity was checked against the summed path lengths. Masks and depth truth use cell centers and the original 0.625 µm incident-depth pitch. Phase and parent boundaries can cross the footprint even when the center-ray mask does not change.

The [signed noise cache](s05-blind.md) reproduces 6.926530, 3.711231 and 1.925639 counts for bins 1, 2 and 4. Use the same indexed 4 × 4 tile from the archived signed native strip and its independently background-subtracted bin-4 pixel. Draw entire angular traces with replacement from 320 tiles, retaining their empirical tails and correlations within a tile. The draw repeats between geometries and thresholds. It does not reproduce correlations between neighboring tiles or establish signal-dependent variance. Calibrate both grids in counts using the same yield equivalent to 35 coarse σ at the G0 maximum for a 20 µm β path. Full acceptance and equal yield remain in force, with no depth-dependent attenuation.

## Revised scores

Keep the historical unweighted, one-to-one spatial IoU. Compute the volume-weighted counterpart with physical cell measure and true piece volume weights. The angularly consistent match counts only correctly oriented intersections in the numerator, with the full spatial union retained. Analytic pieces absent on the grid receive zero. For spheres the parent-level denominator uses the measured surviving parent volumes, with the resolution limits of component counting noted below. Report coverage, correct and incorrect fractions of all β, unresolved, competing and conditional precision separately.

Depth faces are evaluated along each ray between adjacent sampled β cells. Compute exact-face and finite-tolerance matches, with tolerance 0.625/cos β µm measured along the outgoing ray. Use maximum-cardinality one-to-one matches, then minimize total physical distance. One matched prediction cannot be counted again as a false positive. Count geometrical recall independently of correct angular identity on both ordered sides. Precision and localization error are undefined when there are no predictions or matches respectively. False spatial joins also count reconstructed components materially overlapping more than one true piece under the historical 5% overlap criterion. The separate topology audit checks gap pairs for both a connected predicted label and a 3D path of correctly assigned samples within the true piece.

A seed's reliability is scored against the largest true integrated contribution at its footprint, with 0.10° angular tolerance. Track separately cases where that seed also contains other populations. Geometry and truth only enter after propagation. Keep native DARLING detection, optimistic short single-run tests, compatibility, population-first, direct and hybrid assignment unchanged. The archived cube replay reproduced angles to 1e−12 and returned identical seed flags and assignments. Across all scoring columns, report each metric independently.

## Intensity products

Store signed counts, angular coordinates, all-valid angular cell mask convention, sparse native domains, censoring thresholds, native integrals and a nominal per-profile uncertainty of σ√N under independent cells. The observed residual spread is measured separately. The nominal uncertainty omits covariance, peak-domain selection and background systematic errors.

Compare 6σ discovery and integration, 3σ discovery and integration, 6σ discovery with lower-threshold support, and signed sums in 0.45° apertures on every 23rd ray. Extension requires a unique pairing in both directions between the 6σ and 3σ domains. It abstains from intensity reassignment when the lower cut merges domains. The signed reference assigns aperture overlaps to the nearest eligible peak, leaving exact ties out. The four estimators are evaluated against known clean integrated yields on common matches; detection losses are separate. The signed reference can include neighbor tails and noise. It is not a truth-based decomposition. The data preserve both discovery cuts and the original signed values.

## Reproduction and replay

Use the project-local DARLING interpreter with single-threaded BLAS and a bounded Numba thread count. Use fresh ignored directories. The full command consumes the archived 3C, 3B.5 and 4C.4b/d/e manifests and their referenced products.

```powershell
$py = '.\.venv-darling\Scripts\python.exe'
$env:OPENBLAS_NUM_THREADS='1'
$env:NUMBA_NUM_THREADS='4'
$env:MPLBACKEND='Agg'
& $py -I -B experiments/sudoku_benchmarks.py results/synthetic/work-b-pilot-v1 --pilot
$run = 'results/synthetic/work-b-v3'
& $py -I -B experiments/sudoku_benchmarks.py $run
& $py -I -B experiments/review_sudoku_benchmarks.py $run "$run/review-v1"
& $py -B -m unittest discover -s tests
```

The factorial observations and assignments originated in v1 and were reused through the v2 intermediate using `--reuse-factorial results/synthetic/work-b-v2`. The reuse path checks coordinates, footprint lengths, center labels, sampled signed predictions and saved noise indices. The initial checks stopped on per-parent raster connectivity and volume agreement. The finer raster restored major paths within every parent, and independently scrambled volume quadrature avoids the centered rasters' exact bisector ties. Both raster results are preserved as diagnostics. No historical products were rewritten.

[New replay manifest](../../results/synthetic/work-b-v3/review-v1/suite.json) points to the original prospective suite and the new input-only paths. Each clean/empirical observation has signed data and peak groups under `inputs/{case}/{bin}x/{noise}`. The parent group supplies support, envelope and axes. Scorers use `truth` and `evaluation` separately. The manifest lists development cases and prospective reserves. The latter have baseline scores. Independent noise seed 462502 is reserved for later validation and has not been used.
