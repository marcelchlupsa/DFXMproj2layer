# S05 single-pixel replay and continuous projection · 2026-12-18

**Stopped at 3B.2.** The [3A 4×4 study](s05-mixture.md) used a single spatial average. This repeat uses all 16 saved detector pixels separately, then holds selected measured profiles fixed to isolate changes in their relative intensity. The 3B experiment replaces the prescribed mixing ramp with exact projected path lengths. No discrete illumination sheets were simulated.

[16 angular maps](../../results/synthetic/3b2-v1/figures/footprint.png) · [3A crossover](../../results/synthetic/3b2-v1/figures/crossover.png) · [Cell reassignment](../../results/synthetic/3b2-v1/figures/jump.png) · [3B slab](../../results/synthetic/3b2-v1/figures/slab.png) · [Peak catalog](../../results/synthetic/3a-1x1-v1/observations.csv) · [Projection data](../../results/synthetic/3b2-v1/projection.h5). Local products only.

## Angular support and spatial binning

TF57 redo 8.1, zero-based P05 (125,100) at 4×4, covers saved columns 500–503 and rows 400–403. A saved 1×1 pixel retains the acquisition's 2×2 hardware binning. At a fixed detector site the angular scan is 41 φ rows by 40 μ settings at roughly 0.1° increments. Each detected domain owns a set of nonzero angular cells. Its **support** is the size of that set on the native motor grid, before interpolating layer signals. One cell gives a sampled location but no resolved profile width. A weak tail, a narrow physical peak, a noise excursion or threshold clipping could give small support. A count alone cannot distinguish them.

The historical 6σ processing used a separate noise estimate for each resolution. The projection cut was 11.55 counts on 4×4 means and 41.56 on 1×1 values. Removing spatial averaging can reduce angular support. This is a comparison of the two preserved processing paths. Spatial resolution and noise selection both change.

| Local projection observations | One 4×4 bin | Sixteen 1×1 sites |
|---|---:|---:|
| All domains | 15 | 123 |
| One / two angular cells | 3 / 2 | 47 / 32 |
| Eligible | 10 | 44 |
| Strictly layer-supported | 9 | 20 |
| Supported secondaries / eligible secondaries | 8/9 | 17/38 |

The 123 observations include repeated signals in neighboring pixels. The denominators differ. The three-cell screen is a historical comparison rule, with no claim of statistical significance. D21 also excludes edge contacts and requires the projection maximum and positive signal in shared coverage. A qualifying native layer source needs at least three cells, no edge contact, projected signal, a center within 0.15°, a projected maximum in the measured domain, at least half its projected intensity captured and layer shares above 10% of both full and screened overlap. Failed or ineligible observations remain in the catalog. The supported layer 29 feature recurs at all 16 sites.

### Detection and ranking

The naive COM is the normalized first moment over all retained angular cells. The two-template experiment uses all cells of the synthetic mixture. A domain COM sums the same quantities only over that domain. DARLING 2.0.0 local_max_label climbs to local maxima and returns the domains. The installed properties/_peaks.py lines 270–285 and 1261 show the labeling and the 2D feature selection by descending sum intensity. PeakMap.sort can change the order. See also [Henningsson et al.](../literature/Henningsson2026Riso.pdf), PDF pp. 6–7. The S05 primary uses the highest sampled value. The 3A dominant-integral comparator selects the largest assigned sum. Prominence would require a reference level such as a separating saddle. Neither ranking here uses prominence. The two rules selected different domains at 8 of 16 measured sites.

## 3A repeat

| Fixed templates | Detector site | Gap (°) | Apparent COM slope over 20 µm (mrad/µm) | Two domains at mixed sites |
|---|---|---:|---:|---:|
| Local projection labels 2 and 3 | (503,401) | 0.3335 | 0.291 | 39/39 |
| Layers 27 and 28 | (503,401) | 0.3596 | 0.314 | 39/39 |
| Layers 30 and 31 | (500,403) | 0.2611 | 0.228 | 29/39 |

The native 1×1 signal and all 123 assignments replayed exactly from the processed bin1 cache. Retain the measured 8.1 motor grid and the 1,443 shared settings for projected layer shapes. Match analogues by center within 0.15° of the 4×4 reference. No site has both original 27 and 28 strict associations. At (503,401) projection labels 2 and 3 contain five and three cells. Only the first has a qualifying match to its target layer. The second has a positive nearby contribution from 28. For 30/31, eligible nearby source domains from both layers project to two sites. Choose the site maximizing the weaker mapped contribution. The projection feature near peak 13 at (500,403) has only two angular cells. The layer-profile experiment tests a hypothesis. It cannot establish a two-grain interpretation of the measured projection.

The 30/31 pair has four native cells per layer source. At 55% B the two detected domains contain 14 and 10 projected cells. At 57.5% B three cells move from A to B, giving 11 and 13. Keeping the old partition at the new weights would leave B with 40.07% assigned signal. Reassignment gives it 51.69%. With the old partition B's center changes by less than 2 × 10⁻¹⁵° and A's by 0.00324°. With the updated partition their changes from 55% are 0.03156° and 0.02997° respectively. The selected center jumps 0.24016° because the winner also changes. The selection jump and centroid shifts are distinct.

From 75% to 97.5% B only one maximum is detected at these sampled fractions. Two fixed populations are still present. This is a limit of the sampled local-maximum analysis. It does not locate a physical grain boundary or prove the components unrecoverable with prior information.

## 3B.1 · Geometry

Assume parallel rays through an ideal slab of thickness T = 100 µm with B at \(x \ge s(z-T/2)\), \(0\le z\le T\). Sample x from −15 to 15 µm every 0.5 µm. For \(s\ne0\), the overlap width is \(W=|s|T\) and the B chord fraction is \(f=\mathrm{clip}(1/2+x/W,0,1)\). For zero slope the boundary is a sharp step with B at x = 0. Tested slopes are 0, 0.1, 0.2, −0.2 and 0.3. Opposite signs give the same projection for this uniform model. Depth order remains ambiguous. These coordinates have no fitted mapping to experimental samz.

## 3B.2 · Forward projection

For unit-sum sampled profiles A and B and relative scattering per unit length r, retain the complete angular array

$$
I(x)=T[(1-f)A+rfB],\qquad
w_B=\frac{rf}{1-f+rf}.
$$

The geometric midpoint is x = 0. The equal-signal point moves to \(W[1/(1+r)-1/2]\). Intensities are relative, with no attenuation, noise addition, further thresholding, point spread or angular drift. At nominal slope 0.2 the 39 interior rays contain both inputs. Count two distinct DARLING domains as resolved for this diagnostic. These synthetic counts include all positive domains without the D21 eligibility cut.

| Profile pair | Gap (°) | r = 0.5 | r = 1 | r = 2 |
|---|---:|---:|---:|---:|
| Wide, 29/27 at (503,401) | 0.9823 | 39 | 39 | 39 |
| Close, 30/31 | 0.2611 | 33 | 29 | 22 |
| Same 30/31 shapes, B shifted seven μ cells lower | 0.9413 | 39 | 39 | 39 |
| 3A reference, 27/28 | 0.3596 | 39 | 39 | 39 |

The wide inputs each have strict projection support at the selected site. The shifted control preserves every positive cell value, with zero padding and no wrapping. Motor-grid irregularity means the physical shift is approximate. The compact pair shares three positive cells. Neither wide control shares a positive cell. This result depends on separation, shape, angular sampling and weight ratio. It is not a universal angular resolution cutoff.

| r | Equal-signal x (µm) | Close-pair largest integral switch bracket (µm) |
|---:|---:|---:|
| 0.5 | +3.33 | +4.5 to +5.0 |
| 1 | 0 | +1.0 to +1.5 |
| 2 | −3.33 | −2.5 to −2.0 |

## Checks and local evidence

See [reproduction](../../experiments/README.md#single-pixel-replay-and-continuous-projection). The original 4×4 numerical arrays were reused. Input hashes match the historical manifest. Linked products include 1×1 source IDs, masks, native motor grids, exposures via the input inventory, domain assignments, profile arrays, parent and code digests. The files use the same Python 3.11.15, NumPy 2.4.6, h5py 3.16.0, SciPy 1.17.1, DARLING 2.0.0 and Matplotlib 3.11.2 as 3A.

All 26 tests passed. Independent layer interpolation differed by at most 9.75 × 10⁻⁹ per normalized cell (tolerance 10⁻⁷). COM error was below 6 × 10⁻¹⁵° (tolerance 10⁻¹¹). Across five geometries, three ratios and four pairs, numerical ray integration agreed within 1.5 × 10⁻¹⁴ µm. Total intensities matched within 10⁻¹⁰ and mirrored projections within 10⁻¹¹. A separate pseudoinverse check using the known profiles recovered the two intensity coefficients within 8.6 × 10⁻¹⁴. At equal scattering the nominal slab reproduced both 1×1 layer sweeps within 10⁻¹² after normalization and all their labels exactly.

The local 3B HDF5 stores profiles, chords, total and angular intensity, fractions and COM for all geometries. Labels and rankings are saved for the nominal geometry. Earlier 4×4 products remain intact. Stop here before 3B.3.
