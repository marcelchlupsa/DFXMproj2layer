# Stage 3A · Apparent gradients from changing intensity

**2026-12-18 · S05 at P05.** All three synthetic cases have two fixed input centers. Changing only their relative integrated signal produces a smooth whole-profile centroid gradient. Selecting the dominant detected domain instead produces a jump. Retaining two domains reduces the error for the resolved pair, but the detected centers can still drift when their assigned angular cells change.

[Gradient and rank switches](../../results/synthetic/3a-v1/figures/gradient.png) · [Measured and synthetic angular maps](../../results/synthetic/3a-v1/figures/profiles.png) · [Run summary](../../results/synthetic/3a-v1/summary.json) · [Tie-aware results](../../results/synthetic/3a-v1/figures/switches.json) · [All detected domains](../../results/synthetic/3a-v1/domains.csv). These products stay local.

## What the projection replay checked

[P05 map and layer matches](../../results/synthetic/3a-v1/explanation-v3/p05_evidence.png) · [Three readings of the same blend](../../results/synthetic/3a-v1/explanation-v3/three_effects.png) · [Checks](../../results/synthetic/3a-v1/explanation-v3/checks.json)

All 15 domains were recovered from the retained projection itself. The D21 layer comparison across indices 24–36 is a separate test. Under the historical height rule, peak 8 is primary and 14 are secondary. Peaks 1, 3, 6, 10 and 14 have fewer than three cells. Of the 10 eligible peaks, the primary and eight secondaries have qualifying layer matches. Peak 9 remains unmatched. Support does not establish a unique layer of origin.

Peak 7 maps to layer 27 and peak 8 to 28. These furnish the resolved pair. Peak 12 maps to 32. Peak 13 maps to 30 under the strict criterion. The separate blend search also implicated layer 31. Its selected source center lies 0.2003° from peak 13, beyond the 0.15° match limit. The 30/31 synthetic case tests this hypothesis without assuming that the measured peak necessarily consists of those two sources.

The blend illustration uses one fixed pair for all three estimators. At 50% injected B, the domains receive 61% and 39% of the total signal. At 57.5% B the second domain carries 44.9%. At 60% B it carries 60.1% as three angular cells change labels. At 80% B all 29 positive cells fall in one domain. The rings show the conditional centers, and the crosses show the fixed inputs. A ring can move even when membership is unchanged because the relative intensity in each assigned cell can vary.

## Ground truth and results

Let A and B be nonnegative angular intensity arrays each normalized to unit discrete sum. Let their fixed centers be **a** and **b** in (φ, μ) degrees. The synthetic intensity at position x is

$$
I(x) = (1-w)A + wB,\qquad w=x/L,\qquad 0\leq x\leq L .
$$

Linearity of the first moment and fixed total intensity give

$$
\mathbf c(x)=\mathbf a+w(\mathbf b-\mathbf a),\qquad
\frac{d\mathbf c}{dx}=\frac{\mathbf b-\mathbf a}{L},\qquad
\frac{d\mathbf a}{dx}=\frac{d\mathbf b}{dx}=0 .
$$

The line length L = 20 µm and 0.5 µm step are illustrative. For another transition width multiply the reported gradients by 20 µm / L. The Euclidean distance in the measured motor plane is an angular diagnostic. Physical lattice curvature, GND density and a true spatial gradient at P05 cannot be inferred from it. The fraction w describes integrated signal, without a volume fraction interpretation.

| Fixed inputs A / B | Δφ, Δμ (°) | COM travel (°) | COM slope norm (mrad/µm) | Largest integral-winner switch (°) | Two detections at mixed sites |
|---|---:|---:|---:|---:|---:|
| Measured P05 domains 7 / 8 | +0.1492, −0.3186 | 0.3518 | 0.307 | 0.3518 | 39/39 |
| Layer sources 27 / 28 | +0.2695, −0.2587 | 0.3736 | 0.326 | 0.3736 | 39/39 |
| Layer sources 30 / 31 | +0.1237, −0.2428 | 0.2725 | 0.238 | 0.2336 | 28/39 |

- **Rank crossover.** For the first two cases, equal integrated signals at 50% give a tie. Compare the unique winners at 47.5% and 52.5%, separated by 1 µm. A strictly adjacent difference misses the jump when either site has a tie. The height winner changes between 42.5% and 45% B for layers 27/28. The two ranking rules select different domains even at the same underlying mixture.
- **Blending.** For layers 30/31 the largest switch occurs between 57.5% and 60% B over 0.5 µm. From 72.5% through 97.5% B only one domain is detected, despite positive contributions from both sources. At 80% B the single detected centroid follows the mixture. The first and last sites are pure and excluded from the denominator.
- **Center error.** When two domains are detected, order them along the known A–B direction. Maximum two-dimensional center errors for A and B are 0.0113° and 0.0044° for 27/28, versus 0.0394° and 0.0337° for 30/31. The lower figure panels show signed projections of these errors. This ordering uses the known endpoints. It is a diagnostic for this experiment, with no inferred subgrain links.
- **Known-template check.** Nonnegative least squares using the exact two input profiles recovered the B fractions within 3.4 × 10⁻¹⁶. This ideal control presupposes known shapes. It gives no real-data detection guarantee.

## Measurement and selection

Use the preserved [S05 processing](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_raw/run.py) for TF57 redo 8.1, 4 × 4 detector means, zero-based (125,100) in rows 98–102. The saved positive signal already incorporates two median subtractions and the historical 6σ cut. Replaying all 15 measured domains reproduces their assigned cells and intensities. Peak 7 integrates to 355.65625 counts versus 338.25 for peak 8. Peak 8 reaches 124.28125 counts versus 124.15625 for peak 7. The pair control omits the other 13 domains. The full retained measurement is stored separately.

For 7 and 8, choose the largest branch share among [D21 qualifying overlaps](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_hidden/README.md). For 13, reuse the historical candidate blend. Source IDs in A/B order are 37011340001 and 38013900002, then 40013890001 and 41013890001. These were selected to illustrate two regimes. The results describe this site and these templates only. The synthetic pair from 30/31 does not reproduce every contribution to measured domain 13.

Layer scans 1.1 have 33 × 40 native motor positions, compared with 41 × 40 for 8.1. Match the layer index to samz in the inventory. Preserve native centers, counts, samz and motor arrays. Use each selected source’s existing projection-grid contribution at P05, including the footprint and shared mask of 1,443 settings. Unit normalization cancels constant gains. Recompute the shape with linear μ interpolation within each layer row and linear interpolation between median φ rows. Native and projected centers differ slightly. Use projected centers as the synthetic truth. Layer ccmth = 5.9738364° and projection ccmth = 5.9732401° remain distinct. No fitted ccmth shift or new intensity cut was applied.

DARLING 2.0.0 local_max_label runs independently on each synthetic map with loop_outer_dims=False and no filter. Retain all positive domains, including one-cell domains, without the historical eligibility filter on synthetic sites. Compare domain conditional means ranked by discrete integral and by sampled maximum. Mark maximum ties within relative tolerance 10⁻¹². See [Henningsson et al.](../literature/Henningsson2026Riso.pdf), PDF pp. 6–7 for the domain-mean and integrated-intensity comparator. The synthetic sweep varies amplitude alone. Sampling, preprocessing and projection interpolation are already present in the templates.

## Checks and reproduction

[Commands](../../experiments/README.md#stage-3a). CPython 3.11.15, darling-pypi 2.0.0, NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0, Numba 0.68.1 and Matplotlib 3.11.2. The five private input hashes match the Stage 0B.4 manifest. All 15 original assignments matched exactly. Layer center errors were below 10⁻¹⁰ degrees. Normalized interpolation differences were at most 1.03 × 10⁻⁸ per cell against 10⁻⁷ tolerance. Synthetic COM error was at most 5.33 × 10⁻¹⁵ degrees against 10⁻¹¹. Independently checked all 123 COMs and 229 domain integrals within 10⁻¹². All 21 tests passed.

The local profiles.npz stores template, motor, label, position, mixture, detected-count and winner arrays. The summary records adjacent-site jumps, excluding steps touching a tie. Use figures/switches.json for the jumps across unique winners reported above. The figures subdirectory supersedes initial display drafts in the run root. No numerical products were overwritten. See D48–49. Stage 3B awaits release.
