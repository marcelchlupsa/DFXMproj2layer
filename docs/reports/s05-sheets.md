# Stage 3B.3 · Sampling the synthetic slab · 2026-12-18

[Rays and boundary tilts](../../results/synthetic/3b3-v1/figures/geometry.png) · [Horizontal sections](../../results/synthetic/3b3-v1/figures/sections.png) · [A short chord between sheets](../../results/synthetic/3b3-v1/figures/sampling.png) · [Reproduction](../../experiments/README.md#synthetic-sheet-sampling)

Two different boundary tilts produce the same continuous and sheet-resolved signals on the central row. The neighboring rows distinguish them in this synthetic example. A second result concerns visibility. Shifting the sheet lattice by half a step removes every sample of one short chord even though the material and its continuous diffraction signal are unchanged.

## Geometry

The [3B.2 slab](s05-interface.md) spans −50 to +50 µm in centered distance t along a nominal outgoing ray. U runs across columns from −15 to +15 µm in 0.5 µm steps. The three object-plane row offsets v are −5, 0 and +5 µm. Let D measure incident-beam depth and H measure height normal to the horizontal sheets. With β = 18.01727°,

$$
D=t\cos\beta-v\sin\beta,\qquad H=t\sin\beta+v\cos\beta.
$$

The optical frame convention follows [Poulsen et al.](../literature/Poulsen2021JApplCryst.pdf), PDF pp. 3–4, Fig. 2 and the laboratory and imaging frames. The nominal angle, sheet width and axis choices are project assumptions. There is no PCT transform, experimental samz mapping or new scan input.

B occupies U ≥ aD + bH. At fixed D the boundary moves by b ΔH between sheets. On a ray the boundary is U = s t + c v with s = a cos β + b sin β and c = −a sin β + b cos β. Define d = 0.2 / cos β and h = 0.2 / sin β.

| Plane | a | b | s | Continuous B share at U = 0 for v = −5, 0, +5 µm |
|---|---:|---:|---:|---|
| Depth only | d | 0 | 0.2 | 48.4%, 50%, 51.6% |
| Height only | 0 | h | 0.2 | 65.4%, 50%, 34.6% |
| Combined | d/2 | h/2 | 0.2 | 56.9%, 50%, 43.1% |
| Mirrored height | 0 | −h | −0.2 | 34.6%, 50%, 65.4% |
| Parallel to ray | −d | h | 0 | 100%, 100%, 0% |
| Flat | 0 | 0 | 0 | 100%, 100%, 100% |

The table assumes equal integrated scattering per µm. Equality on the interface belongs to B. The first three cases have the same s, so at v = 0 they share the same 20 µm projected transition and the same intersections at every sheet offset. For the height tilt the boundary moves 3.23 µm per 5 µm step at fixed D. The parallel plane has the same motion in H, yet its D dependence cancels that motion along each outgoing ray. Each ray stays entirely on one side. The [section plot](../../results/synthetic/3b3-v1/figures/sections.png) places each dot at its sheet-center intersection. Its color represents integrated contributions through the finite beam. The background is known truth.

## Sheet signal and comparison

Per [D55](../DECISIONS.md), use a Gaussian intensity G of unit peak, 0.5 µm FWHM and σ = 0.21233 µm. Set G to zero outside ±4σ. This defines explicit unsampled intervals. At pitch p and phase q, sheet j has center Hⱼ = (j + q)p. Use q = 0, 1/8, …, 7/8. Include the illuminated portion of any sheet crossing a slab end. Keep a common lattice across rows.

For population k, integrate its indicator along the ray against each G. The continuous length is the corresponding integral with uniform illumination. A weighted approximation follows by quadrature over sheet centers,

$$
M_{jk}=\int_{-50}^{50}G(H(t)-H_j)\,1_k(t)\,dt,\qquad
\widehat L_k=\frac{p}{\int G(H)\,dH}\sum_j M_{jk}.
$$

The code integrates the truncated Gaussian analytically on each side of the crossing. No signal is interpolated into gaps. The pitch weight estimates the continuous integral from sparse samples. The result can exceed the true thickness because the estimate is unconstrained. Overlapping beams contribute to their own exposures. The gap calculation counts their physical union only once.

For any pair of fixed unit-sum angular profiles A, B, the sheet signal is Mⱼₐ A + r Mⱼᵦ B. Replacing M by true or estimated lengths gives the corresponding projections. Preserve the four 3B.2 pairs, common mask, φ–μ grid and r = 0.5, 1, 2. The plots use r = 1. No new threshold, noise, point spread, attenuation or peak selection is applied.

### A short chord

For the height tilt at U = −9 µm, v = 0, B spans the first 5 µm of the ray, only 1.55 µm in H. At 5 µm pitch the outcome depends on the grid origin.

| Quantity | Continuous | Center at H = 0 | Shift by 2.5 µm |
|---|---:|---:|---:|
| Sheets with nonzero signal | — | 7 | 6 |
| Sheets intersecting B | — | 1 | 0 |
| B length or weighted estimate (µm) | 5.00 | 15.94 | 0.00 |
| Total length or weighted estimate (µm) | 100.00 | 112.70 | 96.99 |
| Unsampled ray length outside ±4σ (µm) | 0 | 64.04 | 67.05 |

The missing B contribution is a sampling effect in a finite-support model. Without truncation a Gaussian has arbitrarily small tails. Visibility in experimental data also depends on the noise floor and acceptance. Counting positive sheets alone gives neither thickness nor a physical detection probability.

### Spacing check

Maximum absolute difference between a weighted and a continuous A or B length across both populations, six planes, eight offsets, three rows and 61 columns.

| Pitch (µm) | 10 | 5 | 2.5 | 1 | 0.5 | 0.25 | 0.125 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Maximum difference (µm) | 28.409 | 12.698 | 5.024 | 0.844 | 0.0287 | 0.0000230 | 0.00000711 |

## Evidence and stop

Local [summary](../../results/synthetic/3b3-v1/summary.json), [arrays](../../results/synthetic/3b3-v1/sheets.h5), [independent check](../../results/synthetic/3b3-v1/verification.json) and [figure hashes](../../results/synthetic/3b3-v1/figures/manifest.json) record the run. Parent and code hashes were checked against the local 3B.2 run. The stored angle grid, mask and templates matched exactly. Central-row continuous intensity matched the corresponding 3B.2 arrays exactly for every plane, ratio and pair (tolerance 10⁻¹¹). All center-row sheet coefficients agreed between the three positive-slope cases within 10⁻¹² µm. No parallel ray mixed A and B. The densest grid passed the 0.001 µm tolerance.

An independent check used 32-point Gauss–Legendre integration in H, splitting at the interface and clipping to the beam and sample. At 5 µm pitch and phases 0, 1/8, 1/2 and 7/8, the largest discrepancy over 59,292 coefficients was 1.62 × 10⁻¹⁴ µm (tolerance 10⁻¹⁰). All 31 tests passed. An initial test guessed a difference above 1 µm. Its actual value was 0.8611 µm. Replaced the guess with the analytic full-versus-half response at H = 0 in that fixture. The integrator was unchanged.

This is the 3B.3 stop. No domain detection or reconstruction error analysis from 3B.4, experimental inversion or PCT combination was attempted.
