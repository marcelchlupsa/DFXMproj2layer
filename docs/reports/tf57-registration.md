# TF57 registration and depth · 2026-12-18

[Open the workflow and ray diagram](tf57-registration-v1.png) · [Projection and layer fit](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/FINDINGS.md) · [PCT registration](pct-registration.md) · [Affine sensitivity](pct-contrast.md)

## Following an observation

1. **DFXM layers to TF57 8.1.** The historical fit aligns 48 layers in measured samz order. The projection and layers share 1,443 angular settings. Fit translation and motion with height using 1,091 settings and 36 layers. Sum the bilinearly deposited layer signals with spacing weights across all 48 layers. Test on 352 held-out settings. The fitted path has mean local angular cosine 0.700 versus 0.523 for nominal geometry. The fitted row slope magnitude exceeds nominal by 8.6%. Treat indices 0–15 separately because their correspondence is weak.
2. **PCT to the DFXM stack.** Independently fit the PCT crop to the resized layer Z-sum grid. Check the rigid and affine candidates against internal structure. The affine shear remains uncalibrated. A constant tomo3 z plane can cut several DFXM sheets.
3. **Projection to possible PCT sites.** At each measured height invert the first fit for a given detector pixel. Check spatial overlap and angular evidence for every candidate source. For a matched 4×4 layer bin convert each zero-based detector coordinate j to 4j + 1.5. Subtract 199 from the column and 549 from the row, then convert native crop centers to the one-based isotropic grid with (i + 0.5) new/old + 0.5. Use 501 → 501, 201 → 649 and 48 → 522 for column, row and section. Apply the inverse PCT fit in XYZ row-vector order, then add 349 to crop z for full tomo3. Preserve alternative matches and out-of-bounds flags.

The reverse direction starts at a PCT voxel, subtracts 349 from its one-based z, applies the forward PCT fit, converts to native section coordinates and projects to TF57. Keep fractional positions and section gaps. PCT supplies geometry. A voxel's diffraction signal and visibility require separate evidence.

## What the row constrains

In a nominal scattering plane let D increase along the incident beam, H along the sheet normal, and β = 2θ. Choose a positive object-plane coordinate v perpendicular to the outgoing ray. With parallel rays and a fixed origin,

$$
v=H\cos\beta-D\sin\beta.
$$

At fixed H the magnitude of the D separation between two rows is their object-plane separation divided by sin β. At 18.01727° and 1.83905 µm per 4×4 bin this is about 5.95 µm per row. Transform detector signs and offsets before using absolute coordinates. The [coordinate contract](../DATA_MODEL.md#coordinate-record) distinguishes projected pitch from section pitch. See [Poulsen et al.](../literature/Poulsen2021JApplCryst.pdf), PDF pp. 3–4, Fig. 2 and the laboratory and imaging frames.

Along one ray a continuous segment of length L spans height L |sin β|. For uniform spacing ΔH and an unknown uniformly distributed grid offset, its expected number of ideal sheet centers is L |sin β| / ΔH. A 5 µm step corresponds to about 16.2 µm along that ray. An incident-direction chord at constant H can remain within one sheet along its full length. Finite beam width, objective acceptance, thresholding, gaps, orientation evolution and repeated angular signatures all affect actual match counts.

## S05 review

Reclassifying the same 6σ domains by the full assigned sum changes 111 of 414 occupied S05 bins. Among eligible secondaries 1,157/1,343 pass the layer screen, compared with 1,168/1,354 using sampled height. At the 16 P05 saved pixels the corresponding counts are 14/30 and 17/38. The comparison retained all observations before ranking. No maximum ties occurred. See [the 1×1 report](s05-interface.md) for the original screen.

Within layers 24–36, row 100 has 364 eligible peaks. Grouping strict matches by projection ID and distinct layer gives 47 with no match, 212 with one, 103 with two and 2 with three. At P05 the strongest qualifying source for peak 7 is layer 27 at (110,147). The 2B image and wider 2C fits place that bin center at full tomo3 z indices 503.9 and 516.5 respectively. This 8.2 µm difference illustrates sensitivity to transform choice. A single qualifying layer does not establish unique origin.

These are read-only checks of the preserved bin4 assignments, S05 hidden projection and overlap tables, 3A single-pixel observation table and the two saved registration matrices. See [benchmark inputs](active-benchmarks.md) and [3A evidence](s05-mixture.md). No material labels or new calibrated transform were produced.

## Boundary orientation for review

The [3B.2 slab](s05-interface.md#3b1--geometry) uses a 100 µm ray coordinate and a transverse coordinate. Its nominal slope 0.2 produces a 20 µm mixed interval. It has no sheet axis. The purple symbol in the [peak illustration](../../results/synthetic/3b2-v1/figures/jump.png) marks one detected maximum in a mixture of two fixed inputs.

For a future test let U run across detector columns. A candidate boundary is U = U₀ + a(D − D₀) + b(H − H₀). Changing b moves the boundary between sheets at fixed D. Along a fixed outgoing ray the slope becomes a cos β + b sin β. When this vanishes, the ray runs parallel to the boundary even if b is nonzero. These controls separate motion between sections from mixing along a ray. No 3B.3 calculation has been performed.

The [figure source](../../experiments/render_tf57_registration.py) uses published project summaries and nominal geometry. It reads no experimental arrays. With the project cache settings, render to a fresh location using `./.venv-darling/Scripts/python.exe -I -B experiments/render_tf57_registration.py results/tf57-registration-preview.png`. The checked PNG used Python 3.11.15 and Matplotlib 3.11.2.
