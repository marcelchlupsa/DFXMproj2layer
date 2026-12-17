# Why the narrower section looks weak in TF57 8.1

[Compare 8.1, 5.1 and the full sweep](../tf57/row_sweep.png) · [Dictionary](../glossary.md) · [Earlier gradient analysis, pp. 1–3](../gradient_report/CuAlMn_strain_gradient.pdf)

## A fixed energy samples different parts of the local response

Consider two 16-row bands of the projection, one in the broader region and one in the narrower region. The comparison divides each band’s signal by its number of valid detector bins. This removes the simple effect of having fewer bright pixels across the image. The thickness along the beam is still unknown.

| Detector rows | Valid bins | Mean at 8.1 | Mean at 5.1 | Mean summed over 11 scans | Fraction at 8.1 | Strongest scan |
|---|---:|---:|---:|---:|---:|---|
| 80–95 | 1,480 | 1,484 | 1,204 | 7,680 | 19.32% | 7.1 |
| 160–175 | 1,209 | 84 | 2,770 | 9,823 | 0.85% | 5.1 |

The narrower band is about **18 times dimmer at 8.1**. At 5.1 it is **2.3 times brighter**. Across all 11 settings it retains about **28% more counts per valid bin**. This reversal is evidence of strong energy selection. A simple loss of the same fraction of intensity at every energy would leave the fraction at 8.1 unchanged.

The terminal regions deserve separate treatment. For example, the all-setting sum averages 3,648 counts per valid bin in rows 208–223 compared with 9,823 in rows 160–175. Some weakening persists there. Reduced diffracting thickness, an illumination edge, objective transmission and a response extending beyond the measured sweep are all plausible. The data alone do not identify one cause.

**Scope of the comparison.** These are illustrative bands selected after looking at the saved profiles. The calculation uses the same valid-bin mask across all scans and all measured φ–μ samples. It differs from the 352-angle test in the [held-out figure](full/heldout.png). Mean values are retained counts per valid analysis bin, with equal nominal exposures, no monitor correction and no row gain. The mask selects detectable material. It cannot measure light lost from bins that never passed the threshold. The scan images have not been registered across energy.

Saved profile (local only) · Row totals and bin counts (local only) · [Calculation and plotting script](../tf57/row_sweep.py)

## What an objective could do

A box beam illuminates a range of heights at once. Rays diffracted from those heights would need slightly different directions to reach the center of the same objective opening. The beam shape controls what is illuminated, while the objective controls which outgoing rays are recorded.

- **A shift in the preferred setting.** The objective accepts a range of outgoing directions. If the central accepted scattering angle changes with height, the ccmth setting with the best overlap can change too. A location that appears faint at 8.1 may be bright at 5.1. This mechanism can also shift the ccmth centroid used for apparent strain.
- **Loss of transmission.** Some off-axis rays may miss the usable objective opening throughout the measured scan. This can lower the integrated response. The amount depends on the pupil, its alignment and the distribution of diffracted rays. A box beam alone does not predict symmetric dimming at the two ends.
- **Loss of sharpness.** A blurred feature spreads over a larger area. Establishing blur would require a comparison of feature widths or a resolution reference. The observed brightness loss alone is insufficient.

### A scale check for the angle hypothesis

The [gradient study](../gradient_report/CuAlMn_strain_gradient.pdf) found a change of roughly 2,490 µε over 716 saved detector pixels, equivalent to about 4.66 ccmth steps. If the lattice spacing were uniform, the corresponding change in accepted full scattering angle would be about 0.045° at a sample Bragg angle near 9°.

A simple geometric estimate uses the acquisition metadata (local only) and [2× calibration](METHODS.md). Treat the measured transverse span as a displacement in the scattering plane and use obx as an approximate distance to the pupil.

    Transverse span             716 × 0.45976 µm ≈ 329 µm
    Assumed pupil distance      330.3 mm
    Change in ray direction     arctan(0.329 / 330.3) ≈ 0.057°

The two angles are comparable. This makes the geometry worth checking. The estimate does not determine the sign or throughput. It neglects projected depth, the true pupil location, illumination divergence and the angular distribution from each part of the sample. A measured shift could also include real lattice variation, changes in the mixture of orientations, or motion during the sweep.

## D11 · Proposal for C, awaiting review

Keep 8.1 as the primary same-setting comparison. Treat the additional TF57 ccmth settings as extra information in a separate comparison. The ex situ layers were measured at one ccmth, so their ability to validate the extra settings is limited.

1. **Keep the energy coordinate.** Check for image motion across the 11 settings. Preserve the φ–μ distributions at each setting. A summed image is useful for visibility, but summation loses the dependence on wavelength.
2. **Compare like with like.** Freeze the validation regions and scoring before fitting. Compare 8.1 alone with a model that also uses the other ccmth settings. For an independent test, withhold the same angular regions across energies. Start where the layer alignment is supported and report layers 0–15 separately.
3. **Separate shift from loss.** Compare the ccmth position, integrated response and width of corresponding angular populations. A response that moves in ccmth while retaining its integral supports selection. A persistent deficit calls for checks of path length, flux, scan boundaries, illumination and aperture transmission.
4. **Check the optical hypothesis independently.** The most informative control would place the same material feature at different detector heights or use a uniform reference. A change that follows detector height would support an optical contribution. A change that follows the material would support a sample contribution.

This note supplements [D01 and D07](../decisions.md) and [the A2–A3 findings](full/FINDINGS.md). It records a proposal only. No additional peak fits, depth assignments or C validation runs have been made.

