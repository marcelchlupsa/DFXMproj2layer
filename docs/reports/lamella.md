# 4C.4e · Finite and inclined α lamellae

**Removing a full-width barrier can restore geometric access to all sampled β without solving depth ordering.** Correctly following one population around a short tip is possible. It is rare for the longer staggered plates. A missed α interruption can even make two correct angular labels look like one continuous object.

[Matched sections and seeds](../../results/synthetic/4c4e-lamella-v1/review-v1/morphology.png) · [tip and sampling examples](../../results/synthetic/4c4e-lamella-v1/review-v1/connections.png) · [four populations on one ray](../../results/synthetic/4c4e-lamella-v1/review-v1/interval.png) · [performance](../../results/synthetic/4c4e-lamella-v1/review-v1/performance.png)

## Controlled geometries

Use the [4C.4d cylinder](cylinder.md), unchanged angular observation and propagation, and paired 4404 draws. All dimensions below are µm. These are geometric stress tests. They have no experimental morphology calibration.

Let q = n·(D,U,H). DH uses n = (cos θ,0,sin θ), with tangents U and p = −D sin θ + H cos θ. DU uses (cos θ,sin θ,0), with tangents −D sin θ + U cos θ and H. α covers [12.5j,12.5j + 6.25) in q for integer j. Thickness and clear spacing are normal distances. Clip to the original cylinder. Full cases H30, Hm30, H60, Hm60 use +30°, −30°, +60°, −60° in DH. U30 and U60 rotate in DU where the opposite sign mirrors the geometry in U. Fixed parent angles and noise need not mirror. Grazing uses −71° in DH. The normal dotted with the outgoing direction is cos(−71°−18.01727°) ≈ .017. At most one β interval occurs per ray there.

- Short plates end at U = −19.3, aligned at +.7, extending from negative U (30.7 and 50.7 maximum spans). Staggered reflects odd plates to U ≥ −.7. Tilted and tiltAlt repeat aligned and staggered at +30° DH. Otherwise θ = 0.
- Island is a single internal precipitate, 0 ≤ D < 6.25, |U| < 19.3, |H| < 20.3. Slot uses the same D extent, all H, ending at U = 48.6.
- Thin is a single full DU +60° plate, .15 ≤ q < 1.40. This deliberate subpixel stress control is separate from the matched full series.

## Paired comparisons

Empirical hybrid and inherited parent angles. Access is geometric seed reach on the sampled mask. Coverage and correct are fractions of all β in percent. Precision is conditional on assignment. The final columns count continuous intervals with multiple signatures and score angular correctness only on β samples inside those intervals. IoU is the mean over analytic parent pieces. Rounded percentages can hide small isolated components.

| Case | α % | Physical / sampled regions | Seeds | Access % | Coverage % | Precision % | Correct % | IoU | Multi % | Correct inside % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| β only |0|1/1|419|100|81.6|43.7|35.6|.167|86.5|33.5|
| Full D |50|8/8|95|84.3|40.4|71.2|28.8|.140|14.8|21.6|
| H30 |50|11/15|74|49.5|39.1|68.3|26.7|.107|15.4|21.5|
| Hm30 |50|11/11|129|36.9|32.9|68.9|22.6|.130|21.3|15.1|
| H60 |50|11/16|141|59.1|35.2|30.2|10.6|.053|19.6|11.5|
| Hm60 |50|11/11|415|100|45.2|55.5|25.1|.183|47.6|21.7|
| Grazing |50|11/11|303|86.8|36.6|48.1|17.6|.098|73.5|14.2|
| U30 |50|8/9|121|99.97|39.5|63.7|25.1|.117|18.2|19.2|
| U60 |50|8/9|285|99.97|59.3|50.2|29.8|.138|28.4|26.9|
| Short |13.03|1/1|283|100|82.1|40.3|33.1|.103|36.4|30.6|
| Aligned |25.45|1/1|253|100|67.6|49.6|33.5|.184|25.6|33.1|
| Staggered |25.45|1/1|200|100|47.2|65.3|30.8|.170|35.9|29.4|
| Tilted |25.45|1/1|244|100|67.1|49.0|32.8|.148|25.6|33.1|
| TiltAlt |25.45|1/1|189|100|51.9|66.0|34.2|.193|35.8|30.9|
| Island |1.25|1/1|419|100|82.4|43.6|35.9|.156|85.7|34.4|
| Slot |7.84|1/2|349|100|48.7|67.6|32.9|.142|63.4|31.9|
| Thin |1.59|2/1|397|100|81.4|43.9|35.7|.095|76.3|34.3|

### What changed?

Full rotations all average 33.396 µm of β per occupied specimen ray. Mean interval count ranges from .630 at grazing to 5.748 at H30. Correctness ranges from 10.6% to 29.8% with constant phase fraction and integrated yield. Sign matters in DH. H60 rises from 7.58% clean to 10.60% empirical. This single draw can change which seeds survive and is insufficient to quantify noise uncertainty.

The four matched longer finite cases average 49.667 µm β. Aligned/staggered have exactly 9,645 intervals each. Tilting gives 10,070 each. Staggering doubles partitioned parents from five to ten and raises repeated signatures on separate intervals from 47.2% to 85.8% of β rays at zero tilt. Coverage drops 20.3 points, correctness drops 2.7. At +30° staggering increases correctness by 1.4 points with lower coverage. TiltAlt population/direct/hybrid give 34.24/34.23/34.24%. Full versus finite also changes β volume and signal. These comparisons do not identify a unique effect of phase fraction.

In H30, 2,408 of 11,085 sampled gap pairs with the same parent on distinct pieces have correct angles at both ends. The method can preserve angular identity without a spatial connection. For angularly distinct pieces, use only the full H30 and U60 slabs and the established band displacement. H30 correct is 26.68/26.58/17.52% at 0/.12/.40°. Its eligibility ceiling falls from 97.24% to 57.02%. U60 gives 29.75/29.39/29.99% but coverage at .40° falls to 34.35%. No displacement is introduced across an artificial subdivision of a connected grain.

### Tip paths and false continuity

For a sampled α gap bracketed by the same connected true parent piece, require a single predicted component and a six-neighbor path of correct samples within that true piece. This measures available reconstructed continuity, not the path history of a particular seed. Short passes 1,041/2,425 pairs, island 16/38, aligned 0/1,261, staggered 8/1,283, tilted 0/1,422 and tiltAlt 13/1,447. In short, 596 additional joins link different true pieces. Within 2 µm of finite ends correctness is 37.8% for short and about 13% for the four matched longer cases. Within 2 µm of α, tiltAlt gives 29.6%. Clipping and different local populations confound these neighborhoods.

As a sensitivity check cut sampled material at every end plane and recompute geometric access without changing propagation. Removing those barriers adds 5.4% of total β for aligned and 38.3% for tiltAlt. This diagnostic includes paths crossing the extended plane away from tips. It is an upper-level connectivity comparison, not a count of recovered paths.

Slot admits a continuous detour at U = 49 from D = −1 to 7. The sampled grid ends at U = 48, splitting the body. Both sides still seed. None of 289 true detour pairs reconnect. Thin has two physical regions sampled as one. Among 1,856 adjacent links across different physical regions, 1,511 join a predicted component and 540 even have two correct angles. Along individual rays 974 gap pairs join different true pieces, 318 with correct angles. These are separate edge and gap counts. No new gap-jumping mechanism was used.

At grazing, 1,356/1,846 intervals contain several populations. Correctness is 14.2% inside versus 68.3% elsewhere. At U = 2 and v = −34 there are four eligible peaks and the algorithm applies one across G9, G6, G13 and G1. No method localized any internal depth transition across the 114 method rows. False depth splits are also zero and localization error is undefined at the one-bin tolerance. This does not rule out the transverse false joins above.

## Verification and replay

See [4C.4d](cylinder.md) for assumptions, eligibility, tolerances, score definitions and environment settings. Use fresh siblings on rerun. Three pilot cases (tiltAlt, slot, thin) took about 15 seconds. Budget about two minutes and below 1 GB RAM sequentially for the matrix. The full HDF5 occupies 146 MB. No installation or experimental reprocessing.

```powershell
$py = '.\.venv-darling\Scripts\python.exe'
$dir = 'results/synthetic/4c4e-lamella-v1'
& $py -I -B experiments/lamella_challenge.py results/synthetic/4c4e-pilot-v1 --pilot
& $py -I -B experiments/lamella_challenge.py $dir
& $py -I -B experiments/review_lamella.py $dir "$dir/review-v1"
& $py -B -m unittest discover -s tests
```

All 102 tests passed. Bound the cylinder with inner/outer 256-sided prisms and clip each convex parent at every box plane. At transverse tangencies also impose the exact q support ±50 on the outer prism to exclude spurious slivers. Positive cell sets agree on both bounds. Within a convex parent, occupied adjacent boxes share positive face area by convexity. Label the union grid ignoring parents for material components, then separately within each parent for physical pieces. Require volume conservation per parent within 1e−5 µm³ and α fraction bounds narrower than .0002. This brackets clipping errors subject to numerical hull precision. Finite volumes in the table are estimates. Periodic full cases have exact half fraction by inversion. The original cylinder parents all remain represented. Small analytic remnants count, including three grazing pieces missed by rays and another missed at depth centers.

Exact ordered plane intersections on each parent path agree with independent whole-ray slab clipping to 1e−8 µm. Midpoint support can differ from continuous total β length by up to 2.094 µm per ray. Use study.h5 case/segments for ordered intervals, grain for parent, envelope and support for phase, region for physical β connectivity, truth for within-parent piece, parts for bounds, step/centers for angles and noise/audit/angular_id for shared signatures. See scores.csv, distribution.csv, spatial.csv, seeding.csv, review-v1/reference_intervals.csv and study.json. Only the input groups may inform reconstruction. Scores use all true pieces.

## Proposed frozen suite for 4C.4f

[Local manifest](../../results/synthetic/4c4e-lamella-v1/review-v1/suite.json) gives relative files under results/synthetic, hashes and groups. All 24 clean/empirical routes verified. Retain these observations. No new algorithm has been tuned on them.

- **Development** includes the historical β cube and β cylinder as simpler references, full D 6.25, short, H30 at .12° and tiltAlt. Use inherited angles unless specified.
- **Reserved prospectively** includes full D 3.125 (initialization failure), U60 at .40°, grazing, tilted, slot and thin. These have baseline scores and informed benchmark selection. They are unsuitable for claims of fully unseen validation. Reserve ungenerated noise seed 440405 for a later blind check.
- Read only inputs/{case}/{step}/{noise} in new files. For the original cube allow only U,V,D,grid,envelope at root, 0.0/support and ray,profiles,angle,eligible,group,edges,short,seed in the indicated observation group. Exclude solver outputs, generator metadata, true geometry and templates from fitting.

Before releasing 4C.4f, agree on a primary spatial score and limits on false joins. Evaluate multiple candidates per interval, with explicit abstention, against these fixed observations. Preserve angular accuracy, spatial matching and assignment coverage separately. No redesign or experimental validation was attempted.
