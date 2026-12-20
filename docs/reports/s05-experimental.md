# Stage 4A · Experimental S05 projection decomposition

**Neighbor profiles recovered credible additional angular centers in a subset of S05.** The strongest example is (96,99), label 2. The projection alone favored one component for P05 label 13 and two for its neighbor. Retain both original observations. This panel cannot establish improved spatial continuity, amplitudes or generalization to unseen regions.

[Measured maps, fits and residuals](../../results/s05-4a-v2/review/profiles.png) · [Tracks and finer footprints](../../results/s05-4a-v2/review/tracks.png) · [PCT rays](../../results/s05-4a-v2/review/rays.png) · [Case evidence](../../results/s05-4a-v2/review/evidence.csv) · [Commands and schema](../../experiments/README.md#stage-4a)

## Projection evidence frozen before layer comparison

Use TF57 redo 8.1 at ccmth 5.973240°, exposure 0.49995584 s. Coordinates are historical zero-based 4×4 (column,row). Preserved D20 DARLING labels and the [two-median signed recovery](s05-blind.md) agree cell by cell at 6σ. Compare by largest assigned integral first and highest sampled value second. At P05 these are labels 7 and 8 respectively. See [DARLING definitions](s05-interface.md) and [Henningsson et al.](../literature/Henningsson2026Riso.pdf), PDF pp. 6–7.

At each target, group repeated native domains on other sites within 2.25 detector bins. Use the measured two-dimensional motor grid and signed samples. Compare empirical single, flexible single, pair and separately displaced pair using nonnegative least squares and four interleaved angular folds. A half-step displacement (±0.05° in one motor) tests sub-cell motion while limiting jumps between populations. It is a sampling-based sensitivity bound. The target's 6σ label and window use all angular samples, so held-cell scores are conditional model comparisons.

The initial open window paired P05 label 13 with a neighboring signal near label 9. We retained this fit and added a within-domain comparison masking cells assigned to other labels. Subthreshold signed cells remain in the fit. This second comparison is primary for splitting. Both analyses were fixed before layer scoring. An internal pair must place both model maxima and at least half of each integrated profile in the original label. A single available template leaves the number of populations unresolved.

## Initial cases

| Site and label | Projection-only result | Subsequent evidence |
|---|---|---|
| P05 (125,100) #13 | Single at (φ,μ) = (4.314°,12.535°). Held-cell squared error 312 vs 403 for fixed pair | Source 30 cosine .922, distance .056°. Source 31 cosine .145, distance .214°. The proposed blend remains unresolved. |
| (125,101) #8 | Pair (4.336°,12.531°) and (4.328°,12.349°), fitted integrals 333 and 209 counts/s | Same two source IDs as P05. Cosines .845 and .625. Both survive 3/4 registration perturbations. The open window selects another peak. |
| (96,99) #2 | Movable pair (2.660°,12.869°) and (2.863°,12.970°), 2,011 and 1,470 counts/s | Sources 32 and 34 within .085°, cosines .838 and .841, stable 4/4. Layer 33 also contributes compatible evidence. A historical strict path permits continuous orientation variation. |
| (121,98) #10 and (132,100) #3 | One usable template and single favored respectively | Historical continuity alone cannot justify splitting. |
| P05 #7 and #8 | Open window recovers the resolved pair. Each restricted fit has one template. | Native conditional support from 27 and 28 respectively. |
| P05 #15 and (125,101) #3 | Apparently isolated controls, each with one eligible template | No split. Too few alternatives to estimate specificity. |
| P05 #9 and #14 | One template and no eligible template respectively | Neither passes the original conditional layer screen. Retain both. |

The profile figure uses within-domain masks except for the resolved control. White space outside the sampled windows is excluded. The full signed maps, component alternatives, angular residuals and fold results remain available. At (96,99) the fitted A fraction spans .550–.598 across folds. At (125,101) it spans .484–.669. Discrete variants often give zero center variation within folds. These ranges omit template and shape uncertainty.

## Historical development panel

The [37 historical candidates](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_hidden/README.md) were selected using layer evidence. They include five initial cases, 36 source pairs and 71 unique sources. P05 and its neighbor share one pair. Counts are descriptive and correlated. Only site and label identify the target during fitting.

- **Coverage.** The restricted comparison produced 14 one-template cases, nine singles, one ambiguous decision and 13 pairs. Twelve pairs were internal, eight under both masks. No site had two distinct eligible native labels within 0.15° of the two selected historical centers. Thus all 12 are added two-center coverage. Native one-center comparisons are available on all 37.
- **Angular offsets.** For each historical pair, minimize total distance under one-to-one assignment. For a single estimate average its distance to both sources. On the same 12 sites the mean falls from .1438° for the target domain to .0822° for the fitted pair, improving in 11. Using the unchanged domain elsewhere gives .1153° versus .1353° across 37. Whole-map COM, dominant integral and sampled height give .4163°, .3784° and .5580° on the 12 sites. These whole-site selectors often represent other populations. Layer offsets are conditional proxies for angular agreement.
- **Spatial continuity.** All 12 have at least one edge neighbor near each fitted center. These neighbors helped build the templates. The track figure reuses the local library and masks, showing μ only. No two internal target sites share an edge. Flat segments can reflect template locking, as in [3C](s05-blind.md). Improved continuity remains unproven.
- **Failure case.** At (161,102) #6 the mean offset increases from .108° to .197°, one profile cosine is .325, and finer native labels lack the second center. The 3C asymmetric-single failure remains relevant.

### Withholding an adjacent site

On resuming 4A, we used only the frozen 37-case projection panel. For each available edge neighbor, omit that entire detector site before forming templates, leaving the target itself out of the donor set as usual. Refit the target. In a separate trial catalog replace only the target label when an internal pair passes. Compare the full eligible native and trial catalogs against the omitted site's eligible observations. Match distinct centers one-to-one within 0.10° in (φ,μ), maximizing the number of links then minimizing total distance. The projection mask still comes from the target. No layer or PCT evidence enters this diagnostic.

| Across 140 directed comparisons to 104 neighboring sites | Native | Trial |
|---|---:|---:|
| Centers offered across comparisons | 780 | 819 |
| Matched observations out of 812 opportunities | 578 (71.2%) | 592 (72.9%) |
| Matched fraction of offered centers | 74.1% | 72.3% |
| Distinct neighboring observation IDs reached | 459 | 468 |
| Mean angular distance on 576 shared matches | 0.0387° | 0.0375° |

The trial gained 16 matches and lost two, or 11 gains and two losses after pooling by neighboring observation ID. Net gains persisted from 0.075° to 0.15°. Of 39 refits producing an internal pair, both centers matched a distinct observation at the omitted site in 13, one matched in 22, and neither in four. The 12 previously accepted targets reproduced both centers within 0.10° in 33/44 omissions. Six further splits appeared on other targets. P05 #13 stayed unsplit in 4/4. Its neighbor retained the pair in 2/4 and (96,99) in 4/4.

This is a modest coverage gain with more unmatched proposals. Repeated sites, shared donors and prior case selection limit independence. Local angular agreement alone cannot establish a continuous physical population. [Per-edge outcomes](../../results/s05-4a-v2/continuity-v1/edges.csv) · [One-to-one matches](../../results/s05-4a-v2/continuity-v1/links.csv) · [Independent recount](../../results/s05-4a-v2/continuity-v1/verification.json)

### Shared-frame consistency

At 1×1 and 2×2, search separately for non-edge 6σ domains of at least three cells within 0.10° of each inferred center. Seven of 12 pairs have both matches at each resolution, five at both. Different subsites can supply the matches. At (96,99) the two centers match 16 and seven of 16 saved pixels. For (125,101) they match one and zero.

Undoing the fine frame and pixel medians, area averaging and applying the coarse medians reproduced the measured signed maps within 1e−8 counts. Fitting fine amplitudes with fixed coarse shapes and applying the equivalent correction gave median relative L2 residuals of 33.0% and 33.2%, close to 33.2% for direct 4×4 fits. Shared frames and fixed shapes make this a consistency check. Small amplitude changes on averaging can coexist with substantial angular residuals.

### Conditional layer support

Use layers 24–36, the preserved D20 bilinear weights, native centers and projected shapes on 1,443 shared cells. Reproduce D21 first. For inferred components reassess the 0.15° neighborhood and >10% full and screened layer shares inside the original measured domain. Require source apex inclusion and ≥50% capture. Match the historical pair by center only, then report cosine and repeat with ±0.5 bin along either detector axis.

Nine of 12 pairs pass for both historical sources. Five retain both exact sources in all four shifts. The median weaker cosine across 12 is .638. Median absolute disagreement in the two-source normalized share is .296. Partial sheet illumination, acceptance, competing sources and selection limit intensity interpretation. Missing support alone cannot reject a fit. Only (96,99) and (113,100) survive both masks, both finer resolutions and all four fixed-source shifts. At (113,100) the weaker cosine is only .460.

### PCT context after fitting

Invert the fitted TF57 map at successive heights, then sample full tomo3 using [2D.2 model C](stack-without-shear.md) with measured heights and TF57 correction. Compare the 2C wider affine and uncorrected model A. The figure shows a varying-column slice following the ray, with candidate source rows projected onto it. The horizontal axis interpolates measured layer indices. Bright interior excursions near indices 29.8 at P05, 29.5 and 31.6 at its neighbor, and 31.1 at (96,99) suggest possible interruptions. Strong edge excursions and reconstruction contrast complicate interpretation.

The total sampled path inside the historical 17.25–42 grayscale window is 79.7, 97.4 and 47.3 µm respectively with C, versus 73.8, 95.1 and 47.1 µm with the wider affine. Changing the upper bound from 40 to 44 moves P05 from 58.9 to 100.0 µm. Model A covers about 90% of each requested path. These are contrast diagnostics across possibly disconnected intervals. No phase, thickness constraint or assignment to a component follows. PCT never entered fitting.

## Recommendation and stop

Keep native 6σ DARLING and flag inferred pairs for review. Reserve S05 columns 146–155, rows 98–102 and separate unexamined projection strips for future evaluation. The S05 reserve is untouched by these local fits but shares historical processing and selection. Freeze a projection-only sampling rule before inspecting new layers, include unselected and asymmetric controls, and test contiguous held-out sites with disjoint template donors. Defer broader validation to owner release.

All 67 tests passed after the continuity check. Independent checks covered 334 fitted alternatives, 190 fine-to-coarse comparisons, the ten repeated initial/development fits, original D21 source IDs and all three PCT reslice models. No production changes or publication.
