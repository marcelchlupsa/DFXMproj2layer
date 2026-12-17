# Scientific roadmap

2026-12-17 · [Stage 0B.2](audits/stage-0b2.md) verified at the promoted Git root. Stage 0B.3 awaits explicit release. See [D30](DECISIONS.md), [handoff](HANDOFF.md), [original A–C chronology](../roadmap.md) and [evidence guide](reports/README.md).

## What would count as improvement?

For ex situ CuAlMn β 110, compare the error **and coverage** of whole-distribution COM, the dominant peak and tracked multiple populations. Can the last recover weak populations and their internal gradients without introducing false continuities? Evaluate on common support and separately on added support. Report exclusions and uncertainty by signal strength, overlap and height. A small error after dropping difficult sites can hide poor representativeness. Reserve independent test regions before tuning. State when tests share source data.

The reference is TF57 redo 8.1 and 48 complete 2× layers. Inclination improved held-out angular correspondence. Layers 16–47 have stronger registration evidence than 0–15. Retain the latter as a diagnostic stratum. Test objective acceptance and additional ccmth settings later. [S05](../s05_hidden/README.md) found 1,168 matches among 1,354 eligible secondary observations (86.3%). [D23](../s05_connect/README.md) suggests possible spatial continuity within some blends. Neither test establishes unique depth, crystallite identity or a recovered volume fraction.

Use the multi-peak layer observations as the principal experimental benchmark and conventional PolyProc2 segmentation as a comparator. Separate a provisional 0.5 µm illuminated FWHM from the roughly 5 µm sheet interval and any assumed voxel thickness. A subgrain can lie between sheets. Track missing observations separately from contradictions.

## Stages and review points

### 0A · Documentation and interoperability

Completed the [contract draft](DATA_MODEL.md), [PolyProc2 review](INTEROPERABILITY.md), [bibliography](LITERATURE.md), governance and [preservation audit](audits/README.md). The Stage 0B.1 remote check confirmed the published dev branch and pre-consolidation tag.

### 0B · Workspace consolidation

| Stage | Status and review |
|---|---|
| 0B.1 | [Inventory](audits/stage-0b1.md) committed and integrated at 3c2b868. |
| 0B.2 | Promotion verified. All 320 private copies were readable, exclusions passed and the 277-file digest matched. See the [migration audit](audits/stage-0b2.md). |
| 0B.3 | Await release at the final root. Recreate both [environments](audits/stage-0b1-environments.md), configure tasks, paths and interpreters, and check historical execution in isolated output locations. |
| 0B.4 | Await separate release for [regressions](audits/stage-0b1-products.md) and reproducibility review. After acceptance, review the milestone tag and separately audit unique recovery files before requesting deletion approval. |

### Later code organization proposals

The previous ideas below remain proposals. The workspace move does not authorize source refactoring.

1. Inventory scripts, CLI arguments, working directories, sibling imports, cache readers, units, data dependencies, reports and plot links. Map each pilot to its inputs and historical outputs. Identify which can be checked without private files.
2. Propose a shared Python package under `src/dfxmproj2layer/` for acquisition I/O, coordinates, preprocessing, peak catalogs, association and metrics. Keep experiment choices in thin drivers. Preserve old entry points and paths through compatibility wrappers. Separate tests and reviewed, redistributable fixtures from ignored local products.
3. Before moving an implementation, establish regression expectations from preserved evidence. Migrate one dependency group at a time. Check coordinate and mask round trips, input digests, angular grids, IDs and ragged counts, intensity accounting, historic metrics within declared tolerances and report links. Record unavailable checks explicitly. New experimental runs need separate release.
4. Require a reviewed manifest, unchanged originals and evidence of reproducibility before requesting the post-consolidation tag. No adapter implementation or 10× experiment is implied by this proposal.

### 1 · Optics and strain gradient

Trace ccmth, obpitch and chi corrections through current Darfix documentation and the actual installed implementation. Record versions, objectives, lens selector, condenser, detector, slit and beam metadata. Seek acquisition-specific sheet thickness, retaining 500 nm FWHM as provisional if unresolved.

Extend the [diagnostic report](../gradient_report/CuAlMn_strain_gradient.pdf). Compare the simple chief-ray estimate of about 4.4 µε/pixel with 3.48 in projection and 0.158 in the midlayer. The observed slopes differ by about 22×. Verify pixel scale, axis sign, fit support and strain reference first. Test the magnitude and sign predicted without fitting the sample trend away. Preserve original gradients. Separately investigate why the [fitted registration](../tf57_match/full/FINDINGS.md) has an 8.6% larger row slope magnitude than nominal. A fitted shift can absorb several effects. Do not transfer a projection correction automatically to layers. Defer box-beam flatness.

### 2A · Recover the existing PCT registration

With renewed location-specific read permission, inspect the owner's November processed data, MATLAB GUI, rigid optimizer, saved MAT transforms and ex_situ_batch dependencies. Reproduce the rotation seeded by apparent precipitate landmarks in DFXM zsum and PCT intensity volumes. Check transform direction, physical units, origin, crop and residuals on independent landmarks where available. Establish baseline accuracy before changing the method.

### 2B · Refine geometry

Compare automated rigid refinement using specimen envelopes and reliable interior features on reserved landmarks. Preserve physical pitch. Recover material support and incident-direction chords from independent geometry. Start with transmission exp(−µL) for the total incident chord L. The nominal 120–140 µm diameter targeted roughly 4% transmission at 19 keV. Verify attenuation before inference. A common attenuation factor cannot separate the contributions of populations at different depths. Later consider separate paths to and from the scattering point. Missing β signal alone is insufficient to label α.

### 3 · Limited synthetic tests

Use a few known inclined interfaces, overlaps, unequal scatterers and controlled angular gradients. Compare simple geometric projections of measured angular profiles with known population and boundary locations. Include two populations with fixed angular centers and varying intensity ratios. Measure the apparent COM gradient and dominant-peak jump against the known zero gradient within each population. Vary sheet sampling, thresholds and rank crossover. Record misses, false joins and localization error. Defer complex many-grain generation, mixture development, phase fields and darkmod.

### 4 · Experimental validation

Follow secondary peaks across changes in dominance. Score support edges, rank crossovers, projected overlap widths and physical subgrain-boundary hypotheses separately against multi-peak layers. Check angular tolerance, registration uncertainty, threshold sensitivity and unsuitable geometry. Infer inclination only for simple cases with independent path constraints and evidence for contact. Overlap alone allows separated objects.

### 5 · Population-resolved gradients and GND

After validation of the [projection operator](INTEROPERABILITY.md), compare the three estimators with measured and forward-projected layer references using shared PolyProc2 β conventions. Differentiate only consistently associated observations. Separate angular-center uncertainty, mixing, intrinsic gradients and boundary-associated curvature. Start with intrasubgrain statistics, retaining observation-level fits and their distribution within each population. Compare absolute density agreement and relative stored-energy ranking, with coverage and sensitivity to masks and weights. Projection values remain conditional on the observation model. Count only independent measured neighbors when estimating support. Test sensitivity to spatial resolution and cancellation of opposite dislocation contributions before interpreting a change in GND as a change in stored energy.

### 6 · Methodology paper

Report where tracking secondary populations improves or degrades boundary and curvature estimates relative to published dominant-integral DARLING maps. Include the height-ranked historical control, held-out regions, reference limitations, uncertainty and failure cases. Decide whether there is sufficient evidence for in situ use.

### 7 · Conditional in situ application

Connect to complementary HEDM. Which β populations accommodate deformation around FCC α precipitates? During precipitation, dissolution and recovery, do relative energy differences precede boundary migration or consumption? The owner reports poor SNR and extensive masks at nominal 500, 700 and 800 °C. Track visibility and censoring before declaring disappearance. Seek independent structural evidence for migration or consumption. Test whether recovery could concentrate measurable curvature into boundaries even as total dislocation content falls. The ex situ state followed dissolution and slow quenching with apparent renewed α precipitation. It cannot serve as a known fully β reference. Separate changes in β volume, angular redistribution, acceptance and signal loss before α-fraction inference.
