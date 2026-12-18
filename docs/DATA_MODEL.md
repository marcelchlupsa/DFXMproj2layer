# Multi-peak measurements and exchange

**Draft 0.1.0 · 2026-12-17.** Proposed HDF5 contract between Python and MATLAB/MTEX. Historical cache files retain their own layouts. This document defines a future exchange format. No reader, converter or GND product was built in Stage 0A. See [terms](GLOSSARY.md) and [PolyProc2 mapping](INTEROPERABILITY.md).

## Unit of observation

A measurement groups compatible acquisitions for one specimen state, objective, phase, reflection and modality. TF57 8.1 is a projection. The 48 complete 2× layer acquisitions form a section stack. Other energies, objectives including 10×, and experimental states must be distinguishable. Keep a measurement ID stable across extractions. Every extraction is an immutable version with its own catalog ID.

A site identifies one spatial bin on a declared grid in an acquisition. Changing crop, alignment or binning requires an explicit grid mapping. Preserve sites with no detections. A peak observation identifies a detected angular domain at exactly one site. An observation's rank can change with selection criteria. Keep identities independent of rank, sort position and connected-component labels. Use a separate crosswalk with evidence when comparing catalog versions.

## Encoding and identity

Use one HDF5 file per immutable product. Root attributes are `schema="dfxmproj2layer"`, `version="0.1.0"`, `kind`, `product_id`, `created_utc` and `index_base=0`. Kinds are measurement, association, analysis and summary. A measurement product's ID is its catalog ID. Require a validated migration on incompatible version changes. Never rewrite the source.

- Product, state, specimen, measurement and grid IDs are opaque UTF-8 strings. Acquisition, site, frame, observation, edge and population IDs are unsigned 64-bit integers scoped to their owning product and table. Preserve source scan keys such as 8.1 as strings. External references pair product ID and local ID. Retain exact integer types in MATLAB. Use explicit validity flags for optional references.
- Tables are groups of equal-length rank-one column datasets. Use little-endian uint64 for IDs, offsets, counts and indices, uint8 for flags, float64 for physical quantities and UTF-8 for strings. Store units on numeric datasets and a dictionary for any enumerated codes. Use NaN with reason codes for unavailable floats. Zero measured angle and successful zero density are valid.
- Use separate columns for vector components. Store native images by reference or as flat arrays with explicit dimensions, axis names, fastest axis and origin. No implicit dimension reversal or inferred axis order. Offsets are zero-based half-open row positions. MATLAB reads rows `(offset(i)+1):offset(i+1)` for its one-based row i. Do not add one to IDs.
- Every file contains `/provenance` with software and package versions, code commit and local-change digest, method, serialized parameters, calibration and mask versions, input identifiers and SHA-256 digests. Use project-relative references or opaque keys to a private manifest. List parent IDs, roles, versions and file hashes in `/parents`. Record a file's own SHA-256 in an external manifest after closing it. Verify bytes and parent identities, requested parameters, calibration and code compatibility before reuse. A changed dependency invalidates descendants. Unavailable evidence means unverified.

## Measurement product

Required records, grouped by HDF5 path. Every named field below denotes a column or a scalar attribute for singleton records. Retain native support even when only a subset is used in analysis.

| Path | Required content |
|---|---|
| `/measurement` | measurement_id, specimen_id, state_id, modality, objective, phase_library, phase_id, h, k, l, grid_id and processing convention. Reference the shared phase library. |
| `/acquisitions` | acquisition_id, scan_key, source_digest, acquisition_order, timestamp, layer_id if applicable, samz_mm, ccmth_deg, obpitch_deg, objective selector and geometry_id. Record unknowns and any per-frame overrides. |
| `/frames` | frame_id, acquisition_id, source_index, time, exposure_s, measured mu_deg, phi_deg, ccmth_deg, motor validity, monitor value and use flag. Preserve serpentine order, angular grid mapping, masks and actual encoder points. |
| `/geometry` | geometry_id, detector shape, native pitch, hardware and analysis bin factors per axis, reduction rule, crop and center origin, pitch, transforms with named frames and units, sign status, illumination FWHM and source. Keep measured center positions separate from assumed extension. |
| `/sites` | site_id, acquisition_id, row, col, u_um, v_um, site_mask, status and background/noise reference. Preserve measured, masked, outside-support, missing and empty cases separately. Keep a reference to the full angular profile including unassigned cells. |
| `/site_offsets` | S+1 offsets into observations for S site rows. Repeated offsets encode zero assigned peaks. |
| `/observations` | observation_id, site_id, native label, mu_deg, phi_deg, height, integral, rank_height, rank_integral, cov_mu_mu, cov_mu_phi, cov_phi_phi in deg², support_count, edge_mu, edge_phi, angular coverage, quality and ambiguity flags. Preserve unresolved detections. |
| `/observation_offsets` and `/samples` | N+1 offsets for N observations. Each assigned sample records frame_id, angular cell, assigned weight, intensity or a resolvable profile reference, and mask. Preserve interpolation parents when applicable. |

DARLING segmentation is the primary method. For a declared processed grid, height is the largest assigned sampled signal and integral is the sum of assigned signal with the declared weights. Record counts versus rates, background, threshold, normalization, bin averaging, clipping and quadrature. Label area-weighted angular integrals separately. Rank descending within site with observation ID as the proposed deterministic tie break. Preserve any historical tie convention. Weighted domain covariance describes peak spread. Estimate center uncertainty separately. A whole-distribution COM requires the full eligible profile, including signals omitted from the peak catalog.

## Relationships and derived products

| Product | Tables and invariants |
|---|---|
| Association | `/edges` stores edge_id, source and target catalog/observation keys, link type, displacement, angular residual, profile similarity, intensity support, score, threshold, status, reason and ambiguity. Preserve candidate, rejected and alternative links, plus transform and test-split references. Distinguish spatial neighbor, cross-layer and projection correspondence. |
| Association | `/populations` stores population_id, hypothesis and method. `/membership` joins population_id to catalog/observation, confidence, status and hypothesis ID. Keep competing hypotheses separate. Preserve unlinked observations in the parent catalog. Overlap and populations that never win a local rank are allowed. |
| Analysis | For one catalog, association hypothesis and method, `/results` has exactly N rows keyed by observation_id in catalog order, including excluded and failed rows. Store eligibility, reason, neighbor count, support rank, measured directions, angular derivatives in rad/µm, uncertainty, fit status, rhoTotal and rhoWeighted in m⁻². Record operator, reference orientation, signs, constraints and system ordering. Optional `/systems` stores signed densities by observation and system. Preserve unknown components. Separate files handle alternate hypotheses. |
| Analysis | `/boundaries` and support lists retain endpoint keys, geometry, class, uncertainty, contact evidence and length or area units. Keep support edges and crossovers separate from physical boundary hypotheses. |
| Summary | `/statistics` references population, parent analysis and selection. Store eligible and valid counts, coverage, weights, distributions or quantiles, uncertainty and exclusion reasons separately for each metric. Keep the underlying observation-level variation, including multiple values at one projected site. |

No single integer label image can represent all projected populations. An elongated or lamellar grain's projected width need not correspond to its thickness along the ray. Neither peak count times average width nor projected area determines specimen thickness or volume. Use independently established geometry for material paths.

## Coordinate record

- **Detector** uses zero-based bin centers, u right along columns and v down along rows. A 2048² detector with 6.5 µm native pitch and 2×2 hardware binning saves 1024² frames. The 2× optic and geometric magnification (|mainx| − obx)/obx = 14.13775 give 28.2755 total. A saved pixel spans 0.459762 µm transversely. A further 4×4 spatial mean gives 1.83905 µm. It leaves the rocking grid intact. The saved-frame center for analysis index j is 4j + 1.5.
- **Laboratory** records incident and diffracted directions, detector basis and scattering angle. The [pilot](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/METHODS.md) uses obpitch as the full angle, 18.03273° for layers and 18.01727° for projection. Preserve this convention and its calibration status.
- **Specimen section** maps u approximately to Y and v to X. Only the section v pitch receives the inverse sine factor, giving 5.94084 µm. Keep uncertain physical signs explicit.
- **Stage** retains raw motor coordinates. The pilot uses 1000 × (samz_layer − samz_TF57) in µm with samz_TF57 = −0.52210612 mm. Use measured samz to order layers. Record the origin when translating to a first-layer reference. Preserve unresolved motor-to-specimen transformations.
- **Projection** retains transverse detector coordinates and integrated ray support. Keep the inclined forward transform, any fitted translation and optional gain as derived records. Do not stretch the projected vertical pitch like a layer or interpret a projection site as a unique XYZ point.

## Acceptance tests for a future reader

Round-trip an asymmetric crop, descending motor order, skipped layer, distinct pitches, a valid zero angle, masked site, rank switch, overlap, unresolved peak, failed fit and an ID above 2⁵³ through both languages. Check unique keys, reference ownership, monotone offsets beginning at zero and ending at the child count, agreement between site IDs and ranges, sample counts, intensity accounting, masks, units and one result per observation. Reject stale parents, unknown mandatory fields and calibration-dependent requests with missing transforms. Include a case in which the projection is rejected by the section adapter.
