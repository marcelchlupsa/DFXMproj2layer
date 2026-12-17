# Rolling handoff

**2026-12-17 · Stage 0B.2 verified. Wait for the owner’s go before 0B.3.** The owner confirmed `PROMOTION VERIFIED`. Codex now runs in the promoted DFXMproj2layer Git root. The [migration audit](audits/stage-0b2.md) records the checks on 320 private copies and the matching 277-file digest. Numerical reproduction remains open.

## Where to resume

Read the [working agreement](../AGENTS.md), [decisions D24–D30](DECISIONS.md), [roadmap](ROADMAP.md) and [data contract](DATA_MODEL.md). Work on main only. Keep baseline-pre-consolidation at 4f1dd08. Leave the former darfix workspace inactive. Recovery access needs explicit permission. Stage 0B.4 verification and review precede any milestone tag. Recovery deletion also requires a unique-file audit and separate approval.

Both environments are intentionally absent. Once released, use the [version inventory](audits/stage-0b1-environments.md) and [setup notes](../SETUP.md) to restore project-local CPython 3.11.15 with separate Darfix 7.1.1 and DARLING 2.0.0 environments. Check artifacts, hashes, paths, editor tasks and caches. Isolate historical runs from [preserved products](audits/stage-0b1-products.md). Keep upgrades and algorithm changes separate.

**Pending figure.** The owner requested a TF57 redo **8.1** μ–φ mosaicity PNG with the standard Darfix colour scheme and two-dimensional key. The [scan reader](../tf57_match/projection.py) maps the 4×4-binned scan08 signal to measured phi and mu_center. Verify motor order, signs, mask, centroid convention and colour limits against the metadata, [manual](LITERATURE.md) and restored Darfix source before rendering. Keep the detector orientation. Use scan 8.1 alone for this map, separate from the eleven-setting sweep. No new map has been produced.

## Scientific context

The long-term question is whether differences in stored energy help explain subgrain boundary migration during thermal treatment. First, can tracking weaker β 110 populations improve both accuracy and coverage in ex situ CuAlMn projections? Compare whole-distribution COM, dominant integral and linked observations on common and added support. Changing weights between two fixed peaks can move the COM. A switch in dominance can create a jump. Neither effect alone establishes lattice curvature. Keep measured profiles, native DARLING detections, both ranks, ambiguous links and unlinked detections. Distinguish a measured peak, a proposed population and a physical subgrain.

- **Benchmark.** Use the 2× projection and 48 complete sections in measured samz order. Fitted inclination helped on reserved angles. Keep layers 0–15 separate for diagnostics. The provisional 0.5 µm sheet width and roughly 5 µm spacing leave gaps. A missed match can reflect sampling.
- **[Historical evidence](reports/README.md).** S05 found layer support for 1,168 of 1,354 eligible secondaries (86.3%) using sampled height to define the primary. Of 37 blend candidates, 11 passed the strict path test and three also passed both shape checks. These results leave depth, physical contact and phase fraction unresolved.
- **[PolyProc2](INTEROPERABILITY.md).** Retain one result per observation. HDF5 exchange remains a draft. Validate a ray-based projection operator before using the shared GND solver. Test relative stored-energy rankings at matched resolution. Distinguish visibility loss from physical consumption during heating.
