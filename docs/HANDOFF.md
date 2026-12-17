# Rolling handoff

**2026-12-17 · Stage 0B.4 verified.** See the [regression audit](audits/stage-0b4.md), [roadmap](ROADMAP.md), [decision register](DECISIONS.md), [working agreement](../AGENTS.md) and [data contract](DATA_MODEL.md).

## Where to resume

The Stage 0B.4 checkpoint is tagged stage-0b4. The local annotated tag `initial-promotion` marks the pre-rebuild commit. Keep baseline-pre-consolidation at 4f1dd08.

Both [local environments](../SETUP.md) use CPython 3.11.15. In [0B.4](audits/stage-0b4.md), all eight checks passed. The TF57 replay began with binned scans and reproduced the sparse scans, moments and sweep outputs. The independent registration refit and the S05 support and path replays also passed. Only cosine rounding in the registration metrics differed, by at most 5.56e−16. All 302 preserved numerical inputs still match their observed hashes. Preserve the ignored .dfxm/stage-0b4/run-v1 evidence and the earlier 0B.3 replay.

Use the audit to assess the scope and limits of the checkpoint. Recovery access requires explicit permission. Deletion requires a unique-file audit and separate approval. Later scientific stages await release.

**Pending figure.** The owner requested a TF57 redo **8.1** μ–φ mosaicity PNG with the standard Darfix colour scheme and two-dimensional key. The [scan reader](../tf57_match/projection.py) maps the 4×4-binned scan08 signal to measured phi and mu_center. Verify motor order, signs, mask, centroid convention and colour limits against the metadata, [manual](LITERATURE.md) and restored Darfix source before rendering. Keep the detector orientation. Use scan 8.1 alone for this map, separate from the eleven-setting sweep. No new map has been produced.

## Scientific context

The long-term question is whether differences in stored energy help explain subgrain boundary migration during thermal treatment. First, can tracking weaker β 110 populations improve both accuracy and coverage in ex situ CuAlMn projections? Compare whole-distribution COM, dominant integral and linked observations on common and added support. Changing weights between two fixed peaks can move the COM. A switch in dominance can create a jump. Neither effect alone establishes lattice curvature. Keep measured profiles, native DARLING detections, both ranks, ambiguous links and unlinked detections. Distinguish a measured peak, a proposed population and a physical subgrain.

- **Benchmark.** Use the 2× projection and 48 complete sections in measured samz order. Fitted inclination helped on reserved angles. Keep layers 0–15 separate for diagnostics. The provisional 0.5 µm sheet width and roughly 5 µm spacing leave gaps. A missed match can reflect sampling.
- **[Historical evidence](reports/README.md).** S05 found layer support for 1,168 of 1,354 eligible secondaries (86.3%) using sampled height to define the primary. Of 37 blend candidates, 11 passed the strict path test and three also passed both shape checks. These results leave depth, physical contact and phase fraction unresolved.
- **[PolyProc2](INTEROPERABILITY.md).** Retain one result per observation. HDF5 exchange remains a draft. Validate a ray-based projection operator before using the shared GND solver. Test relative stored-energy rankings at matched resolution. Distinguish visibility loss from physical consumption during heating.
