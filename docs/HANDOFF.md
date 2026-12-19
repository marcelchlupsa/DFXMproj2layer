# Rolling handoff

**2026-12-18 · Main checkpoint through 3B.2.** The owner authorized commit and push from main following 55bd3ab. Check Git for publication state. The tag `post-consolidation-2B` stays at 55bd3ab. No tag changes or 3B.3 work. See the [flowchart](reports/tf57-registration-v1.png), [geometry review](reports/tf57-registration.md), [roadmap](ROADMAP.md), [decisions](DECISIONS.md) and [data contract](DATA_MODEL.md).

## Where to resume

Await owner release for 3B.3. Specify the relation of the ray, sheet normal and boundary tilt first. The [3B.2 slab](reports/s05-interface.md) has no discrete sheets. Keep the historical [4×4 comparison](reports/s05-mixture.md), single-pixel replay and slab outputs intact. D53 prefers integral ranking going forward and retains height as an option. No production change. All 26 tests passed with the documented command.

The 1×1 replay retained all 16 saved P05 pixels. Of 123 local detections, 44 are eligible and 20 pass the strict layer test. No site repeats both 27/28 matches. Inspect the [two-center jump](../results/synthetic/3b2-v1/figures/jump.png) and [continuous projection](../results/synthetic/3b2-v1/figures/slab.png). The close pair gave two detections at 29 of 39 mixed positions for equal scattering. Both wide controls gave 39. All 26 tests passed. Preserve results/synthetic/3a-1x1-v1 and 3b2-v1.

Keep both ignored runs under `results/pct_registration/`. Review [lamellae](../results/pct_registration/contrast-v1/lamellae_full.png), [consecutive sections](../results/pct_registration/contrast-v1/features_full.png) and [scores](../results/pct_registration/contrast-v1/validation.png). The wider affine raised high-index reserved internal correlation from 0.116 to 0.538. All 11 reserved sections matched their assigned depth better than the available ±1 and ±3 controls. Layers 1, 41 and 42 were flagged. All 17 tests passed. The large shear, apparent width mismatch and ambiguous β thresholds remain open. See D45–47.

Stage 2A and the requested registration comparison in 2B are complete. Review [overlays](../results/pct_registration/v1/overlays.png) and [validation](../results/pct_registration/v1/validation.png). The saved PCT retained its original pitch. Correcting it reduced leave-one-pair-out RMS from 25.12 to 11.89 µm. The image fit improved reserved-layer agreement but increased landmark RMS. Retain both candidates pending independent feature checks. The processed MATLAB inputs were read only. The acquisition behind tomo3 remains unconfirmed. See D42–43 and [reproduction](../experiments/README.md#pct-registration). All 13 tests passed. No production transform or phase labels were adopted.

The owner closed the strain-gradient investigation on 2026-12-18. The two ID03 papers are in the private literature folder.

The [conditional CRL comparison](reports/active-benchmarks.md#conditional-crl-comparison) and two derivation PNGs are complete in `results/strain_gradient/crl-v1/`. The nominal 87-element model predicts −4.142 µε/px versus −4.175 thin and −3.478 measured. Ten tests passed. D40 leaves the TF57 stack, motor datum and a 1.8% discrepancy with a published example open. Confirm the objective prescription and magnification before calibration.

The [strain-free cube animation](reports/active-benchmarks.md#strain-free-cube) is in `results/strain_gradient/cube-v1/cube_scan.mp4`. D39 assumes integrated rocking, a uniform projected square and a vertical Gaussian response. Local intensity is a product and integrated transmission is a convolution. All eight tests passed. The acceptance width remains illustrative.

The [Manim animation](reports/active-benchmarks.md#animated-convolution-and-height-gradient) is in `results/strain_gradient/tf57-manim-v1/TF57_overlap.mp4`. D38 keeps 24 extra packages in `.dfxm/manim-v1`. All 24 DARLING pins are unchanged, the combined dependencies passed checks, six tests passed and all 704 video frames decoded. See [reproduction](../examples/README.md#angular-overlap-animation). Model intensities and derivatives remain illustrative.

The [angular overlap illustration](reports/active-benchmarks.md#tf57-angular-overlap) in `results/strain_gradient/tf57-overlap-v1/` compares a translating synthetic profile and fixed objective with TF57. Direct integration and convolution agreed within 0.0008% of peak signal. The model illustrates the direction of motion only. D37 leaves aperture calibration and specimen inference open.

The [TF57 figure](reports/active-benchmarks.md#tf57-gradient-summary) and standalone perspective comparison are in `results/strain_gradient/tf57-strain-v2/`. D36 illustrates heights using the central 80% of valid intensity for scans 1.1, 6.1 and 11.1. All v1 numerical results matched and six tests passed. D35 uses the diffracted path (347.332 mm), superseding the direct obx approximation below. The measured magnitude is 83.3% of prediction. Review motor origins, camera orientation, angular acceptance and CRL distance before adopting a correction.

The Stage 0B.4 checkpoint is tagged stage-0b4. The local annotated tag `initial-promotion` marks the pre-rebuild commit. Keep baseline-pre-consolidation at 4f1dd08.

The [active layout](REPOSITORY_LAYOUT.md) starts with the TF57 8.1 reader and inspection example. Historical sources and reports are pinned to the published checkpoint. Existing private products moved under data/legacy-stage-0b4/ at their original relative paths. The historical darfix workspace is read-only for Codex.

Both [local environments](../SETUP.md) use CPython 3.11.15. In [0B.4](audits/stage-0b4.md), all eight checks passed. The TF57 replay began with binned scans and reproduced the sparse scans, moments and sweep outputs. The independent registration refit and the S05 support and path replays also passed. Only cosine rounding in the registration metrics differed, by at most 5.56e−16. All 302 preserved numerical inputs still match their observed hashes. Preserve the ignored .dfxm/stage-0b4/run-v1 evidence and the earlier 0B.3 replay.

Use the audit to assess the scope and limits of the checkpoint. Recovery access requires explicit permission. Deletion requires a unique-file audit and separate approval. Later scientific stages await release.

The [active benchmarks](reports/active-benchmarks.md) reproduced S05 support for 1,168 of 1,354 eligible secondaries and the historical TF57 and midlayer strain slopes. A centered thin-aperture estimate gives 4.390 µε per saved pixel in magnitude, compared with 3.478 for the TF57 slope. The sign and actual pupil distance still need calibration. The requested TF57 redo 8.1 μ–φ mosaicity PNG with Darfix's HSV key is complete at the selected ccmth. Local figures, summaries and logs are in results/strain_gradient/active-benchmarks-v1/. Six focused tests passed. The original darfix tree remains read-only and retained beyond 0B.4.

## Scientific context

The long-term question is whether differences in stored energy help explain subgrain boundary migration during thermal treatment. First, can tracking weaker β 110 populations improve both accuracy and coverage in ex situ CuAlMn projections? Compare whole-distribution COM, dominant integral and linked observations on common and added support. Changing weights between two fixed peaks can move the COM. A switch in dominance can create a jump. Neither effect alone establishes lattice curvature. Keep measured profiles, native DARLING detections, both ranks, ambiguous links and unlinked detections. Distinguish a measured peak, a proposed population and a physical subgrain.

- **Benchmark.** Use the 2× projection and 48 complete sections in measured samz order. Fitted inclination helped on reserved angles. Keep layers 0–15 separate for diagnostics. The provisional 0.5 µm sheet width and roughly 5 µm spacing leave gaps. A missed match can reflect sampling.
- **[Historical evidence](reports/README.md).** S05 found layer support for 1,168 of 1,354 eligible secondaries (86.3%) using sampled height to define the primary. Of 37 blend candidates, 11 passed the strict path test and three also passed both shape checks. These results leave depth, physical contact and phase fraction unresolved.
- **[PolyProc2](INTEROPERABILITY.md).** Retain one result per observation. HDF5 exchange remains a draft. Validate a ray-based projection operator before using the shared GND solver. Test relative stored-energy rankings at matched resolution. Distinguish visibility loss from physical consumption during heating.
