# Stage 3C · Can two projection profiles be followed through a merger?

**Yes for stable, separately observed shapes in these fixtures. No reliable physical identification follows from a successful fit alone.** Keep DARLING and 6σ as the experimental baseline. Recommend a small, blinded S05 feasibility review only after owner release. Preserve model alternatives and mark asymmetric shoulders and possible drift as ambiguous. Defer quantitative gradients and automatic splitting.

[Cube recovery](../../results/synthetic/3c-v1/score-v2/figures-v2/cube.png) · [Failure controls](../../results/synthetic/3c-v1/score-v2/figures-v2/failures.png) · [Reproduction and schema](../../experiments/README.md#stage-3c)

## 3C.1 · What survived before thresholding?

Reviewed [D20–D23](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/roadmap.md) and reused the archived threshold and ranking studies. D21 matched 1,168/1,354 eligible secondaries at 4×4. Of 2,249 extra 3σ maxima in D22, 2,013 occupied one cell and background resampling suggested about 1,721 background-like additions. Only 73 new maxima became eligible, with 34 matches. Another 545 old apexes gained eligibility. Ranking AUC fell from 0.805 to 0.570 for the new secondaries. D23's stricter continuity tests retained only 11/37 paths. Neighboring observations can suggest candidates without establishing identity.

Reconstructed signed TF57 8.1 and layer 24–36 strips from hash-checked local raw arrays. Average saved pixels first (1×1 already hardware binned). Subtract the per-frame median over saved columns [32,160) and [864,992), then each site's median over every seventh angular frame in stored order. Pooled signed side-cell standard deviations reproduce all 42 D20 values within 1e−10 counts. Layer σ below is median [range]. Tail frequencies are pooled cells per million on each scan's own σ scale.

| Scan | Bin | σ in mean counts | ≥3σ | ≤−3σ | ≥4σ | ≥6σ |
|---|---|---:|---:|---:|---:|---:|
| Projection | 1 | 6.927 | 1922 | 224 | 151 | 2.98 |
| Projection | 2 | 3.711 | 1167 | 209 | 51 | 0.48 |
| Projection | 4 | 1.926 | 909 | 438 | 19 | 1.91 |
| Layers | 1 | 6.357 [6.312–8.068] | 2921 | 436 | 260 | 4.35 |
| Layers | 2 | 3.448 [3.425–4.358] | 1814 | 453 | 100 | 1.00 |
| Layers | 4 | 1.800 [1.789–2.409] | 1439 | 732 | 49 | 1.73 |

The projection 6σ cuts are 41.56, 22.27 and 11.55 counts. Averaging reduces noise more slowly than exact inverse bin width. Side distributions are asymmetric with extreme positive tails. At 4×4 projection, scaled MAD is 1.761 and removing just the 267σ excursion gives RMS 1.790. Side cells may include stray signal. These strips lack matched bright repeats to separate signal-dependent variance from real spatial variation. No photon-noise law was assumed.

## 3C.2 · Blind experiment

Replayed the [3A and 3B.2 slab](s05-interface.md) and [3B.5 cube](grain-cube.md). Independent nearest-seed sampling every 0.002 µm in beam depth on 31 rays agreed within 0.0021 µm of analytic path lengths. At U = 0, G0 contributes 31.547 µm and G9 is absent. Across U = 16–30 µm at 0.5 µm steps, G0 is absent and G9 contributes at least 29.87 µm. At U = 8, lengths are 23.011 and 12.651 µm. The isolated sum gives one native maximum, the whole five-grain ray gives four.

The owner-informed cube window is −2 to 30 µm. This tests continuation given useful flanks. It does not test automatic window discovery. The estimator sees only ordered signed projections in σ units, the actual 41×40 (φ, μ) grid, valid mask and detection cut. Eight sites per end supply separate empirical DARLING domains. Exclude both ends from scoring. Preserve all other populations, labels and weak cells. The slab uses its 1,443-cell common mask. No grain IDs, exact profiles, input centers, chord lengths, depths or layers enter the estimator. A separate oracle fits the two original profiles on identical cells after inference. Its advantage applies to stationary shapes.

For each row, add whole 4×4 projection background traces drawn without replacement from 320 sites. Use eight paired permutations across cases and cuts. Brightest noiseless row cell is 12σ or 35σ. For context, the 4×4 P05 maximum is 64.5σ. The simulations stress weaker observations. They reuse backgrounds, share source profiles and omit spatial noise correlation between successive sites. The largest excursion in fitted windows was 4.43σ. Extreme-outlier robustness remains untested.

Fit signed values including those below threshold. Require a detected cell in the angular window. Four interleaved angular folds test prediction independently of each fold's coefficient and variant fit. Mean held-out squared error sums at 35σ were as follows. Compare within rows because window sizes differ.

| Fixture | Single | Flexible single | Fixed pair | Movable pair |
|---|---:|---:|---:|---:|
| Close | 285 | 309 | 56 | 68 |
| Cube | 839 | 387 | 63 | 65 |
| Single shoulder | 125 | 151 | 109 | 119 |
| Genuine drift | 326 | 298 | 103 | 105 |

The same folds select models. These gains are diagnostics with heuristic margins, without calibrated significance. An incomplete set of single shapes can favor an incorrect pair.

## 3C.3 · Recovery and failures

Counts are site × replay, conditional on two nonzero contributions. A native pair requires two unique linked DARLING domains of at least three cells each. These counts differ from raw maxima. At 35σ and a 6σ cut all linked sites also passed decomposition. Errors average over accepted pairs only. Center error is mean Euclidean distance to each sampled noiseless centroid. Signal error is the sum of absolute contribution errors divided by true pair total.

| Case | Total | Linked | Blind | Added | Center ° | Signal error | Blind at 12σ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Close | 312 | 4 | 259 | 255 | .0027 | 4.1% | 93 |
| Resolved | 312 | 85 | 275 | 190 | .0007 | 2.8% | 169 |
| Wide | 312 | 158 | 278 | 120 | .0014 | 2.8% | 191 |
| B translated seven μ cells | 312 | 4 | 255 | 251 | .0035 | 4.4% | 107 |
| B yield ×½ | 312 | 0 | 223 | 223 | .0029 | 7.1% | 11 |
| B yield ×2 | 312 | 3 | 257 | 254 | .0026 | 4.3% | 49 |
| Close with drift | 312 | 4 | 206 | 202 | .0136 | 6.6% | 68 |
| Cube | 200 | 1 | 186 | 185 | .0034 | 3.4% | 165 |

- **Cube at U = 8.** Both levels recovered the pair in 8/8 trials. At 35σ, median integrated contributions in unit-yield equivalents were 22.50 [21.20–23.23] and 12.50 [11.62–13.03]. Mean fitted μ values were 12.6477° and 12.9138°. At 12σ medians fell to 20.71 and 12.51. Ranges reflect replay variability only. At 35σ, 13 mixed sites were ambiguous and one favored a single. The oracle's signal error over all mixed cube sites was 1.9%.
- **Common versus added.** On the wide pair's 158 common sites, linked and blind center errors were .0110° and .0012°, signal errors 13.4% and 2.9%. The 120 added sites gave .0018° and 2.7%. On the close pair's 255 added sites, dominant-center errors were .0600° for thresholded whole-map COM, .0367° for largest DARLING integral, .0374° for tallest sample and .0027° for decomposition, excluding true ties. Blind and oracle signal errors were 4.1% and 3.8%. Only four common sites limit the close-pair comparison. See [Henningsson et al.](../literature/Henningsson2026Riso.pdf), PDF pp. 6–7, and [installed behavior](s05-interface.md).
- **Threshold sensitivity.** At 12σ, 6σ detection missed 53 close sites, left 99 ambiguous and favored a single on 67. Lowering to 3σ raised blind coverage from 93 to 134. At 35σ it left blind coverage at 259 and raised linked coverage from 4 to 60. The two fits use the same signed cells. Only detection and native labeling change.
- **Rank and continuity.** At 35σ the close pair has a true tie at x = 0. Blind switches ranged from −0.07 to +0.30 µm. Three of eight rows had disconnected support. Integral and height each gave seven unique switches at +1.25 to +1.75 µm and one competing case. For half yield, equal signal moves to +3.33 µm with one competing blind result. Doubling yield moves it to −3.33 µm. Do not infer boundary position without a yield assumption.
- **False splitting.** At 35σ, zero splits in 360 pure and 360 broadened observations, but 176/360 false pairs and 165 ambiguous decisions for a single skewed profile. At 12σ just 1/360 shoulders split, while 159/360 broadened observations failed detection. Higher signal exposes shape mismatch.
- **Gradients.** On stationary close pairs the mean adjacent dominant change was .0296°/µm for COM and .0392°/µm for integral. Tracked A was flat on accepted sites. When both populations genuinely drifted, only 7/206 accepted fits selected displacement. The recovered A slope averaged .00008°/µm against .0040°/µm on matched support. Suppression of apparent jumps alone is insufficient evidence of accuracy.

**Review boundary.** A future 4A pilot should freeze flanks and reserve other regions for prediction, require a more credible asymmetric-single comparison and test displacement recovery before interpreting centers. Leave unresolved outcomes intact. No experimental decomposition, production convention change or 4A release.

All 57 tests passed including six new checks. Saved predictions plus residuals reproduced 21,600 threshold-specific records within 4e−15 σ. SciPy NNLS agreed on residual norms for four alternatives at site index 20 across every trial within 8e−15 σ. Parent hashes and masks checked. Results remain private and local.
