# B4 · Following DARLING peaks across neighboring TF57 pixels

**2026-12-16 · TF57 redo 8.1 · Local pilot for review**  
[Roadmap and D15](../roadmap.md) · [B1–B3 panel](../tf57_peaks/README.md) · [Dictionary](../glossary.md)

[Two neighboring pixels](neighbors.png) · [One ambiguous match](ambiguity.png) · [Spatial maps around P01](spatial.png) · [Synthetic stress tests](stress_tests.png)

**Recommendation.** Retain every native DARLING observation and use the screened links as provisional evidence of continuity. Keep uncertain alternatives available for review. Missing shoulders are accepted under D15. The analysis uses no Gaussian splitting, manual peak merging, layer data, row gain or depth information.

## What the example shows

P01 at column 89, row 85 and P02 at column 90, row 85 each contain seven DARLING detections. Numbers in the plots follow increasing φ within each pixel. They do not encode brightness or cross-pixel identity.

| P01 → P02 | Center distance | Result |
|---|---:|---|
| 1 → 1 | 0.039° | Kept |
| 2 → 2 | 0.031° | Kept |
| 5 → 4 | 0.054° | Kept |
| 4 → 3 | 0.122° | Both methods favor it, but another nearby detection competes |
| 4 → 5 | 0.159° | Alternative with indirect support through the next detector row |
| 6 → 7 | 0.072° | Combining the candidate groups would assign more than one detection to the same pixel |

The 4 → 5 route passes through detection 6 at (89, 86) and detection 5 at (90, 86). Each of those three links passes the screen. The link straight across the top remains undecided. An indirect path can form a provisional group even when a direct link is disputed. The [four-panel figure](ambiguity.png) shows why the distinction matters.

Six P01 detections continue in at least one direction. Their provisional groups contain 67, 138, 42, 27, 33 and 14 detector bins for local detections 1, 2, 4, 5, 6 and 7, respectively. Detection 3 still has 200.125 counts and remains isolated. The [spatial maps](spatial.png) use one common intensity scale. Group sizes depend on the boundaries of the sampled windows.

## Measured evidence

The sample comprises 13 × 13 windows around all 12 B1 anchors, with overlaps counted once. Of 1,765 bins, 1,565 have signal. All 9,016 detections were kept, including 3,759 with fewer than three assigned angular samples and 96 touching the edge of the φ–μ grid. The 65 original panel detections match B3 exactly. Full-field processing has not been performed.

| Quantity | Result |
|---|---:|
| Horizontal and vertical neighbor pairs | 3,279 |
| Candidate detection pairs before screening | 123,255 |
| Direct assignments | 12,747 |
| Assignments using surrounding pixels | 12,751 |
| Proposals common to both | 12,622 |
| Links kept after the revised checks | 5,999 |
| Provisional groups of at least two detections | 348 |
| Detections in these groups | 4,660 |
| Fraction of retained counts in these groups | 86.04% |
| Detections left unlinked and still in the catalog | 4,356 |

Of the 5,959 retained links where both endpoints had multiple detections, **3,424 changed rank by integrated brightness and 1,172 moved into or out of first place**. Ranks are computed separately at each pixel. These are link counts, so one observation can contribute in multiple directions. A strongest-only map can lose the continuation of a weaker signal.

The largest group spans 163 bins. At 506 adjacent detection pairs the endpoints are in the same group through an indirect path but the direct link was withheld. Read the individual links before treating two neighbors as a continuation. The 86.04% figure is a fraction of retained intensity in this sample. It provides no estimate of phase fraction, volume coverage or identity accuracy. Weak features are deliberately underrepresented in the screened groups.

## How linking works

1. **Detect independently.** Run native DARLING 2.0.0 on each pixel’s 41 × 40 φ–μ signal at 8.1. Reuse the B1 cut of 12 counts, measured angles and 4 × 4 detector binning. Request the actual number of labels at each bin, without smoothing or a strongest-peak limit. Keep stable IDs and each label’s assigned angular samples.
2. **Direct assignment.** For each rightward or downward neighbor pair, minimize the summed Euclidean center distances in (φ, μ), in degrees. Use a one-to-one linear assignment with unmatched endpoints allowed. One unmatched pair costs 0.22°, equivalent to 0.11° per unmatched end. Distances beyond 0.25° are ineligible. The margin is the increase in optimal total cost when the chosen link is forbidden. Close alternatives remain in the table.
3. **Spatial prediction.** Take the observed angular step across a proposed link. Compare it with the independent incoming step immediately before the link and outgoing step immediately after it along the same detector axis, where available. Only use reference links with a margin of at least 0.03°. The contextual cost is 35% center distance plus 65% mean difference from these reference steps. When neither step exists, this proposal defaults to direct distance. Solve the assignment again. Brightness never enters either cost.
4. **Screen for ambiguity.** Require both methods to agree and both assignment margins to reach 0.03°. Flag a possible split or merge if a direct match leaves an extra unmatched center within 0.16° of its opposite endpoint. Record the competing branch. The flags are geometric hints and do not establish a physical event. Exclude those proposals, angular-edge detections and detections supported by fewer than three samples from automatic grouping. The readings remain available.
5. **Require local evidence in revision 2.** Require at least one usable reference step and a mean step difference no greater than 0.10°, roughly one motor increment. This deliberately leaves some genuine changes open. Thresholds are exploratory. The first revision is saved separately.
6. **Group reversibly.** Consider eligible edges from largest to smallest minimum assignment margin. Combine connected sets only if the union contains no duplicate detector pixel. A group is labeled by its smallest member ID and can change with the linking parameters. Detection IDs remain fixed. No peak centers, weights or memberships within a detector pixel are altered.

On the measured data, traversing a detector square right then down or down then right ended on different detections in 126 of 4,354 comparable direct paths and 117 of 4,346 contextual paths. The small change does not establish that spatial prediction wins in general. The screened graph excludes such conflicts by construction. Repeating the screening with unmatched-pair costs 0.17° and 0.25° retained 5,884 of the 5,999 nominal links at **both** settings. This checks parameter sensitivity, with no independent measured identity labels.

## What failed in the controls

The first tests (local only) found incorrect continuations at a 0.13° jump and links between blended observations at a crossing. Revision 2 adds the reference-step and step-change checks above. The fresh tests (local only) use 16 new realizations per case, alternating horizontal and vertical strips. These are additional noise and grid-offset realizations of designed scenarios. They are not independent specimen measurements.

Synthetic 10-bin strips use Gaussian spots on the saved measured grid, 1.9-count noise, eighth-count rounding and the same 12-count cut. Every strip passes through DARLING. For scoring only, one-to-one center matches within 0.085° identify known generating peaks. Unidentified detections cannot count as correct. The figures below refer to the central boundary.

| Fresh case | Revision 2 result | Interpretation |
|---|---|---|
| Two peaks reverse brightness | 32/32 correct continuations | Ranking does not determine the assignment |
| Crossing or turn back | 0/32 central links kept | The two identity histories generate identical observations |
| One becomes two, or two become one | 0/16 links per case | Avoid forcing one identity through a branch |
| Missing pixel | No bridging | No inference across a gap |
| A new identity after a 0.13° jump | 0/16 linked | Correct abstention in these trials |
| Same identity after the same 0.13° step | 0/16 linked | All 16 true continuations lost |
| A new identity after a 0.06° jump | 16/16 linked | All 16 false continuations survived |

At the crossing, direct assignment correctly followed 0 of 32 possible central continuations and spatial prediction correctly followed 18. Relabeling those *same images* as a turn back reverses the two scores. This demonstrates the risk of choosing an identity from smoothness alone. There is no universal angular cutoff that distinguishes a small discontinuity from genuine motion.

## Files and checks

- Native HDF5 (local only) stores measured centers, covariance, sampled maximum, assigned totals, support and flags. Use analyzed to tell empty bins from unexamined bins. The pixel_offsets array indexes peaks in row-major order. Per-detection assignment_offsets index angular_index and assigned_counts.
- **Screened HDF5 (local only)** is the revision 2 result. The candidates table contains every neighboring pair. Fields a and b index the native peak table. parent_id and candidate_id refer to stable detections. step is 1 across columns and 256 down rows. direct and context are independent proposal flags. retained is the final link flag. A margin is undefined for an unselected proposal. The reason field gives the first applicable screen result. See the separate flags for overlapping reasons. group_id and group_size align with the native peak table. Singletons have size one.
- Group membership CSV (local only) lists all original detections. Review CSV (local only) contains the 16,417 pairs within the 0.25° gate, including alternatives and flags. Revision 2 summary (local only), revision 1 associations (local only) and initial summary (local only) retain the audit trail.
- Read-back checks (local only) verify all 34,960 nonzero angular samples against the original sparse input, all 65 B3 anchor detections, one-to-one assignments, separate detection IDs, and at most one detection per pixel in each connected group. All four figures passed PNG checks.
- To reproduce with the project DARLING environment and local caches, place the Python sources in a fresh sibling directory at the project root and run [extract.py](extract.py), [link.py](link.py), [validation.py](validation.py), [screen.py](screen.py), [examples.py](examples.py), [control_plot.py](control_plot.py) and [audit.py](audit.py) in order. Outputs use exclusive creation.

**Review point.** Keep the current associations as hypotheses. Before extending to the full detector, decide whether to retain the stricter screen for high-confidence candidates or examine more ambiguous branches. No layer matching, depth assignment or α estimation was run.

