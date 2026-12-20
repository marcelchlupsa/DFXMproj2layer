# 4C.4e.2 · Projected angular populations before depth assignment

**Proceed to a bounded 4C.4f.1 prototype after owner release.** The multi-peak maps recover much of the overlapping projection. They cannot be hard identity constraints. On empirical inclined staggered plates at 4×4, 6σ, the baseline tracked **3398/3669 primary (92.6%) and 5011/6847 secondary sites (73.2%)**. It recovered all parents at only 1621/3104 overlapping pixels. The close G0/G9 pair merged even without noise. Keep independent observations, alternatives and unassigned material.

[Overlapping masks and errors](../../results/synthetic/4c4e2-v2/masks.png) · [G0/G9 bridge](../../results/synthetic/4c4e2-v2/bridge.png) · [Native fragmentation](../../results/synthetic/4c4e2-v2/fragments.png) · [Link examples](../../results/synthetic/4c4e2-v2/links.png) · [Directions](../../results/synthetic/4c4e2-v2/directions.png) · [Intensity](../../results/synthetic/4c4e2-v2/intensity.png)

## Recovery

Use the [frozen B projections](sudoku-benchmarks.md), including clean and empirical observations. All 44 baseline catalogs reproduced track and link decisions exactly. Only the ten development routes in the [revised manifest](observation-audit.md) saw five fixed alternatives. All other runs are descriptive baseline checks. No optimization, fresh noise or use of reserved cases for rule selection. The matched sphere and coarse staggered 3σ remain prospective reserves. Their published baseline scores preclude claiming a new blind test.

| Empirical 4×4, 6σ | Matched peaks / true parent sites | Tracked | Tracks | Weighted / equal-parent IoU | All parents recovered at overlaps |
|---|---:|---:|---:|---:|---:|
| β cylinder | 8938 / 10684 | 8777 | 17 | .813 / .778 | 1759 / 3128 |
| Full plates | 8214 / 10346 | 8066 | 16 | .772 / .738 | 1458 / 3060 |
| Inclined staggered | 8558 / 10516 | 8409 | 16 | .792 / .758 | 1621 / 3104 |
| 10 µm spheres | 8621 / 10491 | 8472 | 16 | .799 / .762 | 1695 / 3128 |
| 8 µm spheres | 8500 / 10478 | 8350 | 17 | .789 / .751 | 1616 / 3128 |
| Inclined or mirror | 2220 / 2288 | 2220 | 2 | .970 / .970 | 712 / 780 |
| Weak central crop | 936 / 936 | 936 | 2 | 1 / 1 | 468 / 468 |

Staggered peak precision was 8558/8590 (32 unmatched including one duplicate), recall 81.4% (1958 missed), with .0048° median and .0206° P95 angular error. Dominant eligible integral alone matched 3275 primaries and 98 secondaries. Among short paths below 5 µm, 204/2080 were tracked. At separations below .4° it was 35/182. Total track precision was .979, recall .800 and Dice .880. Fourteen of 15 parents reached .50 IoU. G0 had zero, including all 149 detected sites of 258 true. G9 had 763 inferred versus 723 true, with only 584 correct. G13 reached .874. The mean boundary distance over 14 matched masks was 2.39 µm. Empty predictions have undefined boundary error.

| Staggered | Clean / empirical tracked fraction | Empirical primary / secondary | Tracks | Mean matched boundary error |
|---|---:|---:|---:|---:|
| 4×4 6σ | .794 / .800 | 3398 / 5011 | 16 | 2.39 µm |
| 4×4 3σ | .846 / .852 | 3457 / 5499 | 67 | 2.82 µm |
| 1×1 6σ | .545 / .570 | 48357 / 41197 | 994 | 6.39 µm |
| 1×1 3σ | .759 / .774 | 53143 / 68386 | 3720 | 3.53 µm |

Native denominators are 56,465 primary and 100,644 secondary. The finer grid resolves small islands, including five correct sites on the native 3σ track paired with G0. It gave no overall localization advantage. Only 13 of 21,934 sub-5 µm contributions survived identity matching there. Clean grids had just 14 tracks each. Paired empirical noise can promote borderline detections while adding fragments. The observations share signal and noise structure across cases.

## Link quality and failure mechanism

| Empirical staggered | Correct / accepted | Possible with both endpoints matched | All true links | Distinct wrong / unattributed |
|---|---:|---:|---:|---:|
| 4×4 6σ U | 8086 / 8121 | 8086 | 10000 | 0 / 35 |
| 4×4 6σ v | 8142 / 8179 | 8142 | 10068 | 0 / 37 |
| 1×1 3σ U | 119933 / 120737 | 121567 | 155082 | 5 / 799 |
| 1×1 3σ v | 120107 / 120929 | 121735 | 155343 | 5 / 817 |

Precision counts every accepted edge in its denominator. Recall conditional on identified endpoints is 100% coarse and 98.66% native. Against all true neighboring memberships it falls to about 81% and 77%. At a common 1.839 µm span, matched endpoints shared a track 100% in both coarse directions versus 98.85% U and 98.84% v over four native steps. A detour may connect the endpoints.

In the coarse [shortest accepted path](../../results/synthetic/4c4e2-v2/bridge.csv), µ moves from 12.7303° through 12.7713°, 12.7794°, 12.7976° to 12.8301° at U = .920 µm. Three intermediate profiles have no eligible parent match within .10°. Smooth local movement permits a false global merger without a directly confirmed wrong edge. Every coarse association loss was G0 joining G9. Native 3σ spread G0 over 59 tracks. Of 3765 detected but lost memberships, 2167 joined G9 and 1598 went to unmatched tracks. All 15 parents fragmented at least once, none into two fragments each reaching 5% of true area. One track materially merged two parents (each ≥5% of its area). Merger dominated the lost identity area. Fragmentation dominated track count.

**Keep reciprocal angular proximity and a permissive profile test.** Within .15° on native empirical staggered development data, correct endpoint identity was 98.8% of 245382 reciprocal candidates and 11.3% of 7268 others. Below .03° distance, 99.7% of 182249 candidates were confirmed, versus 24.3% of 8181 at .10–.15°. Cosine ≥.9 gave 99.6% of 162726. Small collinear angular second differences (<.04°) gave 99.6% of 181844. Absolute log integral change <.25 gave 99.3% of 209142, versus 43.5% of 9526 at .7–1.5. Width difference <.015° gave 98.8% of 190068. These correlated, marginal diagnostics include unidentifiable endpoints as unconfirmed. Uniform signatures and the .10° scoring gate favor angular proximity. No independent predictor ranking follows.

| Native 3σ development rule | U precision / conditional recall | Weighted IoU | Tracks |
|---|---:|---:|---:|
| Existing reciprocal .10°, cosine ≥.30 | .993 / .987 | .766 | 3720 |
| Drop cosine floor | .993 / .988 | .767 | 3567 |
| Raise gap to .15° | .992 / .991 | .767 | 3367 |
| Raise cosine to .80 | .996 / .854 | .676 | 16589 |
| Permit nonreciprocal | .993 / .988 | .766 | 3719 |
| Extend to .15° with continuation and width support | .993 / .987 | .766 | 3703 |

The supported variant requires an extra collinear baseline candidate, vector second difference ≤.08° and radial RMS width change ≤.06° for jumps above .10°. No variant eliminated the merger. Loosening the gate doubled confirmed U errors to ten. A strict cosine reduced coarse cylinder and full-plate IoU to .798 and .749. Use persistence, changes of intensity, width and angular slope as confidence evidence. Preserve possible terminations and genuine gradients. An eight-site synthetic ramp retained .020°/µm through rank-independent intensity changes. This tests linkage given measured centers. The uniform benchmarks cannot validate gradient extraction or GND.

## Intensity and depth implications

For 8409 correctly tracked coarse staggered memberships, mean absolute path error fell from 3.34 µm (6/6) to 1.51 (unique lower support) and .34 (signed). Total absolute matched-map error divided by total true path, including missing support, was .205, .119 and .063. Mean absolute fraction error at multicomponent sites was .0366, .0260 and .0210. The denominator includes all eligible counts, even those in unpaired tracks. Missing inferred contributions count as zero in these map losses only. Unmatched track amounts are reported separately. Wrongly attributed G0 intensity persists in every G9 estimate. Keep the [close-peak safeguards](observation-audit.md). These estimates assume common calibrated yield and unchanged attenuation.

The coarse footprint paths sum to 173133 µm across sites. Detection lost 3789 µm, track identity another 2210 µm. The [same-sample audit](../../results/synthetic/4c4e2-v2/hybrid_overlap.csv) compares the frozen hybrid with the new scoring crosswalk, without modifying predictions.

| Sampled β condition | Cells | Correct | Wrong | Competing | Unresolved |
|---|---:|---:|---:|---:|---:|
| No compatible observation | 5272 | 0 | 1849 | 10 | 3413 |
| Compatible, lost track identity | 3483 | 0 | 542 | 0 | 2941 |
| Correct projected track available | 256394 | 90634 | 59159 | 14893 | 91708 |

Thus 98.0% angular compatibility and 96.7% correct track availability coexist with 34.2% correct hybrid assignment. About 95% of noncorrect cells already had a correct projected track available. This is a descriptive intersection. Propagation can amplify local errors, and the historical hybrid never received the scoring crosswalk. No causal depth-error fraction is identified. The weak crop gives perfect projected masks and zero historical depth coverage. Mirror order leaves tracks and hybrid assignments exactly unchanged. See the [solver proposal](../ROADMAP.md#4c4f1--configurable-support-and-two-population-length-constraints).

## Scoring and reuse

- Use B’s continuous footprint-integrated length above 1e−8 µm, above floating cancellation and far below the .625 µm depth sampling. Site order is v-major with U fastest. Center-ray and ideal isolated apex above cut are separate denominators. Coarse staggered tracked 8409/9693 center and 8407/8790 ideal sites versus 8409/10516 footprint memberships. Ideal apex ignores merging and eligibility. The primary is the largest true length, first ID for exact ties.
- [Projection](../../src/dfxmproj2layer/projected_tracks.py) accepts numerical angles [φ, µ] in degrees, CSR domains, integral, eligibility, ray, shape and angular grid. It reuses the [4B](s05-populations.md) face graph and single-visit union rule. No scorer, source file handle, layer or depth input enters inference. All eligible peaks remain, including singletons. [Scoring](../../src/dfxmproj2layer/projected_scoring.py) counts multiple compatible identities as ambiguous and keeps only the closest duplicate per parent-site. A false positive here is an unmatched eligible observation, potentially a blend.
- Pair masks one-to-one by maximum true-area-weighted IoU. Spatial-only and identity-aware matches are separate. The latter uses correctly identified intersections over full spatial unions. Macro averages the same pairs equally, unmatched truth scores zero. Precision, recall and Dice use correct sites and include unmatched calls globally. Boundary error pools nearest exposed face midpoints in both directions per pair, including field edges. Physical pieces use sampled center-depth support separately. In the staggered case pure spatial piece IoU was .519 and unique-piece consistency .252 across 36 pieces. At 4263 observations the parent crossed multiple projected pieces. Equal angular signatures alone cannot identify the piece. Sphere labels retain B’s parent approximation.
- [Private outputs](../../results/synthetic/4c4e2-v2/summary.csv) include parents, pieces, peaks, links, features and intensity CSVs. In tracks.h5 the case/grid/noise/cut/rule plus track ID indexes integrated counts. Baseline group and edge status reference B inputs by the same path, alternatives store changed arrays. Group position is original observation ID, −1 ineligible. Join ray, angle, profiles, integral, eligible and candidate edges by B row. Edge status 1 accepted, 0 rejected by criteria, −1 duplicate-site conflict. All competitors and tied nearest choices remain accessible. Lower values reference B integrals, signed values reference audit.h5. Scoring crosswalks are separate. The [experimental transfer plan](layer-transfer.md) defines future reference deposits.

Use the [audit environment](observation-audit.md#replay) and fresh output names. The first run stopped on primary indexing before scoring. The corrected v2 completed 94 configurations. All 127 tests passed.

```powershell
$py = '.\.venv-darling\Scripts\python.exe'
& $py -I -B experiments/projected_benchmarks.py 4c4e1-v1 4c4e2-v2
& $py -I -B experiments/review_projected.py 4c4e1-v1 4c4e2-v2
& $py -I -B experiments/check_projected.py 4c4e2-v2
& $py -B -m unittest discover -s tests
```
