# DFXMproj2layer

Does tracking multiple diffraction populations improve the accuracy and representativeness of quantitative microstructure measurements from dark-field X-ray microscopy (DFXM) projections? We study the BCC β matrix of CuAlMn shape-memory alloy through the 110 reflection. This experiment has no high-energy diffraction microscopy (HEDM) data.

The ex situ benchmark pairs TF57 redo 8.1 with 48 measured 2× layers. The first comparison is between whole-distribution centers, one dominant peak and tracked populations. Tests address boundary location, population overlap and eventually lattice curvature. Conditional depth associations can help with these tests. A single projection cannot generally establish unique depth.

The longer-term questions concern deformation around FCC α precipitates, the evolution of stored energy during precipitation, dissolution and recovery, and whether differences in population-resolved geometrically necessary dislocation (GND) density help explain subgrain-boundary migration and population consumption. In situ interpretation depends on the ex situ validation.

**Start here** · [Handoff](docs/HANDOFF.md) · [Scientific roadmap](docs/ROADMAP.md) · [Evidence guide](docs/reports/README.md) · [Literature](docs/LITERATURE.md)

[Projection and layer overview](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_slices/overview.png) · [Peak assignments](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_review/climb.png) · [Paths through consecutive layers](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_connect/paths.png)

## Explore the results

[4C.5 all-layer S05 reconstruction and figures](docs/reports/s05-all.md)

[Launch the experimental S05 workbench](S05.cmd) · [Constraint diagram](experiments/workbench/s05-constraints.svg) · [Layer priors and PCT](docs/reports/s05-sudoku.md)

[Launch the synthetic Sudoku workbench](Sudoku.cmd) · [Controls, linked layer geometry and model limits](docs/reports/sudoku-workbench.md)

| Question | Analysis |
| --- | --- |
| How was the TF57 scan reconstructed? | [DARLING workflow](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57/README.md) and [strain gradient report](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/gradient_report/CuAlMn_strain_gradient.pdf) |
| How are the layer and projection coordinates related? | [Geometry and registration](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/geometry/WORKFLOW.md) and [forward model](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_match/full/FINDINGS.md) |
| Which peaks are lost when only one is retained? | [Peak detection](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_peaks/README.md), [spatial links](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_links/README.md) and [ten projection slices](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/tf57_slices/README.md) |
| Can one measured peak contain several layer contributions? | [S05 examples](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_hidden/README.md) and [noise and merging tests](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_review/README.md) |
| Could those contributions come from the same crystallite? | [Three-dimensional connectivity](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_connect/README.md) |

The S05 pilot identified 37 measured peaks with possible blends. Eleven had a short path through neighboring layer peaks under the stricter angular criterion. Three also passed both projection shape checks. These results suggest continuity in the measured reflection. They do not uniquely establish crystallite identity.

## Using the code

See [Windows and VS Code setup](SETUP.md) for separate DARLING and Darfix environments. Active entry points live in experiments/, reusable readers in src/ and focused checks in tests/. Start with the [repository layout](docs/REPOSITORY_LAYOUT.md) and the [TF57 8.1 example](examples/README.md).

The published Stage 0B.4 snapshot holds the historical scripts, reports and figures. Private inputs and local outputs belong under data/ and results/.

[Data model](docs/DATA_MODEL.md) · [PolyProc2 exchange](docs/INTEROPERABILITY.md) · [Decisions](docs/DECISIONS.md) · [Glossary](docs/GLOSSARY.md) · [Working agreement](AGENTS.md) · [Progress log](roadmap.md)
