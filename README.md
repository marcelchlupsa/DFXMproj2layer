# DFXMproj2layer

Does tracking multiple diffraction populations improve the accuracy and representativeness of quantitative microstructure measurements from dark-field X-ray microscopy (DFXM) projections? We study the BCC β matrix of CuAlMn shape-memory alloy through the 110 reflection, in parallel with high-energy diffraction microscopy (HEDM).

The ex situ benchmark pairs TF57 redo 8.1 with 48 measured 2× layers. The first comparison is between whole-distribution centers, one dominant peak and tracked populations. Tests address boundary location, population overlap and eventually lattice curvature. Conditional depth associations can help with these tests. A single projection cannot generally establish unique depth.

The longer-term questions concern deformation around FCC α precipitates, the evolution of stored energy during precipitation, dissolution and recovery, and whether differences in population-resolved geometrically necessary dislocation (GND) density help explain subgrain-boundary migration and population consumption. In situ interpretation depends on the ex situ validation.

**Start here** · [Handoff](docs/HANDOFF.md) · [Scientific roadmap](docs/ROADMAP.md) · [Evidence guide](docs/reports/README.md) · [Literature](docs/LITERATURE.md)

[Projection and layer overview](tf57_slices/overview.png) · [Peak assignments](s05_review/climb.png) · [Paths through consecutive layers](s05_connect/paths.png)

## Explore the results

| Question | Analysis |
| --- | --- |
| How was the TF57 scan reconstructed? | [DARLING workflow](tf57/README.md) and [strain gradient report](gradient_report/CuAlMn_strain_gradient.pdf) |
| How are the layer and projection coordinates related? | [Geometry and registration](tf57_match/geometry/WORKFLOW.md) and [forward model](tf57_match/full/FINDINGS.md) |
| Which peaks are lost when only one is retained? | [Peak detection](tf57_peaks/README.md), [spatial links](tf57_links/README.md) and [ten projection slices](tf57_slices/README.md) |
| Can one measured peak contain several layer contributions? | [S05 examples](s05_hidden/README.md) and [noise and merging tests](s05_review/README.md) |
| Could those contributions come from the same crystallite? | [Three-dimensional connectivity](s05_connect/README.md) |

The S05 pilot identified 37 measured peaks with possible blends. Eleven had a short path through neighboring layer peaks under the stricter angular criterion. Three also passed both projection shape checks. These results suggest continuity in the measured reflection. They do not uniquely establish crystallite identity.

## Using the code

See [Windows and VS Code setup](SETUP.md) for separate DARLING and Darfix environments. The analysis scripts are experiment-specific and use relative paths to intermediate files. The project notes document acquisition settings, assumptions, and the order of the analyses.

This public snapshot contains Python scripts, environment setup, reports and derived figures. Raw detector images, acquisition metadata tables, numerical results, local environments and caches are excluded. Reproducing the computations requires the corresponding scan files and intermediate products. References marked “local only” identify omitted files. Scripts with a default acquisition path use `data/CuAlMn_nov2025_remount` relative to the working directory.

[Data model](docs/DATA_MODEL.md) · [PolyProc2 exchange](docs/INTEROPERABILITY.md) · [Decisions](docs/DECISIONS.md) · [Glossary](docs/GLOSSARY.md) · [Working agreement](AGENTS.md) · [Historical A–C log](roadmap.md)
