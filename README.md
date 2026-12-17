# DFXMproj2layer

How much depth information survives a dark-field X-ray microscopy (DFXM) projection? This project compares the angular peaks in a CuAlMn projection with measurements from individual layers of the same specimen.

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

[Roadmap](roadmap.md) · [Decision history](decisions.md) · [Glossary](glossary.md)
