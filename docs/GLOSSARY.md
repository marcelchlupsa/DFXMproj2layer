# Scientific terms

See the [TF57 figure dictionary](../glossary.md) for registration, held-out angles and row gain.

| Term | Meaning in this project |
|---|---|
| Acquisition | One recorded scan with hardware, exposure, angular samples and a frame order. |
| Measurement | A named collection of compatible acquisitions for one state, phase, modality, geometry and objective. |
| Detector site | A spatial bin in one native image or section, including its sampling and mask history. |
| Peak observation | One detected angular population at one site, with a label, assigned angular samples and uncertainty evidence. |
| Primary / secondary | Highest ranked / remaining observations at a site. Always state sampled maximum or assigned integral, support mask and tie rule. Ranks can switch. |
| Whole-distribution COM | Intensity-weighted angular mean across the entire measured distribution under the declared preprocessing mask. Can fall between modes. |
| Dominant-peak orientation | Angular center of the selected local peak. State how it was selected. |
| Population-resolved orientation | Center of the observation belonging to a consistently tracked population at this location. The two measured angles constrain only part of the lattice orientation. |
| Tracked diffraction population | A hypothesis linking observations across sites. Two populations can overlap in projection and one may always be secondary. |
| Subgrain hypothesis | A physical interpretation of a population, conditional on spatial and crystallographic evidence. Graph connectivity alone is insufficient. |
| Subgrain boundary | Operational crystallographic interface between supported subgrain hypotheses. Dislocation walls and aggregates are related physical structures requiring separate evidence. |
| GNB / IDB | Geometrically necessary / incidental dislocation boundary. Misorientation magnitude alone cannot establish formation mechanism. |
| Support edge | A limit of detected or accepted signal, possibly due to acceptance, censoring or field of view. |
| Dominance crossover | A change in relative peak rank. Both populations may continue across it. |
| Projected overlap | Region with several compatible populations on the same lines of sight. Report width along a specified direction and distinguish it from layer thickness and physical contact. |
| Layer support | A match under a specified spatial, angular and intensity rule. Unmatched includes unobserved material and missed detections. |
| Sheet / spacing / voxel | Illuminated thickness / center-to-center interval / assumed reconstructed support. Record all three separately. |
| GND | Geometrically necessary dislocation density conditional on measured curvature, model and dislocation library. Weighted values are relative-energy proxies. |
| PCT / DCT | Phase contrast tomography / diffraction contrast tomography. They constrain different aspects of specimen geometry and grain structure. |
| KAM | Kernel average misorientation, conditional on neighbors and mask. Distinguish degrees per neighbor from a physical gradient in rad/µm. |
