# Literature and software

Reviewed 2026-12-17. The 13 exact filenames below identify owner-supplied local full texts. Each DOI was checked against the supplied PDF. Two additional papers were consulted online and have no local copy in this inventory. The DOI links are public routes to the sources. Access to a copy does not imply permission to redistribute it.

Keep local papers in the ignored `docs/literature/` folder. The promoted workspace includes verified private copies of the 13 papers. Keep the local ignore file in this directory when switching to an older commit. A clean clone will have only this index. For additions record the filename, citation, DOI or source, access status and the pages supporting any methodological claim. Do not commit paper text or PDFs.

## Technical references

- [Darfix stable manual](https://darfix.readthedocs.io/en/stable/) and the installed distribution's source are the references for behavior. Record both versions and trace the active correction path before Stage 1. [Garriga Ferrer et al. (2023), darfix – data analysis for dark-field X-ray microscopy](https://doi.org/10.1107/S1600577523001674), J. Synchrotron Rad. 30, 527–537, gives historical context. Local `Ferrer2023JSynchRad.pdf`.
- [DARLING](https://github.com/AxelHenningsson/darling) provides the native peak workflow. Pin the package and calling parameters for each run. Distinguish available features from the ranking a particular analysis uses.
- [ESRF ID03 instrumentation](https://www.esrf.fr/home/UsersAndScience/Experiments/id03-hard-x-ray-microscopy/beamline-layout-instrumentation.html) gives beamline context. Verify the actual objective, detector and illumination against the scan metadata.
- [darkmod](https://github.com/AxelHenningsson/darkmod) is a reference for forward modeling. Implementation remains deferred. See also [PolyProc2 source review](INTEROPERABILITY.md).

## Which populations reach spatial analysis?

| Source and access | Evidence and implication |
|---|---|
| [Henningsson et al. (2026), Multi-peak diffraction analysis for enhanced orientation mapping in dark-field X-ray microscopy of deformed metals using Darling](https://doi.org/10.1088/1757-899X/1350/1/012013), IOP Conf. Ser. Mater. Sci. Eng. 1350, 012013. Local `Henningsson2026Riso.pdf` | PDF pp. 6–7, §§3–4 and Algorithm 1. The extraction retains features for multiple maxima. The illustrated orientation map takes the conditional mean of the peak with greatest integrated intensity. Retaining this catalog and following a secondary across neighboring sites are separate steps. |
| [Shukla et al. (2026), Direct Visualization, Segmentation and Quantification of Dislocation Cells in Cold-Rolled Fe-3% Si using Dark-Field X-ray Microscopy](https://doi.org/10.1088/1757-899X/1350/1/012042), same series 1350, 012042. Local `Shukla2026Riso.pdf` | PDF pp. 4–5. One local maximum wins by integrated intensity for the representative orientation used in spatial segmentation. Cell size relative to the gauge volume can bias that choice. |
| [Shukla et al. (2026), Geometrically Necessary Boundaries Accommodate the Residual Elastic Strain in Cold-Rolled Fe–3 Pct Si](https://doi.org/10.1007/s11661-026-08389-4), Metall. Mater. Trans. A. [Online article](https://link.springer.com/article/10.1007/s11661-026-08389-4) | §§2.2–2.3 describe multi-peak processing, orientation maps, KAM-based seeds and spatial growth. The inspected evidence leaves secondary retention and the exact rank rule unresolved here. Do not import the conference paper's rule or infer boundary formation from angle alone. |
| [Benhadjira et al. (2026), A Bayesian Approach to Rocking-Curve Analysis in Dark-Field X-ray Microscopy](https://doi.org/10.1088/1757-899X/1350/1/012020), IOP Conf. Ser. Mater. Sci. Eng. 1350, 012020. Local `Benhadjira2026Riso.pdf` | PDF p. 6, Fig. 3 maps strong and weak beam coefficients separately. This demonstrates spatial analysis of weaker contributions. Coefficient maps alone do not establish persistent identities for secondary angular peaks. |

The evidence above supports a dominant-integral comparator and motivates testing explicit links through rank switches. It does not settle whether other studies track every rank. The [S05 pilot](https://github.com/marcelchlupsa/DFXMproj2layer/blob/58c60adfa4ef3157fe2a8ec80bb23b33d57962e9/s05_hidden/README.md) defined primary by sampled maximum. Keep that denominator for historical comparisons and quantify rank disagreements before comparing methods.

## From instrument resolution to simulated contrast

For the [conditional CRL estimate](reports/active-benchmarks.md#conditional-crl-comparison), two further articles were consulted online on 2026-12-18. The owner subsequently added local copies of [Isern et al.](literature/Isern2025SRI.pdf) and [La Bella et al.](literature/Bella2026JApplCryst.pdf), bringing the private collection to 15 PDFs.

- [Isern et al. (2025), The ESRF dark-field x-ray microscope at ID03](https://doi.org/10.1088/1742-6596/3010/1/012163), objective module description and Fig. 1. The common 17–20 keV configuration uses 87 Be elements with 50 µm radius. The selector assignment for TF57 is unknown.
- [La Bella et al. (2026), Quantifying resolution in pink-beam dark-field X-ray microscopy](https://doi.org/10.1107/S1600576726005200), experimental setup at 19.1 keV. An ID03 example gives the 1.6 mm pitch for that 87-element prescription. Only the lens dimensions are transferred here.

1. [Poulsen et al. (2017), X-ray diffraction microscopy based on refractive optics](https://doi.org/10.1107/S1600576717011037), J. Appl. Cryst. 50, 1441–1456. Local `Poulsen2017JApplCryst.pdf`. Establishes the optical geometry and resolution in direct and reciprocal space. Start here for position-dependent angular acceptance.
2. [Poulsen et al. (2021), Geometrical-optics formalism to model contrast in dark-field X-ray microscopy](https://doi.org/10.1107/S1600576721007287), J. Appl. Cryst. 54, 1555–1571. Local `Poulsen2021JApplCryst.pdf`. Connects instrument response to local deformation and the intensity accumulated at the detector. Use this distinction when testing whether separated signals can merge.
3. [Borgi et al. (2024), Simulations of dislocation contrast in dark-field X-ray microscopy](https://doi.org/10.1107/S1600576724001183), J. Appl. Cryst. 57, 358–368. Online only. Compares geometrical optics with wavefront simulations, useful for identifying when simple ray predictions need qualification.
4. [Henningsson, Borgi, Winther, El-Azab and Poulsen (2025), Towards interfacing dark-field X-ray microscopy to dislocation dynamics modeling](https://doi.org/10.1016/j.jmps.2025.106277), J. Mech. Phys. Solids 204, 106277. Local `Henningson2025JMechPhysSolids.pdf` (supplied spelling). Extends the modeling chain to simulated dislocation fields and tensor recovery with multiple observations. Sampling and variation across the illuminated sheet limit the inversion. Those constraints matter for a single β reflection.

## Specimen context and complementary imaging

| Reference and local file | Use |
|---|---|
| [Simons et al. (2015), Dark-field X-ray microscopy for multiscale structural characterization](https://doi.org/10.1038/ncomms7098), Nature Communications. `Simons2015NatComm.pdf` | Context for spatially resolved diffraction inside bulk specimens. |
| [Bucsek et al. (2019), Sub-surface measurements of the austenite microstructure in response to martensitic phase transformation](https://doi.org/10.1016/j.actamat.2019.08.036), Acta Materialia. `Bucsek2019ActaMater.pdf` | Parent-phase fraction and transformation response. Reassess angular coverage and visibility before interpreting lost β signal here. |
| [Shi et al. (2021), Indexation of electron diffraction patterns at grain boundaries](https://doi.org/10.1016/j.matchar.2021.111553), Materials Characterization 182, 111553. `Shi2021MaterChar.pdf` | Cross-technique example of mixed boundary patterns. Transfer the question about overlap cautiously. |
| [Irmer et al. (2024), Effect of second-phase precipitates on deformation microstructure in AA2024 (Al–Cu–Mg)](https://doi.org/10.1007/s10853-024-10205-6), J. Mater. Sci. 59, 18978–19002. `Irmer2024JMaterSci.pdf` | Dislocation substructure and stored energy around precipitates in another alloy. Motivates testing relative rankings. |
| [Yildirim et al. (2025), 3D/4D imaging of complex and deformed microstructures with pink-beam dark field X-ray microscopy](https://doi.org/10.1038/s43246-025-00926-9), Communications Materials. `Yildirim2025CommMater.pdf` | Consider spectral acceptance when comparing detectability across acquisition modes. |
| [Shukla et al. (2026), Bridging grain mapping and dark field X-ray microscopy for multiscale diffraction imaging](https://doi.org/10.1038/s41598-026-65453-0), Scientific Reports, supplied article in press. `Shukla2026SciRep.pdf` | PDF pp. 3–5 connect DCT, PCT and DFXM. Relevant to registration and independent specimen support. This is a different paper from the Fe–Si boundary study. |
