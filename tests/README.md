# Focused tests

[Interface tests](test_interface.py) check mirrored slopes, a sharp interface, unequal scattering, signal conservation and invalid inputs.

[Stage 3A tests](test_mixture.py) check a known COM gradient, constant weights, motor order, intensity normalization, ties, unequal rankings and invalid input.

[Stage 2C tests](test_pct_contrast.py) cover noise flags, split membership, strict thresholds, shared coverage, shear direction, internal contrast and physical edge distances.

Run from the workspace root with `.\.venv-darling\Scripts\python.exe -B -m unittest discover -s tests -v`.

- [Registration tests](test_registration.py) check a known rigid fit with fixed pitch, inverse mapping, one-based pixel centers, volume axes, depth offset and invalid coverage.
- [Scan tests](test_scan.py) check preservation of the measured grids and signal, as well as the intensity-weighted centroid and empty-bin behavior.
- [Benchmark tests](test_benchmarks.py) check the S05 threshold boundaries, the detector row coordinate convention and the centered-aperture derivative.

For verification on the preserved datasets, use the [experiment commands](../experiments/README.md).
