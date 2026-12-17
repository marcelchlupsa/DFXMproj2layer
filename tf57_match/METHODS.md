# A2 and A3 · TF57 8.1 and the 5 µm layer series

Use the selected inventory (local only). The projection is the first data row. The next 48 rows are complete layer acquisitions in increasing **samz** order. The last scan has 342 images and 343 encoder readings, so it is excluded. Repeated folder numbers continue the scan in height. Do not combine this stack with the 1 µm sequence. This supersedes the initial trial in the separate a2a3 folder.

## Coordinate system

- Use the 2× objective selected by the user and the metadata. All frames have ffsel = −60, even though layer folder names contain 10x. The layer illumination selector and slit opening differ from the projection.
- Magnification from the motor distances is (|mainx| − obx) / obx = 14.13775. With 2 × 2 hardware binning, a 6.5 µm native pixel and the 2× objective, the saved pixel corresponds to 0.459762 µm transverse to the diffracted beam. The analysis uses 4 × 4 block means, so one analysis bin spans 1.83905 µm.
- We use obpitch as the full scattering angle β. Layer β = 18.03273°, projection β = 18.01727°. Dividing by sin β gives a layer sampling distance of 5.94084 µm per analysis bin along the illuminated plane. This extra factor applies to the layer coordinate. The projection is an image integrated in depth.
- Detector coordinates are zero-based bin centers. The center of a 256 × 256 analysis image is (127.5, 127.5). Raw frame center coordinates equal 4 times the analysis index plus 1.5. Positive y points down the stored array. Use d = 1000 × (samz_layer − samz_TF57) in µm, with both motor readings in mm. TF57 samz = −0.52210612 mm.
- For layer coordinates (x,y) the model predicts projection coordinates X = cx + sx(x − 127.5) + dx d and Y = cy + sy(y − 127.5) + dy d. The parameters in metrics.json are [cx, cy, sx, sy, dx, dy, tilt, skew]. The last two are fixed at zero. sx = 1, sy = sin β_projection / sin β_layer = 0.99917. The two scale factors convert the physical coordinates back to detector coordinates.
- Column model fits a translation only. The inclined model uses dx = 0 and |dy| = cos β_projection / 1.83905 = 0.51710 bins/µm, with sign and translation fitted. The registered model also fits both shears, within ±0.10 and ±0.12 bins/µm of the inclined model. These are exploratory bounds. This is a shear and translation of a stack, not a free deformation of every slice.

## How the projection is tested

1. For each detector bin, sort the serpentine μ sweeps using the measured centers. Remove a per-frame median and a per-bin median over a subsample of frames. Keep signal of at least 12 counts. Excise two analysis bins around the detector border for both acquisitions. Correct for exposure duration. Leave monitor readings unused.
2. The 33 × 40 layer angle grids and 41 × 40 TF57 grid differ. Interpolate each layer onto the measured projection angles using linear weights along both axes. Allow a 0.001° endpoint tolerance for encoder variation and clamp those samples to the nearest endpoint. Strict overlap is 1,386 channels. With tolerance, 1,443 channels include 98.36% of retained projection intensity. No change was made to the selected monochromator setting. Its −0.000596° offset from the layers remains a limitation.
3. Use 1,091 TF57 channels to fit, reserving 352 in whole angular blocks. Score candidate translations by summing spatial cross-correlations of square-root intensities within matched angle channels, normalized by signal totals, then smoothing the displacement map with σ = 1.6 analysis bins. Fit a single transform across the contributing layers, omitting indices congruent to 1 modulo 4 when estimating motion. All sampled layers enter the forward projection. Interpolation and finite angular widths can correlate neighboring channels.
4. The offset tables compare the global correlation maximum with the fitted translation. A weak, ambiguous angular pattern can yield a large error. These are signal-based landmarks, not independently identified material fiducials. The holdout columns report the withheld angular blocks even for layers that were used during registration.
5. Deposit the signal of each layer pixel into its four adjacent projection bin centers with bilinear weights. Drop contributions outside the image. Use the local samz spacing as the integration weight. Assume uniform layer illumination and attenuation. Angular interpolation approximates acceptance. No calibrated optical point-spread function, extinction, chromatic correction, drift model or detector response is included.
6. Fit a single positive gain per model to match the total on training channels. Evaluate the withheld channels separately. Ratios assess transfer of that gain, not absolute photon accounting. A model can reproduce total counts while placing intensity in the wrong bins.

## Reading the results

- **Spatial cosine** compares Z-sum images. **Angular cosine** compares φ–μ maps after spatial summation. **Joint cosine** compares the whole detector-by-angle array. **Local angular cosine** averages per-bin angular cosines weighted by measured signal, assigning zero to a missing prediction. One indicates proportional signals, zero indicates no overlap. Relative L1 is the sum of absolute Z-sum errors divided by total measured intensity.
- **comparison.h5** holds observed, predicted and test maps, channel masks, stage positions and inverse paths. For a projection pixel (X,Y), use path_x[:,X] and path_y[:,Y]. Index these together with layer_index and z_um. Only coordinates between 2 and 253 have unmasked bin centers. Coverage is a sampled field-of-view fraction, not the fraction of the physical specimen traversed.
- **TF57_predicted.npz** is a SciPy sparse matrix, shape (1640,65536). Rows are φ-major, μ-fast. Columns use 256 × row + column. Apply the masks in comparison.h5 to distinguish unsupported angles from zero intensity.
- **six_layers/** is a sparse pilot with indices 0, 5, 10, 15, 20 and 25 only. These are approximately 25 µm apart and omit the upper part of the stack. These results cannot establish full-stack accuracy.

## Reproduction

Use project-local Python and cache settings. Use a fresh destination for new results. The scripts avoid replacing result directories.

- metadata.py reads the approved acquisition root once for inventory.csv and motors.npz. read_layers.py takes that same root as an explicit argument and skips existing caches. Follow AGENTS.md (local only) each time. The other steps run entirely from the project.
- Use projection.py for angular checks, registration.py for preliminary alignment, evaluate_stack.py for metrics and paths, figures.py and path_view.py for PNGs. The last three default to the pilot. Pass --full only when all 48 complete layer caches are present.
- Earlier development drafts sources.py, extract.py and evaluate.py are superseded. Use the names listed above.

