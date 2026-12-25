# Results

With `[run] output-dir = results` and `output = ESD_results.dat`, a successful `all` run produces these files.

| File | Contents |
| --- | --- |
| `measurement/ESD_results_measurement.bin` | All measured bins, both sets of jackknife replicas and fit statuses, deleted pair counts, covariance weighting, lens and calibration statistics, cosmology, plus reduced-shear response coefficients, conditional replicas and diagnostics |
| `measurement/ESD_results_photoz_coverage.dat` | Optional [photo-z diagnostics](PHOTOZ.md) with coverage, effective spectra, residual imbalance, dilution and selection status |
| `measurement/ESD_results_photoz_weights.dat` | Parent and radial target fractions, initial and final spectral weight fractions |
| `measurement/ESD_results_photoz_kernel.dat` | Nonzero radius ratios and response weights, also stored in the measurement snapshot |
| `measurement/group_info.dat` | Count, mean halo mass, and population standard deviation for groups with at least one lens–source pair |
| `measurement/ESD_results_lens_bins.dat` | Contributing real lenses, pair counts, mass and redshift statistics, angular moments and region counts for each measured bin |
| `measurement/ESD_results_jackknife_regions.dat` | Angular extent and nearest-center spacing for each Jackknife region |
| `measurement/ESD_results_fd_points.dat` | FD test points and line-fit summaries for both Cartesian components when self-calibration is enabled |
| `fit/ESD_results/ESD_results_chain.bin` | All retained five-parameter samples and log probabilities in their original ensemble, step, and walker order, plus sampling diagnostics and the measurement reference |
| `fit/ESD_results/ESD_results_profile_draws.bin` | Joint ESD curve predictions at the selected chain positions and at the global best fit |
| `ESD_results_fit.png` | Measured ESD used in the fit, best-fit stellar, centered one-halo, off-center one-halo, two-halo, reduced-shear correction (when enabled) and total curves, plus the corrected total's 68% and 95% posterior bands |
| `ESD_results_diagnostics.tsv` | Bin selection, region counts and cross tests when diagnostics are requested |
| `ESD_results_covariance.npz` | Covariances, ordered bin numbers, deletion counts and solver status codes for the same diagnostic run |
| `ESD_results.dat` | All measured radial bins and measurement statistics |
| `ESD_results_posterior.png` | Five marginal posteriors with the 16th, 50th and 84th percentiles, and pairwise joint distributions |
| `ESD_results_fd.png` | FD test for both Cartesian components when the saved measurement used self-calibration and its point table is available |

`measure` writes the measurement snapshot. `fit` writes the two fit archives. `pull` reads the saved products and exports the plots and ESD table in the result directory. The current fit directory is a relative symlink to the committed pair, so copy the fit directory with its symlink target when moving a run.

The binary snapshots preserve double precision. The measurement includes the source count after cuts, the number of all-radius sources used for self-calibration, the effective calibration coefficients, and the BCG photometry selection count when available. The total number of lens–source pairs is the sum of the per-bin counts. The jackknife replicas supply the fit covariance and both sets of ESD errors. The table header records the covariance weighting used for the fit.

The ESD fit plot uses a logarithmic vertical axis from $10^{-1}$ to $10^3$ in $h\,M_\odot/\mathrm{pc}^2$. If an error bar crosses a plot limit, its visible portion is drawn. The ESD table reports the signed measurements.

## Matched group masses

Each successful measurement writes one row to `measurement/group_info.dat`. It counts each group with at least one accepted pair once across all radial bins and MPI ranks, including groups whose only pairs are in bins too sparse for PDF-SYM. Each group has equal weight. The mean and population standard deviation use linear halo masses in solar masses divided by `h`. Subsequent measurements in the same result directory replace this file.

## Lens statistics by radial bin

`measure` and `all` write `*_lens_bins.dat` and `*_jackknife_regions.dat`. Generating these tables for an older measurement requires a new measurement because the snapshot omits individual lens positions and memberships. Both files use the first comment as a column header for `numpy.genfromtxt(path, names=True)`.

Each row of `*_lens_bins.dat` covers one original bin, including sparse and empty bins. Radii are comoving Mpc/h. Only accepted real lens–source pairs enter these statistics.

| Fields | Interpretation |
| --- | --- |
| `n_lens`, `n_pair` | Distinct contributing lenses across all ranks and total pairs in this bin |
| `mean_halo_mass`, `mean_log10_halo_mass`, `mean_stellar_mass` | Arithmetic mean of linear catalog halo masses, mean of their base-10 logarithms, and mean BCG stellar mass. Linear units are Msun/h. Stellar mass is `nan` for other center choices. |
| `mean_z`, `std_z` | Lens redshift mean and population standard deviation |
| `pair_mean_*`, `pair_std_z` | The same mass and redshift statistics weighted by each lens's pair count. The unprefixed fields count each lens once. |
| `mean_cos2phi`, `mean_sin2phi` | Pair means of $\cos(2\phi)$ and $\sin(2\phi)$ using the source-local shear rotation angle. Values near zero indicate cancellation of the spin-2 projection. |
| `active_reg`, `neff` | Regions with pairs and Kish count $(\sum_r n_r)^2/\sum_r n_r^2$ for real pair counts $n_r$, before any failed deletion or fit cuts. Both are zero for an empty bin. |

The angular and population means of empty bins are `nan`. The fit may use different region counts after accounting for solver failures and randoms. These tables have no effect on the fitted lens population.

## Jackknife angular scales

`*_jackknife_regions.dat` uses one-based region IDs. It gives the spherical clustering center, the count and mean redshift of the lenses used to form the region, their RMS and maximum angular offsets, and the nearest other center and its separation. Angles are in degrees. A singleton can have zero internal extent and finite center spacing.

`theta_rmax_deg` converts the outer **measurement** edge to an angle at the region's mean lens redshift using $R_{\max}/\chi(\bar z)$. `rmax_over_spacing` divides that angle by `nearest_center_deg`. The spacing is a proxy for angular width and does not account for the shear mask. No bins are dropped on this basis.

## FD test points

With `[calibration] self-calibrate = true`, `measure` and `all` write the original nine-column table even when a line fit or gain check fails. The `# fd_calibration` comment records the weighting, FD limits and bin count. The two `# fd_fit` comments report the source and valid-bin counts, status, $m,c$, their standard errors and covariance, $\chi^2$ and degrees of freedom (valid bins minus two). Reduced $\chi^2$ is reported only for positive degrees of freedom. A failed regression records its reason. These uncertainties describe the FD fit only. The ESD errors still condition on fixed calibration coefficients.

| Columns | Contents |
| --- | --- |
| `component`, `bin` | Component 1 for `g1/gf1` or 2 for `g2/gf2`, and the bin number starting at 1 |
| `gf_low`, `gf_high`, `gf_mean` | Lower and upper FD bin edges and the mean FD of the sources in the bin |
| `shear`, `sigma` | PDF_SYM shear estimate and its curvature-based error bar |
| `n_sources` | Number of selected source rows in the bin, counting each row once per component across all matched lenses |
| `status` | `0` for a valid estimate, `1` for too few sources, or `2` for an invalid PDF_SYM fit |

An empty bin has `nan` for `gf_mean`. Bins with status `1` or `2` have `nan` for `shear` and `sigma`.

During `pull`, the FD plot uses the valid bins, their saved error bars, the calibration lines from the measurement snapshot, and a unit-slope reference. Keep the `*_fd_points.dat` table beside its matching `*_measurement.bin` when moving or reusing a measurement. A missing or mismatched table leaves the ESD and posterior exports available.

## ESD data table

Set `[fit] radius-min` and `radius-max` independently of `[measurement] r-min` and `r-max`. Only whole valid bins inside the requested interval enter the fit. The five-parameter fit requires at least six. The table retains every measurement row. For new fits a header comment records requested and actual bounds in comoving Mpc/h and the one-based list of fitted bins. `pull` restores the saved selection even when the INI has changed.

Each row describes one radial interval. Radii are in comoving Mpc divided by `h`. ESD and its errors are in `h` solar masses per square parsec.

| Columns, starting at 1 | Contents |
| --- | --- |
| 1–3 | Lower edge, upper edge, and effective radius |
| 4 | Number of lens–source pairs |
| 5–6 | Tangential ESD and its error |
| 7–8 | Cross ESD and its error |

An unavailable value appears as `nan`. The table retains bins without complete jackknife measurements alongside the fitted bins.

## Refitting a measurement

Set `[fit] input` to the same `*_measurement.bin` in both runs to compare `jackknife-weight = equal` and `jackknife-weight = pair`, or `reduced-shear-order = 0`, `1`, and `2`. Choose a separate output directory for each fit. New snapshots use version 6 when random centers, stellar size cuts or beta weighting are active. Other snapshots retain version 3. The reader supports versions 2 through 6. See [diagnostic products](SYSTEMATICS.md). The chain and curve archives use version 4. Each fit records its measurement, weighting, reduced-shear order, domain limits and diagnostics, so that `pull` reproduces the fitted total and error bars using the saved choices.

With random subtraction enabled, the table reports the real-minus-random ESD. In [Boost count mode](SYSTEMATICS.md#boost), columns 5–8 include the count correction and its joint jackknife errors. Look for `boost=count table_signal=count_corrected` in the header. The random estimates in the comments remain unscaled. Both `count` and `external` require matched random deletions. With fixed random subtraction, the error bars reflect only the real-lens covariance.

Legacy version 2 measurements are usable with an explicit uncorrected fit. Legacy version 3 fit archives remain readable by `pull` as historical uncorrected results. A corrected fit needs a new measurement with valid saved response coefficients. The eight columns keep their original order. `ESD_meas` reports the full-sample measurement and the model includes the correction when enabled. The per-bin `reduced_shear` comments identify the response method (`snrf-mean-v1` or `pdf-sym-boundary-knn-v1`) and report its coefficients. Use the updated executable to read snapshots containing mean annuli.

## Independent ensemble checks

`load_fit` returns a chain whose `parameters` property names its five sampling coordinates. The fourth is `R_sig_over_r180m` for older archives and may be `R_sig_over_rs` for new fits. The `systematics` metadata records the selected ratio, limits and offset law. `pull` uses those saved values to label the posterior and annotate the ESD table.

New fits save `chain.metadata["sampler"]`. The `traces` entries report rank-normalized split and folded $\hat R$, effective sample sizes (ESS) and ensemble means for each coordinate and log posterior. They also compare the fractions of walkers in the lower and upper 5% tails at each step. The time series consist of independent ensembles summarized per step. Their ESS counts effective ensemble steps. The original acceptance and autocorrelation array remains available.

The console and table give `max_rhat`, `min_ess` and a status. `insufficient` means fewer than two ensembles or fewer than eight retained steps. `review` flags constant traces, $\hat R>1.01$, ESS below 1000, an invalid autocorrelation time or fewer than 50 autocorrelation times. Inspect `warnings` for the reason. A status of `ok` cannot exclude a mode missed by all ensembles.

## Reduced-shear diagnostic samples

`[measurement] reduced-shear-diagnostics = true` creates a unique directory such as `measurement/ESD_results_measurement_response_diagnostics.Abc123/`. The log prints its full path. Old diagnostic directories are preserved, so a later measurement with the same output prefix cannot confuse old failed-bin records with a new valid response.

| File inside that directory | Contents |
| --- | --- |
| `run.txt` | Run format, completion state and, after completion, a table of each bin's pair count, response status and sample filename. `complete=0` marks a measurement that has not completed. |
| `measurement.bin` | An exact copy of the matching measurement snapshot, present after the measurement has been saved. `complete=1` is published only after this copy succeeds. |
| `bin_N.tsv` | At most 65,536 projected pair records from failed, nonempty bin N; no file for a valid or empty bin. |

Keep the directory together and use its own `measurement.bin` when examining samples. The export is optional and is not read by `fit`. A run with diagnostics disabled creates no new diagnostic directory.

Each TSV includes `G_t`, `D_t`, stored `beta`, an internal selected-lens index, the jackknife region, and an exact integer global scan index. Its header gives the full PDF-SYM estimate, fixed PDF edges, response status, bandwidths, H/V ingredients, pair count and sampling completeness. These are the calibrated tangential inputs already used by this measurement; the export does not contain source images, a catalog source ID or individual pair radii. The scan index is not a source ID, and the internal lens index is not a catalog group ID.

For at most 65,536 pairs, `complete_sample=1` means all those projected input rows are present. For larger bins, a fixed-seed stratified sample is saved and marked `complete_sample=0`; it must not be treated as the full bin. Reproducibility of the chosen sample assumes the same rank-concatenated scan order and C++ random-library implementation. Changing MPI partitioning can change the sampled rows.

The snapshot format, measured ESD, jackknife replicas and response decisions are unchanged. Saving a diagnostic file does not validate a failed response or extend the physical range of the reduced-shear model.
