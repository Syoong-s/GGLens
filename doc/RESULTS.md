# Results

With `[run] output-dir = results` and `output = ESD_results.dat`, a successful `all` run produces these files.

| File | Contents |
| --- | --- |
| `measurement/ESD_results_measurement.bin` | All measured bins, both sets of jackknife replicas and fit statuses, deleted pair counts, covariance weighting, lens and calibration statistics, cosmology, plus reduced-shear response coefficients, conditional replicas and diagnostics |
| `measurement/group_info.dat` | Count, mean halo mass, and population standard deviation for groups with at least one lens–source pair |
| `measurement/ESD_results_fd_points.dat` | FD test points for both Cartesian components when self-calibration is enabled |
| `fit/ESD_results/ESD_results_chain.bin` | All retained five-parameter samples and log probabilities in their original ensemble, step, and walker order, plus sampling diagnostics and the measurement reference |
| `fit/ESD_results/ESD_results_profile_draws.bin` | Joint ESD curve predictions at the selected chain positions and at the global best fit |
| `ESD_results_fit.png` | PDF-SYM ESD used in the fit, best-fit stellar, centered one-halo, off-center one-halo, two-halo, reduced-shear correction (when enabled) and total curves, plus the corrected total's 68% and 95% posterior bands |
| `ESD_results.dat` | All measured radial bins and measurement statistics |
| `ESD_results_posterior.png` | Five marginal posteriors with the 16th, 50th and 84th percentiles, and pairwise joint distributions |
| `ESD_results_fd.png` | FD test for both Cartesian components when the saved measurement used self-calibration and its point table is available |

`measure` writes the measurement snapshot. `fit` writes the two fit archives. `pull` reads the saved products and exports the plots and ESD table in the result directory. The current fit directory is a relative symlink to the committed pair, so copy the fit directory with its symlink target when moving a run.

The binary snapshots preserve double precision. The measurement includes the source count after cuts, the number of all-radius sources used for self-calibration, the effective calibration coefficients, and the BCG photometry selection count when available. The total number of lens–source pairs is the sum of the per-bin counts. The jackknife replicas supply the fit covariance and both sets of ESD errors. The table header records the covariance weighting used for the fit.

The ESD fit plot uses a logarithmic vertical axis from $10^{-1}$ to $10^3$ in $h\,M_\odot/\mathrm{pc}^2$. If an error bar crosses a plot limit, its visible portion is drawn. The ESD table reports the signed measurements.

## Matched group masses

Each successful measurement writes one row to `measurement/group_info.dat`. It counts each group with at least one accepted pair once across all radial bins and MPI ranks, including groups whose only pairs are in bins too sparse for PDF-SYM. Each group has equal weight. The mean and population standard deviation use linear halo masses in solar masses divided by `h`. Subsequent measurements in the same result directory replace this file.

## FD test points

With `[calibration] self-calibrate = true`, `measure` and `all` save the FD points as soon as the bin calculations finish. The table is available if the subsequent line fit or calibration validation fails.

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

Each row describes one radial interval. Radii are in comoving Mpc divided by `h`. ESD and its errors are in `h` solar masses per square parsec.

| Columns, starting at 1 | Contents |
| --- | --- |
| 1–3 | Lower edge, upper edge, and effective radius |
| 4 | Number of lens–source pairs |
| 5–6 | Tangential ESD and its error |
| 7–8 | Cross ESD and its error |

An unavailable value appears as `nan`. The table retains bins without complete jackknife measurements alongside the fitted bins.

## Refitting a measurement

Set `[fit] input` to the same `*_measurement.bin` in both runs to compare `jackknife-weight = equal` and `jackknife-weight = pair`, or `reduced-shear-order = 0`, `1`, and `2`. Choose a separate output directory for each fit. Measurements without random centers use snapshot version 3. With random centers, matched deletions use version 4 and a fixed full random signal uses version 5. The chain and curve archives use version 4. Each fit records its measurement, weighting, reduced-shear order, domain limits and diagnostics, so that `pull` reproduces the fitted total and error bars using the saved choices.

With random subtraction enabled, the table reports the full real-minus-random ESD. Its comments include `random_jackknife`, the random estimates and pair counts by radial bin. Version 4 stores real and random replicas for the corrected covariance. Version 5 stores real replicas and only the full random signal and its fit statuses. Each real replica uses that same offset, so its error bars reflect only the real-lens covariance. Reading version 5 requires an executable that supports fixed random subtraction.

Legacy version 2 measurements are usable with an explicit uncorrected fit. Legacy version 3 fit archives remain readable by `pull` as historical uncorrected results. A corrected fit needs a new measurement with valid saved response coefficients. The eight data columns are unchanged: `ESD_meas` remains the measured PDF-SYM proxy, while correction is applied to the model. Response coefficients and the saved fit mode appear in comment lines.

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
