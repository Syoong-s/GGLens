# Configuration

Pass the configuration file path to `esd_bcg_mpi`. When the path is omitted, the program looks for `esd.ini` in the launch directory and uses built-in defaults if the file is absent. Omitted keys use their defaults. Relative paths in the INI start from the launch directory, with the output path rules below.

The release archive includes an annotated template with every supported INI key. A `#` after a value starts an inline comment. Use single or double quotes to keep a literal `#` in a path or title. [INI template](../code/esd.example.ini)

## Run paths

| Key under `[run]` | What to set |
| --- | --- |
| `stage` | `all` runs `measure`, `fit`, and `pull` in order and is the default. `measure` creates the binary measurement snapshot. `fit` reads it and writes the full chain and profile draws. `pull` reads both stages and exports the figures and table. Use `--stage` to override the INI for one launch. |
| `group-list`, `shear-list` | Paths to the two input lists, required for `measure` and `all`. The defaults are `group_catalogs.list` and `shear_catalogs.list` in the launch directory. [Input formats](INPUTS.md) |
| `output-dir` | Optional result directory. The measurement snapshot goes in `measurement/`, the two fit archives go in `fit/<prefix>/`, and plots and the ESD table go in the result directory. |
| `output` | Name of the exported ESD table and source of the shared file prefix, by default `ESD_results.dat`. Use a filename with `output-dir`. With `output-dir` omitted, the parent of `output` serves as the result directory. |
| `cache` | Optional path to save and reuse resolved centers. LWC and NWC add `_lwc` or `_nwc` before the extension. |
| `scratch-dir` | Directory for temporary files. The default is `.bcg_scratch` inside `output-dir` or beside the ESD table when `output-dir` is omitted. On a multi-node run, use a shared location with sufficient free space. |
| `memory-mb` | Buffer budget per process in MiB. Default `512`, minimum `64`. |

## Group sample and measurement

| Key under `[measurement]` | Default | What to set |
| --- | --- | --- |
| `center` | `bcg` | `bcg` for the brightest member, `lwc` for the luminosity-weighted center, or `nwc` for the number-weighted center. |
| `z-min`, `z-max` | `0.3`, `0.4` | Group redshift range. The lower limit is included and the upper limit is excluded. |
| `logm-min`, `logm-max` | `13.0`, `14.2` | Group catalog mass range in base-10 log of solar masses divided by `h`. The lower limit is included and the upper limit is excluded. |
| `r-min`, `r-max` | `0.1`, `100.0` | Projected radius range in comoving Mpc divided by `h`. The lower limit is included and the upper limit is excluded. |
| `n-r-bins` | `12` | Number of radial bins, up to `256`. Measurement alone needs at least one bin. The fit needs at least six bins with complete jackknife measurements. |
| `dz-min` | `0.2` | A source must be more than this redshift difference behind its group. |
| `dz-err-k` | `0` | Add this factor times the source photo-z error to `dz-min`. Set `0` or `-9999.0` to use `dz-min` alone. |
| `n-jack` | `400` | Target number of sky regions for measurement uncertainties. Use at least `2` for measurement only or `7` for `all`. The fit needs more usable regions than fitted radial bins. |
| `pdf-bins` | `4` | Number of internal magnitude boundaries. Four boundaries give five absolute-residual bins. |
| `reduced-shear-response` | `true` | Measure and save the local PDF-SYM response to pair geometry. Adds one pair scan for constant geometry, two otherwise. Required for corrected fits; it does not change the ESD or its jackknife replicas. |
| `reduced-shear-diagnostics` | `false` | With response measurement enabled, save at most 65,536 calibrated tangential pair records for each nonempty bin whose response failed. Smaller bins are saved completely. Adds one scan of each failed bin and a bounded export buffer; does not change ESD, response coefficients, validity checks, or the fit. Each measurement gets a separate diagnostic directory and a copy of its matching snapshot. |
| `pdf-search-scale` | `10.0` | Finite positive, dimensionless multiplier of the initial PDF-SYM half-width. The full sample and every jackknife replica compute their own seed for each radial bin and component. |
| `jackknife-weight` | `pair` | Use per-radius deleted pair fractions or choose `equal` for the ordinary delete-one covariance. A fit can override the measurement default. Pull uses the mode recorded by the fit. |

With `dz-err-k` enabled, pairs require `z_source > z_lens + dz-min + dz-err-k × z_error` and a nonnegative source photo-z error. Set the error column with `ext-zp-err`. Its optional quality limits can be applied independently of `dz-err-k`.

Each ESD search starts at \(s_{\rm mean}\pm k\,w_{\rm seed}\), where \(s_{\rm mean}=\sum G/\sum D\), \(w_{\rm seed}=\sqrt{\sum(G-s_{\rm mean}D)^2/\sum D^2}\), and \(k\) is `pdf-search-scale`. The existing bracket search can expand this initial interval.

Use matching cosmology settings when comparing samples. The defaults are `omega-m` at `0.315`, `h` at `0.674`, `sigma8` at `0.811`, `omega-b-h2` at `0.02237`, `spectral-index` at `0.965`, and `neutrino-mass` at `0.06` eV. The program generates its fit inputs from these settings.

## Group, Galaxy, and Member columns

Positions are one-based in all three sections. Negative positions count backward, with `-1` for the last column. The defaults match the DR9 layout. A position is checked at startup when the selected center uses it.

| Section | Key | Default | Value in the column |
| --- | --- | ---: | --- |
| `[group_columns]` | `id` | `1` | Positive Group ID. Set `0` to use the data row number. |
| `[group_columns]` | `redshift` | `5` | Group redshift. |
| `[group_columns]` | `log-halo-mass` | `6` | Group halo mass in the representation set by `mass-format`. |
| `[galaxy_columns]` | `id` | `1` | Nonnegative Galaxy ID. Set `0` to use the data row number. |
| `[galaxy_columns]` | `ra`, `dec` | `2`, `3` | Galaxy coordinates in degrees. |
| `[galaxy_columns]` | `luminosity` | `6` | Positive luminosity for LWC. |
| `[galaxy_columns]` | `log-stellar-mass` | `10` | BCG stellar mass in the representation set by `mass-format`. |
| `[galaxy_columns]` | `photometry-select` | `15` | BCG photometry selection code for the run log. Set `0` to omit the statistic. |
| `[member_columns]` | `galaxy-id`, `group-id` | `1`, `2` | IDs used to join each Member row to the Galaxy and Group tables. |
| `[member_columns]` | `brightest-flag` | `3` | BCG flag column. A selected group needs exactly one row whose flag equals `brightest-value`. |

Each section accepts `delimiter = whitespace` (default), `comma`, or `tab`. Set `header = true` to skip the first physical line of every file of that type. The default is `false`. Blank lines and lines beginning with `#` after optional whitespace are skipped in either case.

`[group_columns]` and `[galaxy_columns]` accept `mass-format = log10` (default) or `linear`. Group masses are in solar masses divided by `h` and enter the sample cuts as `log10` values. Galaxy stellar masses are in physical solar masses and enter the BCG stack as linear values. `[member_columns]` accepts an integer `brightest-value`, default `1`.

For `id = 0`, numbering starts at `1` in each file and counts every data record, including rows that fail a selection cut. The Member table uses these IDs in its configured join columns. [Input layouts and example](INPUTS.md#group-galaxy-and-member-catalogs)

## Shear column positions

Set each applicable key in `[external_columns]` to its one-based position in the shear catalogs.

| Key | Default | When to set it |
| --- | ---: | --- |
| `ra`, `dec`, `zp` | `5`, `6`, `17` | In every run, match your RA, Dec, and photometric redshift columns. |
| `mag-stellar-locus` | `11` | Select the magnitude column for the global or per-exposure star-bar fit. |
| `expo-num` | `0` (unset) | Supply the exposure ID position when using `expo-bar-mltp`. |
| `ccd-num` | `0` (unset) | Supply the `CCD_NUM` column position when using `ccd-cut`. |
| `expo-chi2` | `-1` | Supply the exposure quality position when using `chi2-thresh`. Use `-1` for the last column. |

### Additional column cuts

Use `ext-<name> = [column, lower limit, upper limit]` under `[external_columns]` for morphology, magnitudes, magnitude errors, and other numeric columns. Add one rule for each quantity or band you want to cut and give each rule a unique name. Use `ext-zp-err` for the source photo-z error.

```ini
[external_columns]
zp = 17
mag-stellar-locus = 11
ext-mash = [4, 0, 0]
ext-mag-g = [11, 18, 25]
ext-mag-r = [13, 19, 24]
ext-mag-err-g = [12, 0, 0.2]
ext-mag-err-r = [14, 0, 0.15]
ext-zp-err = [18, 0, 0.1]
ext-snr = [22, 10, null]
```

Column numbers are one-based and limits include their endpoints. Every active rule must pass, including when several rules use the same column or a column also used in measurement. Use a blank, `null`, or `-9999.0` for a disabled slot in the triplet. A disabled column or two disabled bounds skips the range cut. A blank value, `null`, `-9999.0`, or `[]` can disable the whole entry.

Set `ext-zp-err = [18, null, null]` to use column 18 in pair selection without an error range cut. An active `dz-err-k` requires a valid column in `ext-zp-err`. Configure the redshift itself with the scalar `zp` column and `zplow` and `zphigh` limits in `[cuts]`.

Use `ext-mag-i = [11, 10, 30]` to reproduce the former default magnitude cut. For a previous morphology target of `1` in column 4 with a tolerance of `0.001`, use `ext-mash = [4, 0.999, 1.001]`.

## Source cuts

Omitted scalar keys under `[cuts]` default to `-9999.0`. Any threshold below `-999.0` disables its cut. The explicit thresholds in the example INI override these defaults and preserve its original sample selection. The calibration FD limit, required science columns, and pair selection still apply.

| Cut key | Example INI | Behavior | Required column or setting |
| --- | --- | --- | --- |
| `snrfcut` | `-9999.0` (off) | Keep values at least this threshold. | `snr_f` |
| `snrlow`, `snrhigh` | `10`, `-9999.0` (off) | Keep this source signal-to-noise range, including its endpoints. | `half_light_flux`, `half_light_area` |
| `zplow`, `zphigh` | `0`, `5` | Keep source photo-z strictly between the active limits. | `zp` |
| `starcut` | `16` | Require at least this number of stars. | `nstar` |
| `chi2-thresh`, `psf-chi2-mltp` | `0.01`, `-9999.0` (off) | Keep the corresponding quality value at or below the threshold. | `expo-chi2` and `poly_chi2`, respectively |
| `flagcut` | `-9999.0` (off) | Keep `flag × sigma` at or below the threshold. | `flag`, `sigma` |
| `imaxcut`, `jmaxcut` | `64`, `64` | Keep each value strictly below its active limit. | `imax`, `jmax` |
| `r-half-thresh` | `-9999.0` (off) | Require a source-to-PSF size ratio above this threshold. | `half_light_area`, `psf_fwhm` |
| `star-bar-mltp`, `expo-bar-mltp` | Both `-9999.0` (off) | Set the global or per-exposure star rejection cut. Per-exposure selection takes precedence when both are enabled. | `mag-stellar-locus`, `half_light_flux`, `half_light_area`, `psf_fwhm`. The per-exposure cut also requires `expo-num`. |
| `ccd-cut` | `[]` (off) | Exclude rows with any of the listed CCD IDs, across all exposures and shear catalogs. | `ccd-num` |
| `max-dup` | `5` | Set a positive integer maximum for adjacent rows with the same source position. Blocks over the limit are dropped. When disabled, the reader processes each row directly and skips duplicate detection and buffering. | `ra`, `dec` |

The default `ccd-cut` is an empty list. Enter nonnegative CCD IDs in a list, such as `ccd-cut = [2, 31, 53, 61]`, to exclude those CCDs from measurement and self-calibration. A single ID still uses brackets, such as `ccd-cut = [2]`. Set `ccd-num = 19` if your `CCD_NUM` is in the 19th column. Use `[]`, a blank value, `null`, or `-9999.0` to disable the cut. Blank, `null`, and `-9999.0` entries inside a list are skipped.

## Calibration

| Key under `[calibration]` | Default | What to set |
| --- | --- | --- |
| `fd-corrected` | `false` | Set to `true` if field distortion was already removed from input `g1` and `g2`. |
| `self-calibrate` | `true` | Estimate calibration values from this run. Set to `false` to use manual values. |
| `m1`, `m2`, `c1`, `c2` | `0` | Supply manual values when automatic calibration is off. Use `m1` and `m2` greater than `-1`. |
| `gf-lim` | `0.0015` | Set the maximum absolute field distortion for each component. A positive value also sets the automatic calibration range from `-gf-lim` to `+gf-lim`. With this cut disabled, automatic calibration uses `0.0015` for the half-range. |
| `selfcal-fd-bins` | `21` | Number of field-distortion intervals per component when automatic calibration is on. |
| `selfcal-pdf-bins`, `selfcal-min-count` | `4`, `6` | Keep the defaults for a standard automatic calibration. |
| `selfcal-search-scale` | `10.0` | Finite positive, dimensionless multiplier of the initial PDF-SYM half-width. Each FD bin and component computes its own seed, using the same formula as ESD. |

Remove the retired `pdf-search-width` and `selfcal-search-width` keys from existing INI files to avoid an `Unknown setting` error. Omitting the new scale keys or setting them to `10.0` reproduces the previous initial intervals. To reproduce the old source selection when an INI omitted cuts, copy the corresponding thresholds from the example INI.

## Fit and figure

| Key under `[fit]` | Default | What to set |
| --- | --- | --- |
| `input` | unset | In `stage = fit`, set a path to a `*_measurement.bin` from another run. The default is the snapshot derived from `[run] output` and `output-dir`. A later `pull` follows the fit's saved reference. Set this key in `pull` to locate the same snapshot after moving it. |
| `walkers` | `72` | Even number, at least `10`. |
| `steps`, `burn-in` | `10000`, `1000` | Steps per walker and initial steps to discard. Use fewer discard steps than total steps. |
| `ensembles`, `seed` | `4`, `12771` | Number of independent fit runs and the nonnegative seed. |
| `profile-draws` | `4096` | Maximum number of retained chain positions sampled to compute profile bands. The archive preserves every selected position and includes the global best curve. |
| `reduced-shear-order` | `2` | Add the first two convergence terms to the model. Use `1` for a first-order comparison, or `0` explicitly for the historical uncorrected model and legacy measurements. No additional sampling parameter is introduced. |
| `reduced-shear-max-kappa` | `0.2` | Explicit weak-model domain prior: absolute centered-reference convergence must be below this value in each fitted bin. Allowed `(0, 0.3]`. This reference is not an upper bound on every displaced lens. |
| `reduced-shear-max-tail` | `0.001` | Explicit weak-model domain prior: a conservative upper bound on the geometric offset fraction with convergence at least `0.5` must be below this value. Allowed `(0, 0.01]`. This is not a PDF-SYM truncation-error bound. |
| `python-path` | unset | Optional directory containing Python packages for fitting or plotting. |

The fit reads version 3 measurement snapshots with reduced-shear response coefficients and diagnostics. Version 2 snapshots remain readable, but corrected fits require a new measurement; `reduced-shear-order = 0` explicitly permits a historical fit. Missing or invalid response bins raise an error rather than silently using mean source geometry. Set `[measurement] jackknife-weight` to `equal` or `pair` to choose the covariance for this fit. Omitting the setting uses the weight recorded by the measurement.

The response preflight lists **all** unavailable fitted bins with their radius, pair count, status, pilot size and H/V when defined. `missing` means no response is stored. A status such as `too_few`, `weak_response` or `unstable_response` means measurement was attempted but the current estimator did not validate it. Turning `reduced-shear-response` on again or rerunning only `fit` cannot reconstruct these responses. To investigate, rerun `--stage measure` with `reduced-shear-response = true` and `reduced-shear-diagnostics = true`. The diagnostic export supplies inputs for a separate calibration study; it does not automatically make a failed response valid. See [diagnostic outputs](RESULTS.md#reduced-shear-diagnostic-samples).

The correction uses fixed observed ESD and covariance and precomputed mixed density moments. Its validity limits are additional domain priors. Review the saved diagnostics if the posterior approaches either boundary, conditional response noise is appreciable, or signed PDF-SYM responses are strongly amplified. See [reduced-shear method and limitations](../dev/REDUCED_SHEAR.md).

In `[plots]`, set `title` to override the center-based ESD figure title, or set `esd-plot` to choose a different `.png` path for `pull`. With `output-dir` set, a relative `esd-plot` starts from that directory. The default figure names follow the ESD table name. [Result files](RESULTS.md)
