# Configuration

Pass the configuration file path to `esd_bcg_mpi`. When the path is omitted, the program opens `esd.ini` in the launch directory. Omitted keys use their defaults where available. Relative paths in the INI start from the launch directory, with the output path rules below.

The release archive includes an annotated template with every supported INI key. A `#` after a value starts an inline comment. Use single or double quotes to keep a literal `#` in a path or title. [INI template](../code/esd.example.ini)

## Run paths

| Key under `[run]` | What to set |
| --- | --- |
| `stage` | `all` runs `measure`, `fit`, and `pull` in order and is the default. `measure` creates the binary measurement snapshot. `diagnose` computes covariance and cross-shear tests directly from this snapshot without CAMB or MCMC. `fit` reads it and writes the full chain and profile draws. `pull` reads both stages and exports the figures and table. Use `--stage` to override the INI for one launch. |
| `group-entry` | `file` (compiled default) loads one precomputed group table. `list` loads Group, Galaxy and Member files. |
| `group-list`, `group-file` | Both paths may be set. Only the selected path is read. Both default to `group_catalogs.list`. File mode interprets its contents as a single group table. [Input formats](INPUTS.md) |
| `shear-list` | Path to the shear list (default `shear_catalogs.list`) for both lens input modes. |
| `output-dir` | Result directory, default `results`. The measurement snapshot goes in `measurement/`, the two fit archives go in `fit/<prefix>/`, and plots and the ESD table go in the result directory. |
| `output` | Name of the exported ESD table and source of the shared file prefix, by default `ESD_results.dat`. Use a filename with `output-dir`. If `output` includes a directory and `output-dir` is omitted, that directory takes precedence. Set `output-dir` to blank to write a bare filename in the launch directory. |
| `cache` | Optional path to save and reuse resolved centers. Non-BCG centers add `_group`, `_lwc` or `_nwc` before the extension. |
| `scratch-dir` | Directory for temporary files. The default is `.bcg_scratch` inside `output-dir` or beside the ESD table when `output-dir` is omitted. On a multi-node run, use a shared location with sufficient free space. |
| `memory-mb` | Buffer budget per process in MiB. Default `512`, minimum `64`. |

## Group sample and measurement

| Key under `[measurement]` | Default | What to set |
| --- | --- | --- |
| `center` | `bcg` | `bcg` for the brightest member, `lwc` for the luminosity-weighted center, `nwc` for the number-weighted center, or `group` for the catalog position in a single file. |
| `z-min`, `z-max` | `0.3`, `0.4` | Group redshift range. The lower limit is included and the upper limit is excluded. |
| `logm-min`, `logm-max` | `13.0`, `13.2` | Group catalog mass range in base-10 log of solar masses divided by `h`. The lower limit is included and the upper limit is excluded. |
| `r-min`, `r-max` | `0.05`, `50.0` | Projected radius range in comoving Mpc divided by `h`. The lower limit is included and the upper limit is excluded. |
| `n-r-bins` | `20` | Number of radial bins, up to `256`. Measurement alone needs at least one bin. The fit needs at least six bins with complete jackknife measurements. |
| `dz-min` | `0.2` | A source must be more than this redshift difference behind its group. |
| `dz-err-k` | `0` | Add this factor times the source photo-z error to `dz-min`. Set `0` or `-9999.0` to use `dz-min` alone. |
| `n-jack` | `200` | Target number of sky regions for measurement uncertainties. Use at least `2` for measurement only or `7` for `all`. The fit needs more usable regions than fitted radial bins. |
| `pdf-min-pairs` | `160` | Use the SNR_F mean below this full-annulus pair count. Zero disables this criterion. |
| `pdf-min-sources` | `80` | Use the same mean below this number of distinct source positions across all ranks. Zero disables this criterion. |
| `mean-snrf-scale` | `7.0` | Positive SNR_F scale in the mean weight. It does not impose a source cut. |
| `pdf-bins` | `4` | Ordinary PDF-SYM internal boundaries. Four boundaries give five absolute-residual intervals. |
| `pdf-rise` | `20.0` | Positive quarter-point rise above the midpoint for the ordinary search. |
| `pdf-sparse-bins` | `1` | Local PDF-SYM internal boundaries. One boundary gives two absolute-residual intervals. |
| `reduced-shear-response` | `false` | Save the PDF-SYM response or analytic mean response to pair geometry. PDF-SYM adds one pair scan for constant geometry and two otherwise. Means reuse the measurement sums. Required for corrected fits; it does not change the ESD or its jackknife replicas. |
| `reduced-shear-diagnostics` | `false` | With response measurement enabled, save at most 65,536 calibrated tangential pair records for each nonempty PDF-SYM bin whose response failed. Smaller bins are saved completely. Adds one scan of each failed bin and a bounded export buffer; does not change ESD, response coefficients, validity checks, or the fit. Each measurement gets a separate diagnostic directory and a copy of its matching snapshot. |
| `pdf-sparse-max-pairs` | `3000` | After the mean check, select local PDF-SYM up to and including this count. Zero disables the local search. |
| `pdf-sparse-rise` | `5.0` | Positive rise in the PDF-SYM cost from the smoothed minimum to each side of the local interval. The quadratic uses 200 unsmoothed trials. |
| `pdf-search-scale` | `10.0` | Finite positive, dimensionless multiplier of the initial PDF-SYM half-width. The full sample and every jackknife replica compute their own seed for each radial bin and component. |
| `jackknife-weight` | `equal` | Equal sky-region weighting by default. Choose `pair` for per-radius deleted pair fractions. A fit can override the recorded measurement weight. Pull uses the fitted mode. |
| `jackknife-max-failed` | `0` | Maximum failed deletions per bin. With pair weights this counts only regions that deleted pairs. |

An empty annulus has no estimate. For each nonempty annulus the program selects the mean when **either** minimum is missed. Equality passes the corresponding minimum. The other annuli use local or ordinary PDF-SYM. This decision applies to both components and every deletion. Real and random catalogs make their own choices. The measurement log reports the estimator and its scale or boundaries.

The mean requires `int-SNR_F` in `[shear_columns]`. Set both minima to zero for a PDF-only run. To reproduce the previous measurement defaults also set `pdf-sparse-max-pairs = 1000`, `pdf-sparse-bins = 4`, `n-jack = 400` and `jackknife-weight = pair`. These measurement controls do not change the calibration PDF settings. See [the weighting formula](../dev/MEASUREMENT.md#snr_f-mean).

With `dz-err-k` enabled, pairs require `z_source > z_lens + dz-min + dz-err-k × z_error` and a nonnegative source photo-z error. Set the error column with `ext-zp-err`. Its optional quality limits can be applied independently of `dz-err-k`.

Each PDF-SYM search starts at \(s_{\rm mean}\pm k\,w_{\rm seed}\), where \(s_{\rm mean}=\sum G/\sum D\), \(w_{\rm seed}=\sqrt{\sum(G-s_{\rm mean}D)^2/\sum D^2}\), and \(k\) is `pdf-search-scale`. Both solvers can expand this interval. The ordinary solver compares the quarter points with the midpoint plus `pdf-rise` (20 by default). The sparse solver searches for the nearest crossings of the configured rise around a resolved minimum. A value of 20 in the sparse solver therefore uses a different interval rule. Changing these controls requires a new measurement. [Search details](../dev/MEASUREMENT.md#pdf_sym-estimates)

Use matching cosmology settings when comparing samples. The defaults are `omega-m` at `0.315`, `h` at `0.674`, `sigma8` at `0.811`, `omega-b-h2` at `0.02237`, `spectral-index` at `0.965`, and `neutrino-mass` at `0.06` eV. The program generates its fit inputs from these settings.

## Photometric redshift calibration

The optional [dual redshift calibration](PHOTOZ.md) uses `[photoz_calibration]`, `[photoz_lens_columns]` and `[photoz_source_columns]`. It defaults to disabled. With the module enabled, specify `group_columns.richness` for lists or `grp-richness` for a single file, and map `ext-zp-err`, `ext-mag-i` and `ext-color` on the science sources.

## Random lens catalog

Set `enabled = true` in `[random_catalog]` during measurement to subtract the full random tangential and cross ESD from the full lens signal. The random catalog should use the real lens sample's angular coverage and redshift distribution. The input is whitespace-delimited with optional blank lines and `#` comments. Both catalogs use the same shear cuts, calibration and radial bins.

| Key | Default | Meaning |
| --- | --- | --- |
| `enabled` | `false` | Measure the supplied random centers and save their estimates with the measurement. |
| `jackknife` | `true` | Delete the same sky region from both catalogs in each replica. Set to `false` to measure the full random catalog once per radial bin and reuse that value in every replica. Ignored when `enabled = false`. |
| `path` | unset | Random catalog path, relative to the launch directory when supplied as a relative path. |
| `ra` | `1` | One-based right ascension column in degrees, in the range `[0, 360]`. |
| `dec` | `2` | One-based declination column in degrees. |
| `zp` | `3` | One-based lens redshift column. Rows are selected in `[z-min, z-max)`. |

With `jackknife = true`, both catalogs delete region i. Under pair weighting the default covariance subtracts their independently weighted contributions for each region. With `jackknife = false`, it uses `L(-i) - R(full)`. The fixed offset cancels from the covariance, leaving the real-lens covariance. This saves the random deletion fits and omits the random variance and lens–random cross-covariance. Error bars can change, especially at large radii. The lens summary and the reduced-shear response come from real lenses.

The measurement snapshot records the choice. Rerun `measure` or `all` to switch modes. Separate `fit` and `pull` runs use the saved mode and do not need the random catalog.

## Single group table columns

`group-entry = file` uses `[group_file_columns]`. The separate Group, Galaxy and Member column sections apply only in list mode. [Single-table example and required columns](INPUTS.md#single-group-table)

| Key | Default | Meaning |
| --- | --- | --- |
| `fmt-delimiter` | `whitespace` | Choose `whitespace`, `comma` or `tab`. |
| `fmt-header` | `true` | Read column names from the first line. Without a header, only positive one-based numbers are allowed. |
| `fmt-mass-format` | `log10` | Choose `log10` or `linear` for both mass fields. Halo masses use solar masses divided by `h`. |
| `fmt-stellar-mass-format` | blank | Override the format for BCG stellar mass only. |
| `fmt-stellar-mass-unit` | `h2_msun` | Choose `h2_msun` (Msun/h²), `h1_msun` (Msun/h) or `msun` (Msun). |

If no selectors are given, each of `[group_file_columns]`, `[shear_columns]`, `[external_columns]` and the two photo-z column sections uses its own layout from [the example](../code/esd.example.ini). Providing any selector in a section replaces that layout, so custom catalogs only need their own columns. Format and path keys are independent.

Map each `grp-*` key with the same selectors as [shear columns](#shear-columns). Use lowercase letters, digits and hyphens in keys. Header names retain their original spelling. Every nonempty mapping enables [numeric validation](INPUTS.md#numeric-validation), including mappings for inactive centers. A blank or omitted mapping is allowed unless the center, sample limits or an active cut needs that field. Any additional numeric column can use a custom key such as ``grp-richness = `Ngal`, 13``.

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

## Shear columns

Rank 0 resolves every nonempty mapping in `[shear_columns]` and `[external_columns]` against the first catalog. A selector can use a backtick-quoted header name, a one-based integer column number, or one of each separated by a comma in either order. Leave an unused mapping blank.

| Mapping | Behavior |
| --- | --- |
| ``int-g1 = `FQ_G1` `` | Find the unique column labeled `FQ_G1`, ignoring case. A missing or ambiguous name raises an error. |
| `int-g1 = 5` | Read column 5 after validating the position against the header width. |
| ``int-g1 = `FQ_G1`, 5`` | Read column 5 after verifying that its header matches `FQ_G1`. Other columns can have the same name. |

In a cut, use the exact `int-*` or `ext-*` configuration key, including its capitalization. Additional keys can map any numeric column. Blank mappings cannot be referenced by active rules.

`ext-color` also accepts an expression such as ``ext-color = `bdf_mag_r` - `bdf_mag_i` ``.
Backticks here identify physical header labels, matched without regard to case.
Each label must be unique. Expressions use the same arithmetic and functions as cuts.
Invalid inputs or invalid arithmetic drop that row before duplicate grouping.
Use `` `ext-color` `` in a cut to refer to the result. Single-column selectors
and the separate `photoz_source_columns.color` mapping keep their usual meaning.

A ring selected for the weighted mean also needs ``int-SNR_F = `SNR_F` `` or an equivalent column position. Omitting it leaves PDF-only measurements available. A selected mean with a missing mapping stops with a configuration error. Measurement requires `int-g1`, `int-g2`, `int-de`, `int-h1`, `int-h2`, `int-gf1`, and `int-gf2`. The stellar-bar cut also requires `int-half_light_flux`, `int-half_light_area`, and `int-psf_FWHM`. Every nonempty `int-*` and `ext-*` mapping enables [numeric validation](INPUTS.md#numeric-validation), even when all cuts are disabled. [Input formats](INPUTS.md#shear-catalogs)

### External columns

Use the same selectors under `[external_columns]`, such as ``ext-zp = `ZPHOT` ``. Put all ranges under `[cut]`.

| Key | When required |
| --- | --- |
| `ext-ra`, `ext-dec`, `ext-zp` | Measurement needs RA, Dec, and source photo-z. |
| `ext-zp-err` | Required when `dz-err-k` is active. |
| `ext-mag-stellar-locus` | Required for global or per-exposure stellar-bar cuts. |
| `ext-expo-num` | Required for the per-exposure stellar-bar cut. |
| `ext-ccd-num` | Required for a nonempty `ccd-cut`. |

Additional keys such as ``ext-expo-chi2 = `Chi2` `` and ``ext-mag-i = `MAG_I` `` can supply data to cuts. To filter the magnitude example, use a rule under `[cut]` with the expression `ext-mag-i` enclosed in backticks and limits `10` and `30`.

## Source cuts

Source cuts default to disabled. The example INI explicitly enables the previous example thresholds and uses inclusive endpoints. Required coordinate and numerical validity checks and the lens–source pairing criteria apply independently.

Use `cut-<name> = [expression, lower limit, upper limit]` under `[cut]`. Quote every column reference with backticks and include the full configuration key. Each enabled rule acts on one group row (`grp-*`) or one source row (`int-*` and `ext-*`). Use separate rules for groups and sources. Group rules require `group-entry = file` and run before pairing. They use raw input values and apply in addition to the measurement redshift and log-mass limits. A rule can use any mapped quantity, including a coordinate from an unselected center.

```ini
[cut]
cut-snr = [`int-half_light_flux` / sqrt(`int-half_light_area`), 10, null]
cut-zp = [`ext-zp`, 0, 5]
cut-snr-or-stars = [`int-SNR_F` >= 8 || `int-nstar` >= 20, 1, 1]
```

Ranges under `[cut]` include both endpoints. A blank, `null`, or `-9999.0` in a bound slot means unbounded. Two unbounded slots disable the range rule. You can also disable a complete cut by leaving it blank or setting it to `[]`, `null`, or `-9999.0`. All enabled rules must pass.

Expressions support parentheses, scientific notation, arithmetic `+ - * / % ^`, comparison `< <= > >= == !=`, and logical `! && ||`. Multiplication, division, and remainder bind more tightly than addition and subtraction. Power is right-associative and binds more tightly than unary operators. Comparisons and logical operators return `0` or `1`. Logical AND and OR short-circuit. Functions are `sqrt`, `abs`, `min`, `max`, `log`, `log10`, `exp`, and `pow`. Rows whose evaluated expressions encounter a domain error or produce a non-finite result fail the rule.

| Specialized key under `[cut]` | Default | Behavior |
| --- | --- | --- |
| `max-dup` | `-9999.0` | A positive integer caps the size of adjacent same-position groups. Disabled mode reads rows directly. |
| `ccd-cut` | `[]` | Exclude the listed nonnegative CCD IDs. Set `ext-ccd-num` to the CCD ID header name. |
| `pixel-scale` | `0.2628` | Positive arcsec per pixel, used only for stellar-locus cuts. Verify the image scale and PSF FWHM units together. |
| `star-bar-mltp`, `expo-bar-mltp` | `-9999.0` | Set global or per-exposure stellar rejection thresholds. Per-exposure selection takes precedence when both are enabled. |

A scalar threshold below `-999.0` disables its specialized cut. A blank, `null`, or `-9999.0` list element is skipped in `ccd-cut`.

## Calibration

| Key under `[calibration]` | Default | What to set |
| --- | --- | --- |
| `fd-corrected` | `false` | Set to `true` if field distortion was already removed from input `g1` and `g2`. |
| `selfcal-weight` | `row` | With self-calibration enabled choose equal source rows or `beta-sum` for the sum of inverse critical densities over accepted real pairs per row. Remeasure to change it. |
| `self-calibrate` | `true` | Estimate calibration values from this run. Set to `false` to use manual values. |
| `m1`, `m2`, `c1`, `c2` | `0` | Supply manual values when automatic calibration is off. Use `m1` and `m2` greater than `-1`. |
| `gf-lim` | `-9999.0` (off) | Set the maximum absolute field distortion for each component. A positive value also sets the automatic calibration range from `-gf-lim` to `+gf-lim`. With the catalog cut disabled, automatic calibration uses a grid half-width of `0.0015`. The example INI explicitly sets the cut to `0.0015`. |
| `selfcal-fd-bins` | `21` | Number of field-distortion intervals per component when automatic calibration is on. |
| `selfcal-pdf-bins`, `selfcal-min-count` | `4`, `6` | Number of magnitude bins and minimum rows per FD interval. Each interval uses exact global magnitude quantiles over all MPI ranks. |
| `selfcal-search-scale` | `10.0` | Finite positive, dimensionless multiplier of the initial PDF-SYM half-width. Each FD bin and component computes its own seed, using the same formula as ESD. |

## Fit and figure

| Key under `[fit]` | Default | What to set |
| --- | --- | --- |
| `radius-min`, `radius-max` | unset | Optional lower and upper fit limits in comoving Mpc/h. Leave either side blank for no limit. Require a nonnegative lower limit and a larger positive upper limit. A usable bin must lie entirely inside the interval, including its edges. |
| `hartlap-correction` | `true` | Scale the measurement precision by a single factor. |
| `hartlap-count` | `regions` | Use the smallest valid region count, populated count (`active`) or effective count (`kish`) among fitted bins. |
| `random-covariance` | `separate` | Use per-catalog pair fractions with matched deletions. Use `legacy` for historical real-only fractions. |
| `cross-null-test` | `true` | Export full covariance and nominal cross PTE during pull. |
| `boost-mode` | `off` | `diagnostic` reports normalized pair counts. `count` multiplies the random-subtracted signal by the count ratio. `external` fits an independently calibrated response. All three need random measurements with parent counts. Both corrections require matched random jackknife deletions. See [Boost](SYSTEMATICS.md#boost). |
| `boost-response-file` | unset | Independent PDF-SYM response JSON, read only in `external` mode. |
| `offset-truncated` | `true` | Condition the Rayleigh offset distribution on $R_{\rm off}\le K R_{\rm sig}$ and renormalize it. |
| `offset-cutoff-sigma` | `1.0` | Positive $K$ in units of $R_{\rm sig}$. Used when truncation is enabled. |
| `rsig-prior` | `r180m` | Set to `rs` for $R_{\rm sig}/r_s$ or `r180m` for $R_{\rm sig}/r_{180m}$. The selected ratio is sampled, saved and plotted directly. |
| `prior-logm-min`, `prior-logm-max` | `12`, `16` | Open flat bounds on $\log_{10}(M_{180m}/[M_\odot/h])$. These do not change the lens selection. |
| `prior-c-min`, `prior-c-max` | `1`, `20` | Positive concentration bounds. |
| `prior-fcen-min`, `prior-fcen-max` | `0`, `1` | Bounds on the centered fraction within $[0,1]$. |
| `prior-rsig-min`, `prior-rsig-max` | `0`, `3` | Nonnegative bounds on the selected dimensionless ratio. Changing `rsig-prior` keeps the numerical limits. |
| `prior-bh-min`, `prior-bh-max` | `0.3`, `10` | Nonnegative bounds on the halo bias. |
| `concentration-prior`, `halo-bias-prior` | `off` | Set either or both to a conditional prior JSON path. |
| `halofit-version` | `original` | CAMB nonlinear model. Other choices are `takahashi` and `mead2020`. |
| `input` | unset | In `stage = fit` or `diagnose`, set a path to a `*_measurement.bin` from another run. The default is the snapshot derived from `[run] output` and `output-dir`. A later `pull` follows the fit's saved reference. Set this key in `pull` to locate the same snapshot after moving it. |
| `walkers` | `72` | Even number, at least `10`. |
| `steps`, `burn-in` | `50000`, `10000` | Production steps per walker and initial production steps to discard. Each ensemble first runs a separate pilot of `min(4096, steps)` steps. |
| `ensembles`, `seed` | `40`, `12771` | Number of independent fit runs and the nonnegative seed. |
| `profile-draws` | `4096` | Maximum number of retained chain positions sampled to compute profile bands. The archive preserves every selected position and includes the global best curve. |
| `reduced-shear-order` | `0` | Order `0` omits the correction. Use `2` to add the first two convergence terms to the model. Use `1` for a first-order comparison, or `0` explicitly for the historical uncorrected model and legacy measurements. No additional sampling parameter is introduced. |
| `reduced-shear-max-kappa` | `0.2` | Explicit weak-model domain prior: absolute centered-reference convergence must be below this value in each fitted bin. Allowed `(0, 0.3]`. This reference is not an upper bound on every displaced lens. |
| `reduced-shear-max-tail` | `0.001` | Explicit weak-model domain prior: a conservative upper bound on the geometric offset fraction with convergence at least `0.5` must be below this value. Allowed `(0, 0.01]`. This is not a PDF-SYM truncation-error bound. |
| `python-path` | unset | Optional directory containing Python packages for fitting or plotting. |

All five flat priors use finite, strictly ordered open bounds. Keep `concentration-prior` and `halo-bias-prior` at `off` for a flat fit. For a flat $0<R_{\rm sig}/r_s<10$ with a cutoff at $R_{\rm sig}$, use `rsig-prior = rs`, `prior-rsig-min = 0`, `prior-rsig-max = 10`, `offset-truncated = true` and `offset-cutoff-sigma = 1`. These fit settings can be changed using an existing measurement snapshot.

Each independent ensemble learns a proposal from its own discarded pilot. The mixture is fixed before production. Use at least two ensembles to compare chains. Read the [saved diagnostics](RESULTS.md#independent-ensemble-checks) before interpreting individual modes.

Measurement snapshots from version 3 onward include reduced-shear response coefficients and diagnostics. Version 2 snapshots can use `reduced-shear-order = 0` for a historical fit. Missing or invalid response bins raise an error for a reduced-shear fit. Set `[measurement] jackknife-weight` to `equal` or `pair` to choose the covariance for this fit. Omitting the setting uses the weight recorded by the measurement.

The response preflight lists **all** unavailable fitted bins with their radius, pair count, status, pilot size and H/V when defined. `missing` means no response is stored. A status such as `too_few`, `weak_response` or `unstable_response` means measurement was attempted but the current estimator did not validate it. Turning `reduced-shear-response` on again or rerunning only `fit` cannot reconstruct these responses. To investigate, rerun `--stage measure` with `reduced-shear-response = true` and `reduced-shear-diagnostics = true`. The diagnostic export supplies inputs for a separate calibration study; it does not automatically make a failed response valid. See [diagnostic outputs](RESULTS.md#reduced-shear-diagnostic-samples).

The correction uses fixed observed ESD and covariance and precomputed mixed density moments. Its validity limits are additional domain priors. Review the saved diagnostics if the posterior approaches either boundary, conditional response noise is appreciable, or signed PDF-SYM responses are strongly amplified. See [reduced-shear method and limitations](../dev/REDUCED_SHEAR.md).

In `[plots]`, set `title` to override the center-based ESD figure title, or set `esd-plot` to choose a different `.png` path for `pull`. With `output-dir` set, a relative `esd-plot` starts from that directory. The default figure names follow the ESD table name. [Result files](RESULTS.md)

See [systematics controls and JSON formats](SYSTEMATICS.md) for usage, units, and interpretation.
