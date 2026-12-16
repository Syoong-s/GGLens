# Dual photometric redshift calibration

This optional module uses two independent calibration samples with paired photometric and spectroscopic redshifts. It estimates how redshift errors change the amplitude and physical radius of the ESD prediction. The measured PDF-SYM ESD, random subtraction, jackknife replicates and covariance stay in observed coordinates.

## First run

Start from [esd.example.ini](../code/esd.example.ini). Set the two input paths, map the science columns below and switch `enabled` to `true`. The example uses whitespace-separated data, no header and one-based column numbers.

```ini
[photoz_calibration]
enabled = true
mode = diagnose
selection = unknown
method = rake
passes = 3
min-pair-coverage = 0.95
min-neff-lens = 1000
min-neff-source = 3000

[photoz_lens_columns]
path = lens_spec.dat
ra = 1
dec = 2
z-phot = 3
z-spec = 4
log-mh = 5
richness = 6

[photoz_source_columns]
path = source_spec.dat
ra = 1
dec = 2
z-phot = 3
z-spec = 4
z-phot-err = 5
mag = 6
color = 7
```

1. Run `--stage measure`. Read the three `*_photoz_*.dat` tables under `measurement/`. The diagnostic mode saves a candidate projection. A fit in this mode uses the ordinary model.
2. Review target selection and failures. Keep `selection = unknown` if representative sampling is uncertain. Use `biased` for a known unresolved selection problem. Use `verified` only when you have checked the selection, including redshift failures at fixed photometric properties. This is an input declaration. The software cannot infer it from successful spectra alone.
3. Once verified, record `selection = verified` during measurement. A measurement that already recorded verification can be reused directly. To apply the correction, set `enabled = true` and `mode = apply` for `--stage fit` or `all`. A fit refuses an unverified snapshot, an explicitly biased selection, a missing response or any **fitted** bin below a threshold. The raw measurement stays available. When changing the sample, columns, selection declaration, sky cuts or weighting, rerun measurement. A change in fit range or thresholds alone only needs a new fit.
4. Run `--stage pull` to render the archived fit. It uses the saved projection even if the INI has since changed. The independent `--stage diagnose` command still reports measurement covariance and systematics. Photo-z tables are written during measurement.

## Catalogs

Each row must refer to one object with both redshifts. Supply reliable redshifts and consistent photometry. A group reference redshift must represent the group system. Spectra can be in different fields from the measurement. The program never matches the two reference files to each other or to science objects by proximity.

| Quantity | Convention |
| --- | --- |
| `ra`, `dec` | Degrees, RA in [0,360) and Dec in [−90,90] |
| `z-phot`, `z-spec` | Redshifts up to 5. Positive except that a source reference redshift of zero is allowed |
| `log-mh`, `richness` | Group log10 mass in solar masses divided by h, and nonnegative richness. Use the same mass estimator and richness definition as in the sample selection |
| `z-phot-err`, `mag`, `color` | Nonnegative absolute redshift uncertainty, magnitude and color on the science photometric system |
| Optional `id` | Integer identifier unique across the table. If absent, exact RA and Dec identify duplicates. The first qualifying row wins |
| Optional `weight` | Nonnegative base weight, default 1. Zero removes a row. Preselect reliable spectra before use |

Both files accept `fmt-delimiter = whitespace`, `comma` or `tab`. With `fmt-header = true`, provide column names in backticks, positions, or both. For example, use ``z-spec = `ZBEST`, 4``. The paths follow the ordinary launch directory convention. Bad mapped data or an empty selected calibration table stop the run.

For each reference table, optional `z-phot-min` and `z-phot-max` describe known observable selection boundaries. The source table also accepts `mag-min` and `mag-max`. Lower limits are inclusive and upper limits exclusive. These restrict the region counted as covered and leave the science denominator intact. The group calibration table also uses the measurement photo-z and log mass interval. Never set photo-z limits to mimic a cut on true redshift.

Map these science catalog properties as well.

- For `group-entry = list`, set `[group_columns] richness` to the group column index. For `file`, set `[group_file_columns] grp-richness`. The ordinary redshift and halo mass mappings supply the other lens properties. Existing center caches lack richness, so enabled runs resolve centers directly without overwriting those caches.
- Set `ext-zp`, `ext-zp-err`, `ext-mag-i` and `ext-color` in `[external_columns]`. The error is required even with `dz-err-k = 0`. Negative science errors are unsupported. The usual selection rules continue to determine which sources actually pair with lenses.

## Estimator and scope

Rank zero deduplicates the spectra and distributes occupied cell keys. Each rank accumulates histograms while processing the existing real-lens pairs. Science rows include the exposures used by the measurement. Spectroscopic sample sizes count unique calibration objects. Random centers contribute only to the ordinary random subtraction.

The fine keys are fixed for this implementation. All bin indices below start at zero relative to their stated origin and use the floor of the scaled coordinate.

| Side | Fine redshift | Other indices |
| --- | --- | --- |
| Lens | Width 0.01 from zero | Log mass width 0.36 from 13.27. Richness split at 10 and 25 |
| Source | Width 0.02 from zero | Magnitude width 0.75 from 20.875. Color width 0.55 from −0.025. Relative error split at 0.05 for error divided by 1 + photo-z |

Coverage requires a populated joint cell and all three marginal keys. The lens joint cell uses redshift width 0.02, mass and richness. The source joint cell uses redshift width 0.10, adjacent pairs of magnitude bins, color and error class. Bin edges and definitions affect coverage. Check them against the survey before adopting the simulated thresholds.

Let the nonnegative pair weight be the magnitude of the tangential response times observed inverse critical surface density, `a = |(de + U_t) beta_obs|`. Actual accepted pairs already encode angular area and redshift selection. The additional area factor used in a uniform-sky simulation would double count geometry here. Coverage is the fraction of total real-pair weight in which both endpoints are supported. Signed responses make this a proxy for PDF-SYM sensitivity. Inspect the fraction of negative response in each bin.

The program balances the two reference tables separately. Each update multiplies the current spectrum weight by its target histogram fraction divided by the current weighted fraction. It first matches the covered parent population. For each radial bin, a second set of passes starts from the parent weights and targets the covered pair-response marginals. This accounts for repeated participation in the measured signal without multiplying the independent spectrum count.

- Lens marginals are redshift interval of width 0.1 by mass, that interval by richness, and fine photo-z.
- Source marginals are magnitude by color, relative error class, and fine photo-z.
- The fine redshift marginal closes every pass. Empty cells receive no extrapolated weight. Inspect residual imbalance after the requested number of passes.

For each endpoint, normalized final weights give the effective number of spectra as `1 / sum(w_i^2)`. This count is independent of jackknife regions. For each fine observed redshift pair, the code computes the ratio of summed true and observed lensing efficiencies with these weights. It uses source upper-tail sums in comoving distance and inverse distance. Foreground sources contribute exactly zero true efficiency. It combines blocks by their observed response fractions. This approximation treats the two conditional redshift errors as independent and uses the selected marginals within each block.

Lens distance ratios are compressed into 33 bins in a transformed log distance coordinate, using weighted geometric means within bins. At measured radius R the prediction is

```text
prediction(R) = sum_j K_j(R) * model(R * scale_j)
scale_j = chi_true / chi_phot  within the compressed node
D(R) = sum_j K_j(R)
```

A flat model is diluted by D. For a general profile the fit projects all components before evaluating the likelihood. Smooth display radii interpolate adjacent kernels in log radius. The original reduced-shear response coefficients stay fixed at the observed bin and the weak-domain limits apply at every contributing node. A separate boost calibration must describe a distinct effect to avoid counting the same contamination twice.

## Output and interpretation

For `output = sample.dat` the measurement directory includes the following products.

- `sample_photoz_coverage.dat` lists counts, lens, source and joint coverage, both effective counts, active spectra, normalized weight maxima and percentiles, residual marginal imbalance, negative-response fraction, D and status. The residual is the maximum total variation over the three marginals. The largest missing fine cell per side is shown in comment lines, followed by its fraction of all response. Cell order follows the fine keys above, with a trailing zero for lenses.
- `sample_photoz_weights.dat` records target, base and final fractions. Bin 0 is the parent distribution. Axis 0 is fine redshift. Axes 1 and 2 are the two remaining marginals in the order listed above.
- `sample_photoz_kernel.dat` gives radial bin number, distance ratio and weight for each positive node. Snapshot v8 stores the same kernel, verification flag, coverage and both effective counts. Earlier measurements can still be used with calibration disabled. The archived fit stores the exact selected kernels so standalone fitting and export need no external spectra.

The default thresholds are planning values from simulations targeting a roughly 2% calibration error budget. A stricter starting point for a 1% budget is 0.98, 3000 and 8000. Larger scatter may require 0.99, 5000 and 16000. No thresholds bound a hidden selection on true redshift, spectral failures at fixed observables, spatial sample variance or unmodeled correlations. Inspect independent fields and spectral quality cuts when available. The covariance excludes uncertainty in the calibration sample. No clustering-redshift inversion or explicit galaxy-bias correction is performed.

Run `make -C code test-photoz` in a configured MPI and Python environment for the synthetic recovery and archive checks.
