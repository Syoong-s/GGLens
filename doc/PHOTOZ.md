# Dual photometric redshift calibration

This optional module uses two independent calibration samples with paired photometric and spectroscopic redshifts. It estimates how redshift errors change the amplitude and physical radius of the ESD prediction. The measured PDF-SYM ESD, random subtraction, jackknife replicates and covariance stay in observed coordinates.

## Building the DES i-band source reference

Use the DES shear catalogs for the photometric measurements. The input spectra
are DESI DR1 `zall-pix-iron.fits` and OzDES DR2 `OzDES_DR2.fits`. Check the
DESI file against the [release checksums](https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/redux_iron_zcatalog_v1.sha256sum)
before processing. The July 2026 [DESINAME update](https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/deprecated/README)
has the same internal CHECKSUM card as the previous file. For a full-size
catalog the converter requires an exact match to the updated release SHA-256
even when the FITS check succeeds. Other file sizes require a valid FITS checksum.
The converters require NumPy, SciPy and Astropy.

Run from `code/` with a fresh working directory. Set the shell variables to
absolute paths. `DES_DIR` is the directory containing the individual shear
files in the measurement list. Use the same measurement cuts with photo-z
calibration disabled for extraction. The extractor requires a common header
and does not support cuts on a fitted stellar locus.

```bash
make test-des-sources
mkdir -p "$WORK/shards"
mpiexec -n "$RANKS" build/des_source_sample "$INI" "$DES_DIR" "$WORK/shards"
python3 script/des_spectra.py "$DESI" "$OZDES" "$WORK"
python3 script/des_match.py "$WORK" "$OUT" --workers "$THREADS"
```

The scripts use a conservative galaxy selection. DESI requires a primary
GALAXY spectrum with OBJTYPE TGT, ZWARN zero and DELTACHI2 at least 40.
OzDES requires QOP 4 and a galaxy or host target tag. AGN, QSO, stellar,
transient and variable object tags are excluded. Both require a positive
spectroscopic redshift up to 5. There is no cut on the difference between
photometric and spectroscopic redshift.

The default search radius is 0.5 arcsec. Repeated exposures collapse by DES
position and photometry. The converter treats a BDF magnitude of exactly 37.5
in either band as unusable. The converter discards conflicting photometry, spectra
matching multiple DES positions and duplicate spectra spanning more than
`0.001 * (1 + min(z_spec))`. For consistent repeats it keeps the closest match.
Use `--radius` and `--tolerance` to change these two thresholds.

Use the generated `photoz_source.ini` section for the combined `source_spec.dat`.
It gives DES RA and Dec in degrees, DNF photo-z, spectroscopic z, DNF uncertainty,
BDF i magnitude and BDF r minus i, in that order. The files ending in
`_desi.dat` and `_ozdes.dat` partition this same sample after joint deduplication.
`matches.tsv` records the decision and original one-based FITS row for each
candidate. `summary.json` gives counts and percentiles.

Compute the same r minus i color directly when reading the shear catalogs.

```ini
[external_columns]
ext-mag-i = `bdf_mag_i`
ext-color = `bdf_mag_r` - `bdf_mag_i`
```

The DES extractor defaults to this expression when the color mapping is blank.
A separate lens reference and richness mapping are still required.
Keep `selection = unknown` until the spectroscopic selection has been assessed.

## Building a DESI Legacy Imaging Surveys DR8 lens reference

For BCG-centered measurements, the DR8 converter pairs the observed group
redshift with an independent spectrum of the brightest member. That spectrum
is a proxy for the systemic group redshift. Interlopers, velocities within
the halo and spectroscopic selection can bias the result. Keep
`selection = unknown` and start in diagnostic mode.

Use the original `DESI_NGCP_group` and `DESI_SGCP_group` tables and the
12-column `DR8_merged.txt` concatenated in NGC, SGC order. In `code/`, run
the following with absolute paths and a new output directory. `SPEC_DIR`
contains `spectra.bin` and `spectra.json` from the DESI DR1 and OzDES DR2
spectroscopic selection above, before matching to DES shear sources.

```bash
make test-dr8-lenses
mkdir -p "$WORK" "$OUT"
build/dr8_richness "$DR8_DIR" "$WORK" "$OUT"
python3 script/dr8_lenses.py "$WORK" "$SPEC_DIR" "$OUT" --workers "$THREADS"
```

The join checks field-local IDs, group coordinates, redshift and halo mass.
Use `DR8_merged_richness.txt` for the measurement. It preserves all rows and
appends richness as column 13. Set `grp-richness = 13` and leave `grp-id`
blank because the original IDs restart in each cap.

`lens_spec.dat` contains BCG RA and Dec, observed group redshift, BCG
spectroscopic redshift, log halo mass and richness. Use the generated
`photoz_lens.ini` mapping. Matching uses the same default sky radius and
spectral consistency rule as the source reference. Groups missing a finite
BCG stellar mass are excluded from the reference. No threshold on the
difference between observed and spectroscopic redshift is applied.
`lens_matches.tsv` records the original group and FITS row numbers.
`lens_summary.json` defines its survey, cap and status codes.

## First run

Start from [esd.example.ini](../code/esd.example.ini). Set the two input paths, map the science columns below and switch `enabled` to `true`. The example uses whitespace-separated data, no header and one-based column numbers.

```ini
[photoz_calibration]
enabled = true
mode = diagnose
selection = unknown
method = rake
passes = 10
save-support = false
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

Initial coverage requires a populated joint cell and all three marginal keys. The lens joint cell uses redshift width 0.02, mass and richness. The source joint cell uses redshift width 0.10, adjacent pairs of magnitude bins, color and error class. Both the source reference and parent histograms first require `z_phot > z_min + dz_min + k * z_phot_err`, using the configured lens lower bound and the same error coefficient as the pair cut. A disabled coefficient is zero. This cut never uses true redshift. Bin edges and definitions affect coverage. Check them against the survey before adopting the simulated thresholds.

Let the nonnegative pair weight be the magnitude of the tangential response times observed inverse critical surface density, `a = |(de + U_t) beta_obs|`. Actual accepted pairs already encode angular area and redshift selection. The additional area factor used in a uniform-sky simulation would double count geometry here. Coverage is the fraction of total real-pair weight in which both endpoints are supported. Signed responses make this a proxy for PDF-SYM sensitivity. Inspect the fraction of negative response in each bin.

The program balances the two reference tables separately. Each update multiplies the current spectrum weight by its target histogram fraction divided by the current weighted fraction. It first matches the covered parent population. For each radial bin, a second set of passes starts from the parent weights and targets the covered pair-response marginals. This accounts for repeated participation in the measured signal without multiplying the independent spectrum count.

- Lens marginals are redshift interval of width 0.1 by mass, that interval by richness, and fine photo-z.
- Source marginals are magnitude by color, relative error class, and fine photo-z.
- The fine redshift marginal closes every pass. Empty cells receive no extrapolated weight. Inspect residual imbalance after the requested number of passes.

For each endpoint, normalized final weights give the effective number of spectra as `1 / sum(w_i^2)`. This count is independent of jackknife regions. For each fine observed redshift pair, the code computes the ratio of summed true and observed lensing efficiencies with these weights. It uses source upper-tail sums in comoving distance and inverse distance. Foreground sources contribute exactly zero true efficiency. It combines blocks by their observed response fractions. This approximation treats the two conditional redshift errors as independent and uses the selected marginals within each block.

Raking can leave an occupied lens/source redshift block with zero observed
efficiency. Within each radius bin the projection sums the initial response
of all such blocks. If their combined fraction of covered response is at
most `1e-5` (0.001%), it drops them and normalizes the remaining blocks by
their supported response. Larger losses leave the kernel empty and block
application. The cutoff is a conservative numerical policy, not a bound on
selection bias. A zero *true* efficiency still contributes its physical zero.

After raking, both endpoints must still have positive spectral weight in
their coarse joint cell and all three marginal cells. A sparse cross-tabulation
of the two endpoints counts each rejected pair once, including simultaneous
failures on both sides. The projection uses the remaining joint response.
The reference effective counts and residuals describe the raked spectra.
They are not recalculated by fitting the remaining pairs again.

The v3 coverage table reports `coverage_initial` before raking. Of the
initially supported response, `lost_lens` and `lost_source` show overlapping
losses divided by the total real-pair response. Redshift failures take
precedence. The remaining attribute losses divided by the same total give
`lost_attributes`. Subtracting these from `coverage_initial` gives
`coverage_before_projection`. The `missing_z_fraction` denominator is the
initially supported response. The final `coverage` used for the threshold,
snapshot and fit equals `coverage_before_projection - coverage_initial * missing_z_fraction`.
Rerun measurement to use these rules with existing data.

With `save-support = true`, the optional `sample_photoz_support.dat` contains
the fine cell indices and parent counts for each side, then the initial
covered absolute response by radial bin and cell pair. This allows replay
with subsets of the calibration catalogs. The coverage table records the
full denominator as `total_response`. New spectra outside initial support
require a new measurement. This audit output is disabled by default.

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
