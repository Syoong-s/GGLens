# FQ GGLens

FQ GGLens measures the excess surface density (ESD) of galaxy groups from configurable lens catalogs and Fourier Quad shear catalogs. With `group-entry = file` a [single group table](doc/INPUTS.md#single-group-table) can supply precomputed centers, including the catalog group position. The default is `group-entry = file`. The optional `group-entry = list` layout matches DESI Legacy Imaging Surveys DR9. Choose the brightest central galaxy (BCG), the luminosity-weighted center (LWC), or the number-weighted center (NWC) for each run.

Run measurement, fitting, and export together or as independent stages. Use [diagnose](doc/SYSTEMATICS.md) for covariance and cross-shear checks on an existing measurement. Measurement and fitting save binary snapshots. The `pull` stage reads those snapshots and produces the ESD figure, ESD data table, and five-parameter posterior figure.

The measurement uses an [SNR_F weighted mean](dev/MEASUREMENT.md#snr_f-mean) for annuli below either count minimum and PDF-SYM elsewhere. Map `int-SNR_F` in `[shear_columns]` when using the mean. The [measurement settings](doc/CONFIGURATION.md#group-sample-and-measurement) control the thresholds, PDF intervals and jackknife weights.

The default fit uses `[fit] reduced-shear-order = 0`. To include reduced shear, save the response with `[measurement] reduced-shear-response = true` and select order `1` or `2` in the fit. See [the method, domain priors and limitations](dev/REDUCED_SHEAR.md).

| Guide | What it covers |
| --- | --- |
| [Quick start](doc/QUICKSTART.md) | Build, configure, and launch a first run |
| [Input catalogs](doc/INPUTS.md) | Lens catalog layouts and the required shear columns |
| [Configuration](doc/CONFIGURATION.md) | Center choice, sample limits, and optional settings |
| [Photometric redshift calibration](doc/PHOTOZ.md) | Two spectroscopic reference tables, sample coverage, effective counts and model projection |
| [Results](doc/RESULTS.md) | Output filenames, units, and table columns |

Download `FQ_GGLens-v<version>.tar.gz` from GitHub Releases. Run `make -C code` from the extracted archive or repository root to build `code/esd_bcg_mpi`. Use the bundled `code/esd.example.ini` as a template for your run. Open the matching tag for these guides. [Example configuration](code/esd.example.ini)

FQ GGLens is distributed under the [MIT License](LICENSE).
