# Covariance checks and optional calibrations

## Start from a snapshot

Run from the directory containing the INI and adjust the executable path as needed.

~~~ini
[run]
output-dir = checks
output = sample.dat

[fit]
input = results/measurement/ESD_results_measurement.bin
hartlap-count = regions
random-covariance = separate
cross-null-test = true
boost-mode = off
~~~

~~~bash
mpiexec -n 1 code/esd_bcg_mpi --stage diagnose checks.ini
~~~

`diagnose` reads a measurement snapshot and writes `checks/sample_diagnostics.tsv` and `checks/sample_covariance.npz`. It needs NumPy and SciPy. No chain, CAMB, source catalog or reduced-shear response is needed. Set `python-path` if needed. Use a distinct output directory for each comparison.

`fit` freezes the selected methods and calibration summaries in the chain. `pull` uses those saved choices and verifies the measurement checksum. It writes the two extra files when the saved fit requested a cross test or Boost. The example enables the cross test. Historical chains use the historical random covariance.

The optional `[fit] radius-min` and `radius-max` also apply to `diagnose`. The `radius_selection` metadata gives the requested and actual range and the one-based fitted bins. The tangential covariance and `cross_common` use this selection. `cross_null` continues to cover all usable cross bins. See [measurement statistics](RESULTS.md#lens-statistics-by-radial-bin) for the two measurement-only tables.

## Read the diagnostics

The first TSV comment is JSON, the second gives column names. Radii are comoving Mpc/h and ESD is in comoving h Msun/pc². Bin numbers start at 1. The eight-column ESD table and the TSV signal and error columns include the count correction only in `count` mode. Hartlap scaling affects the fit precision only.

~~~python
import json
import numpy as np

with np.load("checks/sample_covariance.npz", allow_pickle=False) as data:
    meta = json.loads(str(data["metadata"]))
    print(meta["measurement_id"], meta["hartlap"], meta["cross_null"])
    print(data["tangential_bins"], data["tangential_covariance"].shape)
~~~

- `fitted` marks usable tangential bins before any model checks. Tangential covariance follows `tangential_bins`. Cross covariance uses all original bin positions, with NaNs for invalid rows and columns. `cross_null` uses all valid cross bins and `cross_common` uses the intersection with fitted bins.
- `real_removed` and `random_removed` contain deleted pair counts by bin and region. Status arrays have axes (bin, component, full plus deletions). Component order is tangential then cross. Codes 0–3 denote valid, too few pairs, unbracketed and invalid curve. Fixed randoms have no deletion columns.
- Under matched pair weighting, subtract the two independently weighted contributions in each common sky region before forming the covariance. A region empty on one side still contributes on the other. Both sides exclude any failed active deletion before renormalizing. `jackknife-max-failed` counts their union per bin and component. Equal weighting uses the difference replicas. Fixed random subtraction omits random variance and cross terms.
- Per bin, `regions` counts built regions less failures. `active` counts valid populated regions. `kish` uses $(\sum n_i)^2/\sum n_i^2$ from valid deleted pair counts. With separate weights the latter two use the smaller of the two sides. Take the minimum across fitted bins. For $p$ bins a Hartlap-enabled fit requires $N>p+2$ and scales only the measurement precision by $\alpha=(N-p-2)/(N-1)$. Fractional counts are retained. All three choices are sensitivity tests for correlated sky regions.
- The cross statistic is $x^T C_\times^{-1}x$ with degrees of freedom equal to the number of selected cross bins. Singular or indefinite matrices are flagged. Scaled values use the cross selection and appear only when enabled and defined. Both PTEs are nominal. This tests the 45-degree shear component and cannot exclude a multiplicative bias.

## Boost

Use a random catalog with the same angular selection, masks and redshift distribution as the real lenses. Run `measure` with `[random_catalog] enabled = true` and `jackknife = true`. Use `boost-mode = diagnostic` first. The snapshot records parent center counts by common region, including centers with zero pairs. `nz` holds the redshift limits followed by ten counts per catalog. Check both histograms, their total variation and the angular selection separately. The program does not reweight the random catalog.

$B_{\rm count}=(P_L/N_L)/(P_Q/N_Q)$ uses pair counts $P$ and parent counts $N$ in the selected lens sample. Split samples in redshift before measurement when needed. Missing denominators produce NaN. With matched deletions the NPZ includes count ratios, signal replicas and equal-weight delete-one covariance blocks for this joint diagnostic. Incomplete replicas give unavailable joint errors. Fixed randoms give only the central ratio. Masking, blending and magnification can also change this ratio.

### Count correction

~~~ini
[random_catalog]
enabled = true
jackknife = true
path = random_lenses.dat

[fit]
boost-mode = count
~~~

For each bin define $D=L-Q$ from the real and random PDF-SYM estimates. The fit, cross null test, table and plot use $B_{\rm count}D$. Each deletion $r$ recomputes $B_r$ from the remaining pairs and parent centers on both sides. The snapshot stays unchanged. No response file is read. The correction assumes that excess counts trace unlensed sources with comparable estimator response. Inspect ratios below unity carefully. They are used as measured. Avoid correcting the same population again in the photo-z model.

With equal jackknife weights the covariance uses the products $B_r D_r$ directly. The legacy pair option uses the real pair fractions for those products. With separate pair weights, split $B_r D_r = B D_r + (B_r-B)D_r$. The first term uses the separately weighted lens and random contributions multiplied by the full $B$. The second uses common equal-weight deletions because both parent counts can change even in regions without pairs. The two contributions are added per region before forming the covariance, retaining their cross terms. The same procedure applies to the cross component.

In `count` mode, `B_eff` equals `B_count`. The TSV columns `esd`, `sigma`, `cross` and `cross_sigma` already include the correction. The NPZ contains the original random-subtracted `signal_replicas` and the products `corrected_signal_replicas`. Use `tangential_covariance` for the fitted covariance. Run `diagnostic` on the same snapshot to compare unboosted signals.

### External response

`boost-mode = external` needs matched deletion and `boost-response-file` pointing to independent calibration of the random-subtracted PDF-SYM response. Use the exact measurement ID and fitted bin order from the diagnostics. The JSON below illustrates two bins only. Real fits require at least six.

~~~json
{
  "kind": "pdf_sym_dilution", "version": "mock-1",
  "measurement_id": "0123456789abcdef", "bins": [1, 3], "independent": true,
  "response": [0.9, 0.98],
  "covariance": [[0.0004, 0.00005], [0.00005, 0.0001]]
}
~~~

Supply $a=1/B_{\rm eff}$ in $(0,1]$ and its positive-semidefinite covariance $C_a$. Calibrate by injection into representative samples. Independence and pure multiplicative dilution are physical assumptions that a file cannot verify. Never substitute a count ratio for the response without validation.

For undiluted model $T$ the Gaussian likelihood uses mean $aT$ and covariance $C/\alpha+\mathrm{diag}(T) C_a\mathrm{diag}(T)$. It includes the model-dependent log determinant. This marginalizes an independent Gaussian response. The plotted $d/a$ and `corrected_display_covariance` use linearized error propagation for display. No correction is applied twice.

## Conditional priors and power spectrum

Set either prior key to a JSON path relative to the launch directory. Each file must declare the same $M_{180m}$ definition, units, $\Omega_m$ and $h$ as the measurement. Use `kind = concentration` for $c_{180m}$ and `kind = halo_bias` for $b_h$. Example values below are synthetic.

~~~json
{
  "kind": "concentration", "version": "mock-1",
  "mass": "M180m", "unit": "Msun/h", "omega_m": 0.315, "h": 0.674,
  "z": [0.1, 0.6], "log10_mass": [12, 16],
  "median": [[7, 3], [6, 2.5]], "sigma_ln": [[0.35, 0.4], [0.36, 0.41]]
}
~~~

Arrays are indexed by redshift then mass. Both axes must strictly increase and cover the effective lens redshift and the full mass interval [12,16]. The code interpolates log median and positive natural-log scatter. Priors are normalized lognormal densities in linear coordinates, truncated to $1<c<20$ or $0.3<b_h<10$, including the Jacobian. Both enabled implies conditional independence at fixed mass and redshift. Verify the remaining cosmology, sample selection and scatter of any supplied relation. No mass-definition conversion is performed.

The chain's sixth column is log posterior. `fit_statistics` stores the MAP log likelihood, prior and posterior, data quadratic at MAP and smallest sampled data quadratic with parameters and indices. Constant likelihood terms use the uncalibrated covariance as reference. The plot shows the data quadratic at MAP and nominal $p-5$ degrees of freedom. The metadata stores file digests, versions and interpolated prior knots. `halofit-version` chooses `original`, `takahashi` or `mead2020` with the same target $\sigma_8(0)$.

## Remeasurement controls

The default `[calibration] selfcal-weight = row` uses one entry per matched source row. `beta-sum` uses the sum of inverse critical densities over accepted real pairs for that row. It affects both components of the FD line, including their intercepts. The ESD pair statistic itself is unchanged. See the [weighting formula](../dev/CATALOGS_AND_CALIBRATION.md#optional-beta-weighting).

`[cut] pixel-scale` converts $2\sqrt{A/\pi}$ to arcseconds for the global or per-exposure stellar cut only. Check the scale used to produce the catalog PSF FWHM before changing this value. The log reports fitted relative stellar peak and fallbacks. With both cuts disabled a change leaves the measurement unchanged. The example shows an optional Fourier SNR cut. Compare either SNR cut separately and then both, holding the remaining selections fixed.
