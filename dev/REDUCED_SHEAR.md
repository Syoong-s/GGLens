# Reduced-shear correction

For an annulus using the [SNR_F mean](MEASUREMENT.md#snr_f-mean), the response to the mean shear signal is analytic. Define $d_i=w_i\beta_i^2 N_i$. The coefficient of order $q=1,2$ is $\sum_i d_i\beta_i^q/\sum_i d_i$ and uses the same full-annulus weights for the region deletions. A single geometry gives exactly $\beta$ and $\beta^2$. No PDF pilot or bandwidth test is needed. The response flags byte keeps constant geometry in bit 0 and marks mean annuli in bit 1. Historical records have bit 1 clear. Older executables cannot read snapshots with mean annuli.

## Observable and scope

In its calibrated weak-shear regime, Fourier-Quad/PDF-SYM estimates reduced shear, `g = gamma/(1-kappa)`. The ESD estimator's pair denominator contains `beta = 1/Sigma_crit`, so the measured quantity is a PDF-SYM estimate of `g_t/beta`, whereas the former model predicted `DeltaSigma = gamma_t/beta`. Both use the existing comoving convention: radii in `Mpc/h`, surface densities in `h Msun/pc^2`, and reciprocal surface-density units for beta. Do not apply another `(1+z_l)^2` factor.

A model-independent correction cannot be recovered from a single DeltaSigma profile without additional information or boundary assumptions. Adding a constant sheet to Sigma changes convergence while leaving `DeltaSigma = mean(Sigma_inside)-Sigma` unchanged. This implementation uses the existing five-parameter mass model to supply Sigma. It does not add sampled parameters or forward-model the catalog at each MCMC step.

References: [PDF-SYM and reduced shear, Zhang et al. 2017, sections 3.1–3.2](https://arxiv.org/abs/1606.09397); [reduced-shear corrections to stacked ESD, Johnston et al., section 4.5](https://arxiv.org/abs/0709.1159). The weights in the latter estimator must not be substituted for PDF-SYM's response weights.

## Once-per-measurement response

For each lens-source pair, retain its beta alongside the original `(G_t,G_x,D_t,D_x,lens)` record. The new beta is float32, adding four bytes to a projected record (36 to 40 bytes). Original ESD denominators remain float64. Domain checks round the stored maximum beta upward by one float32 representable step to cover rounding of the original beta.

At the full-sample tangential estimate `s_hat`, form `r_i = G_i-s_hat D_i`. Keep its PDF magnitude edges fixed. For each absolute-residual bin b with occupancy N_b, estimate its signed-count response with a common Epanechnikov kernel:

$$
A_{q,b}=\sum_i D_i\beta_i^q\{K(r_i-e_{\rm lo})+K(r_i+e_{\rm lo})
                         -K(r_i-e_{\rm hi})-K(r_i+e_{\rm hi})\},
\qquad q=0,1,2.
$$

At zero the two lower-edge terms give `2 K(r_i)`; the infinite outer edge gives zero. The local Gauss-Newton response is

$$
L_q=\frac{\sum_b A_{0,b}A_{q,b}/N_b}{\sum_b A_{0,b}^2/N_b},\qquad q=1,2.
$$

These are **signed response coefficients**. They are not ordinary source averages, `D^2` weighted averages, or generally bounded by the smallest and largest beta. D may be negative. No clipping or positive-weight substitution is used.

The pilot has at most 65,536 residuals over all MPI ranks, chosen with a fixed seed and stratified global pair indices. At each signed edge use the distance to `max(16,min(256,pilot_size/128))` neighbours. Three common kernel scales, 0.5, 1 and 2 times that width, share a second pair scan. Prefer the wider adjacent pair that satisfies both response checks. Partitioning can change the pilot's sampled records when the distributed pair order changes; this is a density-estimation approximation, not a promise of bitwise rank-count invariance.

The recorded diagnostics are `H=sum A0^2/N`, its pairwise kernel-noise estimate `V`, the adjacent-bandwidth fractional change in H, and the change in L1/L2 normalized by `max(abs(Lq), beta_max^q)`. A nonconstant response needs `H > 9V`, H change at most 0.25 and coefficient change at most 0.05. At least 512 pilot records are required. Failed responses keep their reason and are rejected by a corrected fit; there is no mean-beta fallback. A constant-beta catalog has the exact shift identity `L1=beta`, `L2=beta^2` and needs only the first scan. Original PDF-SYM search, returned-point acceptance, ESD values and jackknife fits are unchanged.

The same sums with each sky region subtracted provide response replicas. They keep the full fit, edges, pilot and bandwidths fixed. They are conditional uncertainty diagnostics, not fully refitted response estimates. The response workspace is explicitly included in the rank-local buffer allowance and MPI count checks.

H/V is a local pair-contribution identifiability screen, not an independent-source significance guarantee when one source contributes to several lenses. The diagnostic covariance retains each radius's covariance between L1 and L2; it does not marginalize their correlation with the measured ESD or their cross-radius joint covariance.

### Investigating unavailable responses

The fit preflight now reports all unavailable fitted bins before starting the model or sampler. It distinguishes a missing response from an attempted response that failed its statistical checks. An existing v3 snapshot stores summary coefficients and conditional replicas; it cannot recover missing pair inputs or replicas that were saved as NaN. The preflight does not discard bins or substitute a source-geometry average.

With `measurement.reduced-shear-diagnostics = true`, `measure` exports projected tangential inputs for nonempty failed PDF-SYM bins through `write_reduced_shear_diagnostics`. All ranks take part; only root writes. At most 65,536 stratified global indices are selected, preserving integer indices without a double conversion. One additional scan gathers five double fields per retained row (`Gt`, `Dt`, stored beta, internal lens index, region); the root attaches the exact uint64 index. If the bin is smaller, every projected row is retained. The original estimator, pilot minimum, bandwidth factors and validity thresholds remain unchanged.

The export's explicit root arrays require at most `5,767,168 + 16*ranks` bytes. The measurement buffer budget conservatively reserves 8 MiB plus rank/bin overhead, shared in time with the response workspace rather than added to it. This allowance excludes the existing PairStore cache and MPI library internals. The exporter uses atomic text publication and does not add a file hash. The main driver creates a unique diagnostic directory for each run, retains a byte-for-byte copy of the matching snapshot, and publishes `complete=1` only after that copy. A partial run remains marked incomplete. See [output format](../doc/RESULTS.md#reduced-shear-diagnostic-samples).

These samples permit a finite-response or bandwidth study; they do not calibrate a large-shear image estimator, restore source identities shared across lenses, or validate within-bin position/selection modeling. In particular, widening kernels until adjacent coefficients agree is insufficient: broad kernels can erase real beta/noise dependence and produce stable but biased response ratios. A scientific estimator change requires bias and uncertainty tests against relevant pair populations, beyond merely passing H/V.

## Model at each proposal

The physical expansion through quadratic convergence is

$$
m(R)=\Delta\Sigma_{\rm old}(R)+L_1(R)T_1(R)+L_2(R)T_2(R),
\qquad T_q=\langle\Delta\Sigma_t\,\Sigma^q\rangle.
$$

For order 1 omit the final term. For order 0 use the original model exactly. This is a convergence expansion combined with a **local linear response of PDF-SYM**; it is not an exact second-order Taylor expansion of an arbitrary finite-sample histogram optimizer. Its accuracy depends on the source/noise population and on how small the perturbation is.

All mass components at the same lens plane share the total convergence. The BCG point mass has `DeltaSigma_star = Mstar/(pi R^2)` and zero local Sigma for nonzero R. Two-halo Sigma is projected from the same excluded-density correlation used by the existing two-halo DeltaSigma. Only the NFW center is displaced, retaining the old model's observed-center convention for stellar and two-halo components.

Centered and displaced lenses are alternative populations: compute their Tq separately and mix with `f_cen`. In general `mean(DeltaSigma_t Sigma)` is not `mean(DeltaSigma_t)*mean(Sigma)`. For a displaced halo use the tangential projection relative to the observed center, including the spin-2 angular factor.

With dimensionless NFW surface and excess-density kernels F and D, `x=R/rs`, `sigma=R_sig/rs`, and normalization A, tabulate four moments:

$$
J_{0,q}=\int_0^\infty K_0(y)F(y)^q\,dy,\quad
J_{2,q}=\int_0^\infty K_2(y)D(y)F(y)^q\,dy,\quad q=1,2,
$$

$$
K_\nu(y)=\frac{y}{\sigma^2}\exp[-(x-y)^2/(2\sigma^2)]
                    I_{\nu,e}(xy/\sigma^2).
$$

For the full Rayleigh law the angular integral is analytic and the remaining quadrature builds four 128 by 640 spline tables once per model. Their coefficients share one four-channel `NdBSpline`, evaluating the common basis once per proposal; construction-only individual splines are released. This preserves the interpolation polynomial and the existing SciPy >=1.12 requirement. When an offset cutoff is enabled, the ESD and all four moments share the [conditional angular integration](FITTING_AND_OUTPUTS.md) and its normalization. The best-draw third-order diagnostic uses the same offset law.

If E is the external local Sigma, P is external DeltaSigma, and H is the original mixed NFW DeltaSigma, the combined moments are

$$
T_1=h_1+EH+P(s_1+E),\qquad
T_2=h_2+2Eh_1+E^2H+P(s_2+2Es_1+E^2),
$$

where `s_q=mean(Sigma_NFW^q)` and `h_q=mean(DeltaSigma_NFW,t Sigma_NFW^q)` include the centered/displaced mixture. This retains all cross terms and the original zeroth-order profile.

## Domain and diagnostics

Default corrected proposals must satisfy both conditions in every fitted radial bin:

1. Absolute centered-reference convergence below 0.2.
2. A conservative geometric upper bound on the displaced-population fraction with convergence at least 0.5 below 0.001.

These are explicit additional domain priors, saved with the fit. The first is not a convergence maximum over all offsets. An unbounded NFW cusp with a Gaussian offset prior always has a nonzero tail near a critical curve. Evaluating `gamma/(1-kappa)` over that unrestricted prior is not a well-defined weak-lensing benchmark. The second condition controls the geometric tail; it does not remove pairs, condition the production moment integrals, or clip `1-kappa`.

The upper bound uses an inverse-F bracketing table and elementary bounds on a Gaussian probability inside the critical disk. It avoids a CDF or numerical integration in each proposal. The full-law posterior diagnostic uses the Rice CDF for the best draw. With a finite offset cutoff the bound is divided by the retained Rayleigh probability and capped at one. Disjoint disks give zero. The best-draw check integrates the conditional radial density times the angular overlap with the critical disk. Parameter initialization rejects points outside the domain.

The likelihood retains the original ESD jackknife covariance. At at most 129 retained draws, diagnostics estimate the additional conditional response uncertainty from the saved response replicas and compare it with ESD errors. They also report the fraction near either domain limit, signed response amplification, and a best-draw third-term indicator `beta_max^3 abs(T3)`. The latter is **not** an error bound for a signed PDF-SYM response. A large diagnostic requires scientific review, stronger radial cuts or a more complete estimator model; it is not silently absorbed into an error bar or treated as negligible.

No universal one-percent accuracy claim follows from these priors. For example, strongly cancelling signed responses can amplify higher-order terms even at small kappa. Synthetic Gaussian and offset-profile tests validate representative regimes and deliberately include such failure cases. The upgrade does not model photo-z posteriors, source selection/magnification bias, lens-mass scatter or within-bin radius dependence. It retains the existing representative-radius and effective-lens-population approximations.

A convergence limit is also not a large-shear calibration: a point stellar component can have zero local convergence at nonzero radius while producing substantial shear. Replacing the convergence expansion with an exact denominator alone does not remove the higher-order response of the original image estimators. Applying the model at radii such as 0.01 Mpc/h requires actual pair statistics, a justified stellar profile and calibration across the relevant shear range. See [Sun et al. 2025, the distinction between perturbative FQ and non-perturbative FQN](https://arxiv.org/abs/2508.10319). The diagnostic export introduced here does not provide that image-level calibration or replace the existing domain priors.

Factoring a bin's prediction into Lq times Tq assumes that the geometry/noise response can be separated from the physical lens population represented by that bin. The catalog injection tests fix lens redshift and radius and give all sources common physical DeltaSigma and Sigma. They do not validate this factorization for broad or correlated lens populations; an analysis requiring tighter accuracy needs sample-matched injection tests.

## Storage and reproducibility

Measurement v3 appends each response's status, constant-geometry flag, pilot size, eight scalar diagnostics, kernel widths and both conditional replica arrays. Its field order is documented by `esd_snapshot.cpp`. The method is `pdf-sym-boundary-knn-v1`. Legacy v2 reads as missing response and can be fitted only with explicit order 0. A failed response never silently drops a fitted bin.

Fit archive v4 saves the chosen order, domain limits and diagnostics in JSON metadata. Corrected profile archives store one-halo, two-halo and correction arrays. Physical components and the corrected total are both exported; the saved total is the same one used for likelihood evaluation at measured radii. The smooth display interpolates geometry in log radius only. Legacy v3 fit archives remain readable as uncorrected fits, and `pull` uses saved choices rather than the current INI.

Rebuild the executable after updating embedded Python modules. For corrected results rerun `measure`, then `fit` and `pull`, or use `--stage all`. Existing runtime archive-integrity checks are unchanged; upgrade packaging does not require new file-hash verification.
