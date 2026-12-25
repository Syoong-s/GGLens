# Model, sampling, and products

## Model definition

The fit uses the BCG, LWC, and NWC conventions of Katsianis et al. Its baseline ESD is $\Delta\Sigma_\star+\Delta\Sigma_{\rm 1h}+\Delta\Sigma_{\rm 2h}$. The default fit uses this baseline. With saved response moments, `reduced-shear-order = 2` adds the correction through the quadratic convergence term. The lens sample is fixed by the catalog redshift and mass cuts. The model mass is a fit parameter. [Katsianis et al., Section III and Appendix A](https://arxiv.org/abs/2207.12771) · [Reduced shear](REDUCED_SHEAR.md)

The fitting code works in comoving `Mpc/h` and `h Msun/pc²`. The mean matter density in these coordinate and mass units is $\bar\rho_{m,0}=2.77536627\times10^{11}\Omega_m$. The point-mass term for BCG uses the linear mean stellar mass of participating BCGs. The stack converts the input masses from `Msun` to numeric `Msun/h` by multiplying by `h`. Evaluate $\Delta\Sigma_\star=M_\star/(10^{12}\pi R^2)$. LWC and NWC pass zero for $M_\star$.

### One halo

For $M=10^{\log_{10}M_{180m}}$, the code uses $r_{180m}=[3M/(4\pi\,180\bar\rho_{m,0})]^{1/3}$, $r_s=r_{180m}/c$, and $x=R/r_s$. The surface-density and excess-density kernels share the normalization $M/[2\pi r_s^2(\log(1+c)-c/(1+c))]$. The conversion to `h Msun/pc²` divides by $10^{12}$.

`nfw_projection` evaluates the analytic projected NFW surface-density kernel $F(x)$, with a series about $x=1$. `nfw_esd` computes the dimensionless excess as $2[\log(x/2)+H(x)]/x^2-F(x)$, using an algebraic rearrangement at small $x$ to limit cancellation.

The one-halo mixture has weight $f_{\rm cen}$ on the centered profile and $1-f_{\rm cen}$ on the offset profile. The default offset distribution is Rayleigh with $R_{\rm sig}=\eta r_{180m}$ and an upper cutoff at $R_{\rm sig}$. In units of $r_s$, the scale is $\sigma=\eta c$. For `offset-truncated = false`, convolve the projected surface density with a two-dimensional isotropic Gaussian of that width. The angular integral uses a scaled modified Bessel function of order zero. Use 96-point Gauss–Legendre integration, then integrate the smoothed surface density inside the aperture before subtracting the local value. The offset ESD is tabulated at 128 logarithmic offsets and 640 logarithmic radii and interpolated with a bivariate spline. Use the centered limit below the tabulated offset range. [NFW kernels](../code/script/esd_nfw.py) · [Model assembly](../code/script/esd_fit.py)

The alternative `rsig-prior = rs` samples $s=R_{\rm sig}/r_s$ directly, with $\sigma=s$. A flat prior on $s$ and a flat prior on $\eta$ induce different measures because $s=c\eta$. Each uses its own native bounds, with no Jacobian needed in the native parameterization.

With `offset-truncated = true`, condition on $R_{\rm off}\le K R_{\rm sig}$. In units $u=R_{\rm off}/R_{\rm sig}$, the radial density is $u\exp(-u^2/2)/[1-\exp(-K^2/2)]$ over $0\le u\le K$. The spin-zero and spin-two angular quadratures cover the allowed arcs of each true-center circle. The spline grid resolves the edge at $R/(K R_{\rm sig})=1$. At $K\ge 9$ the omitted mass is below $3\times 10^{-18}$ and the existing full-Gaussian quadrature is used.

### Two halos

At the mean group redshift of the participating lenses, rank 0 generates the nonlinear matter spectrum with the configured CAMB nonlinear model (original Halofit by default). The cold matter density is $\Omega_mh^2-\Omega_bh^2-\sum m_\nu/93.14$ in the code's convention. Rescale the scalar amplitude by the squared ratio of the configured to the initial $\sigma_8(0)$ and recompute the spectrum from the transfer functions. Perform the spherical-Bessel transform with a 4,096-point, tapered logarithmic FFTLog grid. This gives $\xi_{mm}(r)$ in comoving coordinates.

The scale-dependent factor is $\zeta_0=(1+1.17\xi_{mm})^{1.49}/(1+0.69\xi_{mm})^{2.09}$. Freeze $\zeta$ below the last downward crossing of $\log_{10}(\zeta_0\xi_{mm})=0.9$. The broadcast array contains radii and $q(r)=\zeta(r)\xi_{mm}(r)$. The fit excludes separations inside $r_{180m}$ in the two-halo term.

For each projected radius $R$, set $u=\operatorname{asinh}(\Pi/R)$ and $u_{\min}=\operatorname{arcosh}(\max(1,r_{180m}/R))$. The projection combines an inner spherical integral with the line-of-sight tail.

$$
\Delta\Sigma_{\rm 2h}(R)=\frac{b_h\bar\rho_{m,0}}{10^{12}}
\left[
\frac{4}{R^2}\int_{r_{180m}}^R q(r)r^2\,dr
-2R\int_{u_{\min}}^{u_{\max}} q(R\cosh u)\cosh u\,e^{-2u}\,du
\right].
$$

The first integral contributes only for $R>r_{180m}$. The code uses PCHIP for the spherical primitive and a 513-point cumulative Simpson table per radius for the tail. Each proposal changes the mass-dependent lower limits and the linear amplitude $b_h$. [Correlation and projection](../code/script/esd_two_halo.py)

## Likelihood and chain

With reduced shear enabled, the flat parameter ranges below are also restricted by the explicitly configured weak-model domain: centered-reference absolute convergence and the geometric high-convergence offset-tail bound. Walkers initialize inside this domain. The saved diagnostics report whether a posterior subsample approaches its boundary; these limits are priors, not clipping of a critical denominator. [Domain definition and limitations](REDUCED_SHEAR.md)

The Gaussian uses the complete covariance submatrix. For $LL^T=C$, the baseline log likelihood is $-\alpha\lVert L^{-1}(x-m)\rVert^2/2$ with Hartlap factor $\alpha$ or unity when disabled. [Systematics settings](../doc/SYSTEMATICS.md) describe model-dependent dilution, normalized priors and the data quadratic. The five sampling coordinates have the following open limits with default flat priors.

| Parameter | Range |
| --- | --- |
| $\log_{10}(M_{180m}/[h^{-1}M_\odot])$ | `(12, 16)` |
| $c$ | `(1, 20)` |
| $f_{\rm cen}$ | `(0, 1)` |
| $\eta=R_{\rm sig}/r_{180m}$ | `(0, 3)` |
| $b_h$ | `(0.3, 10)` |

`fit_esd` assigns contiguous ensemble indexes to MPI ranks. Each assigned ensemble initializes its NumPy generator from the configured seed and ensemble index and evaluates the log probability in batches through emcee. The pilot uses 70% stretch, 25% differential evolution and 5% uniform independent moves for `min(4096, steps)` steps. The second half trains up to eight local Gaussian components after a logit transform of the bounded coordinates. Each production run starts from fresh finite prior draws with a fixed mixture of 18% stretch, 22% differential evolution and 60% independent proposals. The independent density combines the fitted mixture and 5% uniform support. The Metropolis correction includes its full reverse-to-forward ratio and the logit Jacobian. The pilot contributes no saved draws. [Proposal and diagnostics](../code/script/esd_sampler.py)

The bridge gathers the post-burn samples and log probabilities to rank 0. The [independent ensemble checks](../doc/RESULTS.md#independent-ensemble-checks) compare the means and tail occupancies across separately seeded ensembles. The best fit is the retained draw with maximum log probability, equivalent to minimum chi-squared for flat priors with fixed covariance. The nominal degrees of freedom are the number of fitted radii minus five. [MPI fit](../code/src/esd_fit_mpi.cpp) · [Sampler](../code/script/esd_fit.py)

## Output data and rendering

Measurement version 3 appends local PDF-SYM reduced-shear coefficients and their diagnostics and conditional jackknife replicas to the version 2 payload described below. The reader also accepts versions 4 and 5 with random centers. Version 6 appends a uint32 mode (low bits 0/1/2 for none/matched/fixed and bit 2 for beta weighting) and float64 pixel scale (zero when unused). Random measurements then store two per-region uint32 parent count vectors, redshift bounds and two ten-bin redshift histograms as float64, followed by the corresponding v4 or v5 random payload. [Response record](REDUCED_SHEAR.md)

Self-calibrated measurements use version 7. After the version 6 mode and pixel scale and before any random records, each of components 1 and 2 stores four float64 values (`sigma_m`, `sigma_c`, `cov_mc`, `chi2`) and a uint32 valid-bin count. The header already stores the fitted coefficients. Export checks the recomputed fits against the saved summaries. For older snapshots the matching FD table supplies the uncertainties when available.

The little-endian measurement snapshot keeps the shared edges, per-bin pair counts and ESD, and each delete-one replica of both components. Reading it reconstructs the same covariance and fitted bins with the measurement code. The stack stores group counts per region, from which it recovers the total and range. Version 2 stores the deleted pair counts, default weighting, and per-component solver status for the full sample and each deletion. It records whether input FD was restored and uses celestial coordinates with component FD calibration followed by FD subtraction. The snapshot checksum identifies the measurement used by the fit. [Measurement format](../code/src/esd_snapshot.cpp)

The version 4 chain archive keeps the retained dimensions, seed, burn-in, per-ensemble diagnostics, jackknife weighting, and reduced-shear mode, domain and diagnostics. A length-prefixed JSON record follows the numeric chain blocks. The referenced measurement supplies the cosmology. For each walker it stores a state only when one of its five parameter values or its log probability changes bitwise. A bitmap marks the original step of each stored state. The step distances give the weights for marginal and joint histograms and recover every step of the original chain. The plotting code computes the parameter percentiles using those weights. Version 3 fit archives remain readable with reduced shear off. [Fit archives](../code/script/esd_archive.py)

The chain metadata key `radius_selection` saves both optional fit limits and the one-based selected bin numbers. Export applies the limits to whole bin edges, reconstructs the selected covariance and checks the resulting bin list against the archive. Older chains use all usable bins.

The profile grid is the union of the fitted effective radii and 180 logarithmically spaced plot points. The archive stores the extra radii and the selected original chain indices. Up to `profile-draws` positions are selected without replacement with a separate seed sequence. Each distinct parameter draw gets one-halo and two-halo curves plus a reduced-shear correction curve when enabled, including the best draw. Reconstruct the stellar term from the saved mean stellar mass and add the correction to the three physical components before taking percentiles over the original selected positions. Observed-bin response coefficients are used exactly at data points and interpolated in log radius only for the smooth display. [Curve export](../code/script/esd_profiles.py)

For the best-fit figure, evaluate the centered one-halo profile with the best-fit mass, concentration, and centered fraction. Subtract that weighted term from the archived one-halo curve to recover the weighted off-center term. [One-halo decomposition](../code/script/esd_profiles.py)

The fit publishes its two binary files together by replacing a relative symlink to the current generation. Both archive headers carry the SHA-256 fit ID. `pull` checks that ID, the archive contents, and the matching measurement before preparing the displays. For a self-calibrated measurement, it reads the FD points beside the measurement snapshot and checks that they reproduce the saved calibration. NumPy and Matplotlib render the FD, ESD, and posterior figures from the saved data. [Saved-figure reader](../code/script/esd_plot.py)

`multi_esd.py` compares eight-column ESD tables exported by `pull` using the measured tangential values in column 5. It divides corresponding rows by the first table, takes error magnitudes from column 6, and reads radius from column 3. The reference is held fixed for this display. Use comparable radial rows for scientific comparisons. The vertical display is an `asinh` scale centered on ratio 1, and horizontal display offsets are independent of the input values. [Comparison script](../code/script/multi_esd.py)
