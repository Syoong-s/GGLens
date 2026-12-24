"""Five-parameter group lensing fit called by the embedded Python runtime."""

import sys

import numpy as np
from scipy.linalg import solve_triangular

from esd_systematics import HaloPrior, boost_calibration
from esd_nfw import OffsetNfw, TruncatedOffsetNfw, RHO_CRITICAL, halo_radius, nfw_esd, nfw_scales
from esd_two_halo import TwoHalo, nonlinear_correlation
from esd_reduced_shear import ReducedShearProfile
from esd_archive import PARAMETERS, parameter_names, save_fit
from esd_sampler import sample_ensemble, ensemble_diagnostics
from esd_profiles import PhotozProjection, evaluate_profile_draws, stellar_profile

LOWER = np.array([12.0, 1.0, 0.0, 0.0, 0.3])
UPPER = np.array([16.0, 20.0, 1.0, 1.0, 10.0])


# ==========================================
# Class: HaloModel
# Method: Combine the fixed stellar mass with the mixed NFW and nonlinear two-halo terms.
# ==========================================
class HaloModel:
    # ==========================================
    # Function: __init__
    # Method: Size the universal NFW template for the allowed masses, radii and concentrations.
    # ==========================================
    def __init__(self, radius, stellar_mass, omega_m, correlation, reduced_shear=False,
                 lower=LOWER, upper=UPPER, rsig_prior="r180m", cutoff=None):
        self.stellar_mass = stellar_mass
        self.mean_density = RHO_CRITICAL * omega_m
        self.rsig_prior = rsig_prior
        min_x = np.min(radius) * lower[1]/self.halo_radius(10.**upper[0])
        max_x = np.max(radius) * upper[1]/self.halo_radius(10.**lower[0])
        max_sigma = self.offset_width(upper[3], upper[1])
        # Beyond 9 sigma the omitted probability is below 3e-18, the full kernel's integration limit.
        truncated = None
        if cutoff is not None and cutoff < 9.:
            truncated = TruncatedOffsetNfw(min_x, max_x, max_sigma, cutoff, reduced_shear)
        self.offset = truncated or OffsetNfw(min_x, max_x, max_sigma)
        self.reduced_shear = (ReducedShearProfile(min_x, max_x, max_sigma, self.offset.min_sigma, truncated)
                              if reduced_shear else None)
        self.correlation = correlation

    # ==========================================
    # Function: offset_width
    # Method: Map the sampled flat coordinate to the NFW table width R_sig/r_s.
    # ==========================================
    def offset_width(self, ratio, concentration):
        return ratio if self.rsig_prior == "rs" else ratio*concentration

    # ==========================================
    # Function: halo_radius
    # Method: Return comoving r180m in Mpc/h for a mass in M_sun/h.
    # ==========================================
    def halo_radius(self, mass):
        return halo_radius(mass, self.mean_density)

    # ==========================================
    # Function: components
    # Method: Return one array per physical component for a batch of locations in parameter space.
    # ==========================================
    def components(self, theta, r, two_halo):
        log_mass, c, f_cen, ratio, bias = np.atleast_2d(theta).T[:, :, None]
        mass = 10.0**log_mass
        r180 = self.halo_radius(mass)
        rs, normalization = nfw_scales(mass, c, r180)
        x = r/rs
        centered = nfw_esd(x)
        off = self.offset.evaluate(x, self.offset_width(ratio, c), centered)
        stellar = stellar_profile(r, self.stellar_mass)
        one = normalization*(f_cen*centered + (1-f_cen)*off)
        two = bias * two_halo.evaluate(r180)
        return np.broadcast_to(stellar, one.shape), one, two

    # ==========================================
    # Function: prediction
    # Method: Share the requested offset law between ESD, reduced shear and domain checks.
    # ==========================================
    def prediction(self, theta, r, two_halo, response, order):
        """Keep the original three mass components and add their joint reduced-shear correction."""
        stellar, one, two = self.components(theta, r, two_halo)
        zeros = np.zeros_like(one)
        result = dict(stellar=stellar, one=one, two=two, correction=zeros,
                      kappa=zeros, tail=zeros, first=zeros, second=zeros)
        if order:
            log_mass, c, f_cen, ratio, bias = np.atleast_2d(theta).T[:, :, None]
            mass = 10.0**log_mass
            r180 = self.halo_radius(mass)
            rs, normalization = nfw_scales(mass, c, r180)
            external_sigma = bias*two_halo.surface(r180)
            width = self.offset_width(ratio, c)
            first, second, reference_sigma = self.reduced_shear.mixed_moments(
                r/rs, width, normalization, f_cen, one, external_sigma, stellar+two)
            correction = response[:, 0]*first
            if order == 2:
                correction = correction + response[:, 1]*second
            # Pair geometry is stored as float32; round its maximum upward for domain bounds.
            domain_beta = np.nextafter(response[:, 2].astype(np.float32), np.float32(np.inf)).astype(float)
            result.update(correction=correction, first=first, second=second,
                          kappa=domain_beta*reference_sigma,
                          tail=self.reduced_shear.tail_probability_bound(
                              r/rs, width, normalization, f_cen, external_sigma, domain_beta,
                              reference_sigma=reference_sigma))
        result["total"] = (stellar+one)+two+result["correction"]
        return result


# ==========================================
# Class: FitProblem
# Method: Evaluate the joint Gaussian likelihood in whitened coordinates.
# ==========================================
class FitProblem:
    # ==========================================
    # Function: __init__
    # Method: Factor the full covariance and apply Hartlap scaling to the likelihood whitener.
    # ==========================================
    def __init__(self, radius, measured, cov, stellar_mass, omega_m, corr_bytes,
                 response=None, response_noise=None, reduced_shear_order=0, max_kappa=0.2, max_tail=0.001,
                 hartlap_factor=1.0, options=None, redshift=None, measurement_id=0, bins=None,
                 h=None, sigma8=None):
        self.r = np.asarray(radius)
        self.y = np.asarray(measured)
        self.cov = np.asarray(cov).reshape((self.r.size, self.r.size))
        try:
            cholesky = np.linalg.cholesky(self.cov)
        except np.linalg.LinAlgError as exc:
            raise ValueError("The tangential jackknife covariance is not positive definite") from exc
        if not 0 < hartlap_factor <= 1:
            raise ValueError("Hartlap factor must be in (0, 1]")
        if np.linalg.matrix_rank(self.cov/np.sqrt(np.outer(self.cov.diagonal(), self.cov.diagonal()))) < len(self.r):
            raise ValueError("The tangential jackknife correlation matrix is rank deficient")
        self.whitener = np.sqrt(hartlap_factor) * solve_triangular(cholesky, np.eye(self.r.size), lower=True)
        options = options or {}
        self.settings = {key: options[key] for key in ("hartlap_count", "hartlap_enabled",
                         "cross_null_test", "boost_mode", "halofit_version") if key in options}
        self.settings.update(camb_version=getattr(sys.modules.get("camb"), "__version__", None),
                             omega_m=omega_m, h=h, sigma8=sigma8, redshift=redshift)
        self.lower = np.asarray(options.get("prior_min", LOWER), dtype=float)
        self.upper = np.asarray(options.get("prior_max", UPPER), dtype=float)
        if (self.lower.shape != (5,) or self.upper.shape != (5,) or
                not np.all(np.isfinite([self.lower, self.upper])) or np.any(self.lower >= self.upper)
                or self.lower[1] <= 0 or np.any(self.lower[2:] < 0) or self.upper[2] > 1):
            raise ValueError("Invalid five-parameter prior bounds")
        self.rsig_prior = options.get("rsig_prior", "r180m")
        self.parameters = parameter_names(self.rsig_prior)
        cutoff = float(options.get("offset_cutoff_sigma", 1.))
        if not np.isfinite(cutoff) or cutoff <= 0:
            raise ValueError("offset-cutoff-sigma must be finite and positive")
        truncated = bool(options.get("offset_truncated", False))
        self.settings.update(parameters=self.parameters, prior_min=self.lower.tolist(), prior_max=self.upper.tolist(),
                             rsig_prior=self.rsig_prior, offset_truncated=truncated, offset_cutoff_sigma=cutoff)
        self.priors = []
        for kind in ("concentration", "halo_bias"):
            if options.get(kind):
                prior = HaloPrior(options[kind], kind, redshift, omega_m, h, self.lower, self.upper)
                self.priors.append(prior)
                self.settings[kind] = prior.info
        self.dilution = None
        if options.get("boost_mode") == "external":
            self.dilution, self.dilution_cov, self.settings["boost"] = boost_calibration(
                options["boost_json"], measurement_id, bins)
            self.data_cov = self.cov / hartlap_factor
            self.base_logdet = np.linalg.slogdet(self.data_cov)[1]
        correlation = np.frombuffer(corr_bytes, dtype=np.float64).reshape(-1, 2)
        if reduced_shear_order not in (0, 1, 2) or not 0 < max_kappa <= 0.3 or not 0 < max_tail <= 0.01:
            raise ValueError("Invalid reduced-shear expansion order or weak-domain limits")
        self.reduced_shear_order = reduced_shear_order
        self.max_kappa, self.max_tail = max_kappa, max_tail
        self.response = None
        self.response_noise = None
        if reduced_shear_order:
            self.response = np.asarray(response, dtype=float).reshape((len(self.r), 3))
            self.response_noise = np.asarray(response_noise, dtype=float).reshape((len(self.r), 3))
            if not np.all(np.isfinite(self.response)) or np.any(self.response[:, 2] <= 0):
                raise ValueError("Missing or invalid PDF-SYM reduced-shear response; remeasure the catalog")
        self.photoz = options.get("photoz_kernel")
        self.projection = None
        domain = self.r
        if self.photoz is not None:
            self.projection = PhotozProjection(self.r, self.photoz)
            self.settings.update(photoz_kernel=self.photoz, photoz_method="rake-qbeta-v1")
            domain = np.r_[domain, self.projection.radius]
        self.model = HaloModel(domain, stellar_mass, omega_m, correlation, bool(reduced_shear_order),
                               self.lower, self.upper, self.rsig_prior, cutoff if truncated else None)
        if self.projection is not None:
            self.projected_halo = TwoHalo(self.projection.radius, correlation, self.model.mean_density)
        self.two_halo = TwoHalo(self.r, correlation, self.model.mean_density)

    def response_at(self, radius):
        if not self.reduced_shear_order or np.array_equal(radius, self.r):
            return self.response
        # Display only: the likelihood always uses the saved observed-bin values.
        return np.column_stack([np.interp(np.log(radius), np.log(self.r), column)
                                for column in self.response.T])

    def prediction(self, theta, radius=None, two_halo=None, projection=None):
        radius = self.r if radius is None else radius
        response = self.response_at(radius)
        if self.projection is None:
            return self.model.prediction(theta, radius, self.two_halo if two_halo is None else two_halo,
                                         response, self.reduced_shear_order)
        if projection is None:
            if np.array_equal(radius, self.r):
                projection, two_halo = self.projection, self.projected_halo
            else:
                projection = PhotozProjection(self.r, self.photoz, radius)
                two_halo = TwoHalo(projection.radius, self.model.correlation, self.model.mean_density)
        if response is not None:
            response = response[projection.rows]
        result = self.model.prediction(theta, projection.radius, two_halo, response, self.reduced_shear_order)
        # Domain limits must hold on every contributing node, even at small weight.
        return {key: (projection.maximum(value) if key in ("tail", "kappa")
                      else projection.project(value)) for key, value in result.items()}

    def log_prior(self, theta):
        return sum((prior(theta) for prior in self.priors), np.zeros(len(theta)))

    def likelihood_terms(self, model):
        """Return the data quadratic and log determinant relative to the uncalibrated case."""
        if self.dilution is None:
            residual = (self.y - model) @ self.whitener.T
            return np.sum(residual*residual, axis=1), 0.
        # Marginalize an independent Gaussian response, scaling only the JK precision.
        cov = self.data_cov + model[:, :, None]*self.dilution_cov*model[:, None, :]
        chol = np.linalg.cholesky(cov)
        residual = np.linalg.solve(chol, (self.y - model*self.dilution)[..., None])[..., 0]
        logdet = 2*np.log(np.diagonal(chol, axis1=1, axis2=2)).sum(axis=1)
        return np.sum(residual*residual, axis=1), logdet - self.base_logdet

    # ==========================================
    # Function: log_probability
    # Method: Apply open bounds in the native sampling coordinates before computing any model.
    # ==========================================
    def log_probability(self, theta):
        theta = np.asarray(theta)
        in_prior = np.all((theta > self.lower) & (theta < self.upper), axis=1)
        log_p = np.full(theta.shape[0], -np.inf)
        if np.any(in_prior):
            prediction = self.prediction(theta[in_prior])
            valid = np.all(np.isfinite(prediction["total"]), axis=1)
            if self.reduced_shear_order:
                valid &= np.all(np.abs(prediction["kappa"]) < self.max_kappa, axis=1)
                valid &= np.all(prediction["tail"] < self.max_tail, axis=1)
            if np.any(valid):
                q, det = self.likelihood_terms(prediction["total"][valid])
                values = -0.5*(q+det) + self.log_prior(theta[in_prior][valid])
                log_p[np.flatnonzero(in_prior)[valid]] = np.where(np.isfinite(values), values, -np.inf)
        return log_p


# ==========================================
# Function: reduced_shear_diagnostics
# Method: Use the fitted offset width and conditional distribution in physical checks.
# ==========================================
def reduced_shear_diagnostics(problem, posterior, best_index):
    """Record conditional response noise and weak-domain checks without refitting the data."""
    order = problem.reduced_shear_order
    if not order:
        return {"order": 0}
    indices = np.unique(np.r_[np.linspace(0, len(posterior)-1, min(128, len(posterior)), dtype=int), best_index])
    theta = posterior[indices]
    prediction = problem.prediction(theta)
    max_kappa = np.max(np.abs(prediction["kappa"]), axis=1)
    max_tail = np.max(prediction["tail"], axis=1)
    first = prediction["first"]
    second = prediction["second"] if order == 2 else np.zeros_like(first)
    variance1, covariance12, variance2 = problem.response_noise.T
    variance = first*first*variance1+2*first*second*covariance12+second*second*variance2
    noise_ratio = np.sqrt(np.maximum(variance, 0)/np.diag(problem.cov))
    finite_noise = noise_ratio[np.isfinite(noise_ratio)]
    best = posterior[best_index]
    log_mass, c, fcen, ratio, bias = best
    mass = 10.0**log_mass
    r180 = problem.model.halo_radius(mass)
    rs, normalization = nfw_scales(mass, c, r180)
    radius, two_halo = problem.r, problem.two_halo
    domain_beta = np.nextafter(problem.response[:, 2].astype(np.float32), np.float32(np.inf)).astype(float)
    if problem.projection is not None:
        radius, two_halo = problem.projection.radius, problem.projected_halo
        domain_beta = domain_beta[problem.projection.rows]
    stellar, one, two = problem.model.components(best, radius, two_halo)
    physical = problem.model.reduced_shear.diagnostics(
        radius/rs, problem.model.offset_width(ratio, c), normalization, fcen, one,
        bias*two_halo.surface(r180), stellar+two, domain_beta)
    third_scale = np.abs(physical["third_physical_moment"])*domain_beta**3
    if problem.projection is not None:
        third_scale = problem.projection.project(third_scale)
    correction = prediction["correction"]
    domain_fraction = np.mean((max_kappa > .9*problem.max_kappa) | (max_tail > .9*problem.max_tail))
    warnings = []
    if domain_fraction > .05:
        warnings.append("Retained posterior approaches the weak-domain prior; check a larger inner-radius cut")
    if not np.all(np.isfinite(noise_ratio)):
        warnings.append("Some conditional response jackknife errors are unavailable")
    if finite_noise.size and np.max(finite_noise) > .1:
        warnings.append("Conditional response noise exceeds 10% of an ESD standard error; fixed-covariance uncertainty needs review")
    amplification = np.maximum(np.abs(problem.response[:, 0])/problem.response[:, 2],
                                np.abs(problem.response[:, 1])/problem.response[:, 2]**2)
    if np.any(amplification > 2):
        warnings.append("Signed PDF-SYM response is strongly amplified; kappa limits alone do not ensure small truncation error")
    if np.max(third_scale/np.sqrt(np.diag(problem.cov))) > .1:
        warnings.append("Geometry-scaled third-order indicator exceeds 10% of an ESD error; tighten the weak domain or radial cut")
    diagnostics = {
        "order": order, "method": "pdf-sym-local-response-kappa-expansion-v1",
        "max_kappa": problem.max_kappa, "max_tail": problem.max_tail, "tail_threshold": 0.5,
        "domain_prior": "centered-reference absolute kappa and conservative geometric offset-tail bound",
        "covariance": "fixed ESD jackknife; response diagnostics conditional on full-fit PDF edges and kernel widths",
        "profile_geometry": "observed-bin coefficients; log-radius interpolation for display only",
        "diagnostic_draws": len(indices),
        "max_reference_kappa": float(np.max(max_kappa)), "max_tail_bound": float(np.max(max_tail)),
        "fraction_near_domain_boundary": float(domain_fraction),
        "max_response_noise_over_esd_sigma": float(np.max(finite_noise)) if finite_noise.size else None,
        "all_response_noise_available": bool(np.all(np.isfinite(noise_ratio))),
        "max_signed_response_amplification": float(np.max(amplification)),
        "max_correction_over_esd_sigma": float(np.max(np.abs(correction)/np.sqrt(np.diag(problem.cov)))),
        "best_max_probability_kappa_above_half": float(np.max(physical["probability_kappa_above_half"])),
        "best_max_probability_kappa_above_one": float(np.max(physical["probability_kappa_above_one"])),
        "best_third_order_indicator_over_esd_sigma": float(np.max(third_scale/np.sqrt(np.diag(problem.cov)))),
        "third_order_indicator_note": "beta_max^3 times the third physical moment; diagnostic only, not a PDF-SYM error bound",
        "warnings": warnings,
    }
    print(f"Reduced shear order={order}: max |kappa_ref|={diagnostics['max_reference_kappa']:.4g}, "
          f"max tail bound={diagnostics['max_tail_bound']:.4g}, "
          f"response-noise / ESD-error={diagnostics['max_response_noise_over_esd_sigma']}", flush=True)
    for warning in warnings:
        print(f"Reduced-shear diagnostic: {warning}", flush=True)
    return diagnostics


# ==========================================
# Function: finish_fit
# Method: Combine independent ensemble checks with the existing retained draws and fit statistics.
# ==========================================
def finish_fit(problem, chain_bytes, stats_bytes, shape, archive, context):
    ensembles, steps, walkers = shape
    chain = np.frombuffer(chain_bytes, dtype=np.float64).reshape((ensembles, steps, walkers, 6))
    stats = np.frombuffer(stats_bytes, dtype=np.float64).reshape((ensembles, 6))
    diagnostics = ensemble_diagnostics(chain, stats, problem.parameters, context["burn_in"])
    context = dict(context, sampler=diagnostics)
    print(f"Independent ensembles: status={diagnostics['status']}, max R-hat={diagnostics['max_rhat']}, "
          f"min ESS={diagnostics['min_ess']}", flush=True)
    flat = chain.reshape(-1, 6)
    best_index = int(np.argmax(flat[:, -1]))
    # Keep the uncalibrated path O(1) in extra memory even for long production chains.
    best = flat[best_index]
    prior = float(problem.log_prior(best[None, :-1])[0])
    loglike = float(best[-1]) - prior
    minimum, chi2 = best_index, -2*loglike
    min_chi2 = chi2
    if problem.priors or problem.dilution is not None:
        # The model-dependent determinant and prior are not part of the data quadratic.
        chunk = 256 if problem.dilution is not None else 65536
        for start in range(0, len(flat), chunk):
            part = flat[start:start+chunk]
            if problem.dilution is None:
                q = -2*(part[:, -1] - problem.log_prior(part[:, :-1]))
            else:
                q = problem.likelihood_terms(problem.prediction(part[:, :-1])["total"])[0]
            if start <= best_index < start+len(part):
                chi2 = float(q[best_index-start])
            index = int(np.argmin(q))
            if not start or q[index] < min_chi2:
                minimum, min_chi2 = start+index, float(q[index])
    context = dict(context, systematics=problem.settings, fit_statistics=dict(
        chi2_map=chi2, loglike_map=loglike, logprior_map=prior, logpost_map=float(best[-1]),
        map_index=best_index, min_data_chi2=min_chi2, min_chi2_index=minimum,
        min_chi2_parameters=flat[minimum, :-1].tolist()))
    dof = problem.r.size - len(PARAMETERS)
    curves = evaluate_profile_draws(problem, flat[:, :-1], best_index, context["profile_draws"], context["seed"])
    context = dict(context, reduced_shear=reduced_shear_diagnostics(problem, flat[:, :-1], best_index))
    save_fit(archive, chain, stats, curves, context)
    print(f"Best retained draw: chi2/dof={chi2:.5g}/{dof}, samples={len(flat)}", flush=True)
    print(f"Saved fit archives: {archive}", flush=True)
