"""Mixed density moments for a reduced-shear expansion through kappa squared.

This module supplies T1=<DeltaSigma_t Sigma> and T2=<DeltaSigma_t Sigma^2>.
The caller combines these physical moments with its estimator-specific response
coefficients. They are not products of separately averaged offset profiles.

All components are represented on the same lens plane. The stellar point mass
and two-halo term retain the existing model's observed-center convention; only
the NFW halo is displaced. The resulting correction is a weak-lensing expansion,
not an exact integral of gamma/(1-kappa) through the NFW central critical region.
"""

import numpy as np
from scipy.interpolate import NdBSpline, RectBivariateSpline
from scipy.special import i0e, i1e, ive, roots_legendre

from esd_nfw import nfw_esd, nfw_projection, truncated_kernel


def _offset_moments(x, sigma, order=2, points=96):
    """Return J0,q=<F^q> and J2,q=<D F^q cos(2 phi)> for Gaussian offsets.

    F=Sigma_NFW/A, D=DeltaSigma_NFW/A, x=R/rs, sigma=Roff/rs.
    The angular integral is analytic: its spin-0 and spin-2 kernels contain
    I0 and I2, respectively. Remaining one-dimensional quadrature is used only
    while building tables or explicitly requesting a higher-order diagnostic.
    """
    x, sigma = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(sigma, dtype=float))
    shape = x.shape
    x, sigma = x.ravel(), sigma.ravel()
    surface, delta = nfw_projection(x)[0], nfw_esd(x)
    j0 = np.array([surface**q for q in range(order+1)])
    j2 = np.array([delta*surface**q for q in range(order+1)])
    active = sigma > 0
    if np.any(active):
        xx, ss = x[active, None], sigma[active, None]
        nodes, weights = roots_legendre(points)
        near_center = xx < 9*ss
        v = (nodes+1)/2
        upper = xx+9*ss
        # y=v^2 resolves the integrable y*log(y)^q cusp when the interval
        # reaches zero. Far from zero, sample the narrow peak in (y-x)/sigma.
        y = np.where(near_center, upper*v*v, xx+9*ss*nodes)
        t = (y-xx)/ss
        dy = np.where(near_center, upper*v, 9*ss)*weights
        argument = xx*y/(ss*ss)
        common = np.exp(-0.5*t*t)*y/(ss*ss)*dy
        bessel0 = i0e(argument)
        bessel2 = np.empty_like(argument)
        small = argument < 1
        bessel2[small] = ive(2, argument[small])
        # Generic ive(2,z) can overflow internally for huge positive z.
        # This recurrence is stable for z>=1; using it at small z cancels.
        bessel2[~small] = bessel0[~small]-2*i1e(argument[~small])/argument[~small]
        k0, k2 = common*bessel0, common*bessel2
        f, d = nfw_projection(y)[0], nfw_esd(y)
        for q in range(order+1):
            j0[q, active] = np.sum(k0*f**q, axis=-1)
            j2[q, active] = np.sum(k2*d*f**q, axis=-1)
    return j0.reshape((order+1,)+shape), j2.reshape((order+1,)+shape)


# ==========================================
# Function: truncated_probability
# Method: Integrate the conditional offset PDF over the angular fraction inside a critical disk.
# ==========================================
def truncated_probability(x, sigma, radius, cutoff):
    from scipy.integrate import quad

    scale = sigma*cutoff
    if radius >= x+scale:
        return 1.
    if radius <= x-scale:
        return 0.
    k2 = cutoff**2
    norm = k2/(-np.expm1(-0.5*k2)) if k2 else 2.

    # ==========================================
    # Function: integrand
    # Method: Weight each allowed offset circle by its fraction within the target radius.
    # ==========================================
    def integrand(u):
        distance = scale*u
        cosine = ((x-radius)*(x+radius)+distance**2)/(2*x*distance)
        fraction = np.arccos(np.clip(cosine, -1., 1.))/np.pi
        return norm*u*np.exp(-0.5*k2*u*u)*fraction

    points = [p for p in (abs(x-radius)/scale, (x+radius)/scale) if 0 < p < 1]
    return quad(integrand, 0., 1., points=points, epsabs=1.e-12)[0]


class ReducedShearProfile:
    """Four universal offset tables; parameter evaluations only interpolate.

    Pass the same bounds and small-offset threshold as the existing OffsetNfw
    object. Its DeltaSigma is supplied separately to preserve the original
    zeroth-order model and its small-offset convention.
    """

    # ==========================================
    # Function: __init__
    # Method: Reuse the truncated ESD quadrature or build full-Gaussian moment tables.
    # ==========================================
    def __init__(self, min_x, max_x, max_sigma, min_sigma=None, truncated=None):
        self.min_sigma = min(0.005, min_x/20, max_sigma/2) if min_sigma is None else min_sigma
        self.cutoff = truncated.cutoff if truncated is not None else None
        if truncated is not None:
            tables = truncated.moment_tables
        else:
            log_sigma = np.linspace(np.log(self.min_sigma), np.log(max_sigma), 128)
            log_x = np.linspace(np.log(min_x/256), np.log(max_x*1.01), 640)
            x = np.exp(log_x)
            values = np.empty((4, log_sigma.size, log_x.size))
            for i, sigma in enumerate(np.exp(log_sigma)):
                j0, j2 = _offset_moments(x, sigma)
                values[:, i] = (j0[1], j0[2], j2[1], j2[2])
            tables = tuple(RectBivariateSpline(log_sigma, log_x, row) for row in values)
        knots = tables[0].get_knots()
        shape = tuple(len(axis)-4 for axis in knots)
        coefficients = np.stack([table.get_coeffs().reshape(shape) for table in tables], axis=-1)
        # One tensor-product spline evaluates the common basis once for all
        # four moments. The individual FITPACK objects are construction-only;
        # retain only this shared coefficient array (SciPy >=1.12).
        self.moments_spline = NdBSpline(knots, coefficients, (3, 3))
        self.spline_lower = np.array([axis[3] for axis in knots])
        self.spline_upper = np.array([axis[-4] for axis in knots])
        # A monotone inverse bracket supplies an upper radius, rather than an
        # interpolated radius that might underestimate a high-kappa tail.
        inverse_radius = np.exp(np.linspace(-40., 25., 8193))
        self.inverse_surface = nfw_projection(inverse_radius)[0][::-1]
        self.inverse_radius = inverse_radius[::-1]

    # ==========================================
    # Function: offset_moments
    # Method: Evaluate all four moments in the same coordinates as the ESD convolution.
    # ==========================================
    def offset_moments(self, x, sigma, *, centered_surface=None, centered_delta=None):
        """Return dimensionless J0,1, J0,2, J2,1 and J2,2."""
        x, sigma = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(sigma, dtype=float))
        shape = x.shape
        x, sigma = x.ravel(), sigma.ravel()
        f = (nfw_projection(x)[0] if centered_surface is None
             else np.broadcast_to(centered_surface, shape).ravel())
        d = (nfw_esd(x) if centered_delta is None
             else np.broadcast_to(centered_delta, shape).ravel())
        result = np.array([f, f*f, d*f, d*f*f])
        active = sigma >= self.min_sigma
        if np.any(active):
            radius = x[active] if self.cutoff is None else x[active]/(sigma[active]*self.cutoff)
            locations = np.column_stack((np.log(sigma[active]), np.log(radius)))
            # Match the original FITPACK boundary evaluation outside its knots;
            # this concerns interpolation coordinates, not convergence values.
            np.clip(locations, self.spline_lower, self.spline_upper, out=locations)
            result[:, active] = self.moments_spline(locations).T
        return result.reshape((4,)+shape)

    def _halo_moments(self, x, sigma, normalization, f_cen):
        f, d = nfw_projection(x)[0], nfw_esd(x)
        j01, j02, j21, j22 = self.offset_moments(
            x, sigma, centered_surface=f, centered_delta=d)
        a, p = normalization, f_cen
        s1 = a*(p*f+(1-p)*j01)
        s2 = a*a*(p*f*f+(1-p)*j02)
        h1 = a*a*(p*d*f+(1-p)*j21)
        h2 = a*a*a*(p*d*f*f+(1-p)*j22)
        return s1, s2, h1, h2, a*f

    def mixed_moments(self, x, sigma, normalization, f_cen, one_delta,
                      external_sigma, external_delta):
        """Return T1, T2 and the centered-reference local total Sigma.

        one_delta is the existing mixed NFW DeltaSigma, including normalization.
        external_delta is stellar+two-halo DeltaSigma. external_sigma is the
        corresponding local surface density: a central point mass contributes
        zero at nonzero R. External components share the total convergence,
        so all stellar/NFW/two-halo cross terms are retained.

        The last return value is a convenient weak-domain proxy, not an upper
        bound on convergence over every possible Rayleigh displacement.
        """
        s1, s2, h1, h2, centered = self._halo_moments(x, sigma, normalization, f_cen)
        e, p = external_sigma, external_delta
        t1 = h1+e*one_delta+p*(s1+e)
        t2 = h2+2*e*h1+e*e*one_delta+p*(s2+2*e*s1+e*e)
        return t1, t2, centered+e

    # ==========================================
    # Function: tail_probability_bound
    # Method: Bound high-kappa probability including any conditional normalization and disk support.
    # ==========================================
    def tail_probability_bound(self, x, sigma, normalization, f_cen,
                               external_sigma, beta_max, threshold=0.5, *, reference_sigma=None):
        """Cheap upper bound on the geometric fraction with kappa>=threshold.

        It bounds the Rayleigh-offset prior using the actual maximum pair beta;
        it is not a PDF-SYM response weight or a global error bound. A caller
        may use it as an explicit weak-model domain prior. No convergence or
        reduced-shear denominator is clipped.

        For a source at x and a critical-radius bound q, the displaced-center
        event is a disk of radius q under a two-dimensional Gaussian. We take
        the smaller of (disk area)*(maximum density) and an upper bound using
        the monotonicity of I0 in the radial Rice-density integral.

        reference_sigma may reuse mixed_moments' third return value, including
        the external surface density, to avoid repeating the centered projection.
        """
        x, sigma, a, fcen, e, beta = np.broadcast_arrays(
            x, sigma, normalization, f_cen, external_sigma, beta_max)
        if reference_sigma is None:
            reference_sigma = a*nfw_projection(x)[0]+e
        centered = beta*np.broadcast_to(reference_sigma, x.shape) >= threshold
        result = np.array(centered, dtype=float, copy=True)
        active = (sigma > 0) & (beta > 0) & (fcen < 1)
        if not np.any(active):
            return result
        xx, ss = x[active], sigma[active]
        target = (threshold/beta[active]-e[active])/a[active]
        index = np.searchsorted(self.inverse_surface, target, side="right")-1
        radius = self.inverse_radius[np.maximum(index, 0)]
        unknown = index < 0  # The entire modeled disk may be above threshold.
        with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
            distance = np.maximum(xx-radius, 0)/ss
            log_area = 2*(np.log(radius)-np.log(ss))-np.log(2.)-0.5*distance*distance
            area_bound = np.exp(np.minimum(log_area, 0.))
            xr, rr = xx/ss, radius/ss
            argument = xr*rr
            log_bessel = (np.log(-np.expm1(-0.5*rr*rr))-0.5*xr*xr
                          +np.log(i0e(argument))+argument)
            bessel_bound = np.exp(np.minimum(log_bessel, 0.))
        # The area formula remains stable when the scaled Bessel expression
        # overflows in an exponentially negligible, extremely narrow tail.
        finite_bessel = np.isfinite(bessel_bound)
        area_bound[finite_bessel] = np.minimum(area_bound[finite_bessel], bessel_bound[finite_bessel])
        if self.cutoff is not None:
            mass = -np.expm1(-0.5*self.cutoff**2)
            area_bound = np.minimum(1., area_bound/mass) if mass else np.ones_like(xx)
            area_bound[xx-radius >= self.cutoff*ss] = 0.
        area_bound[unknown] = 1.
        result[active] = fcen[active]*centered[active]+(1-fcen[active])*area_bound
        return result

    # ==========================================
    # Function: diagnostics
    # Method: Use the same offset law for the third moment and the two high-kappa tails.
    # ==========================================
    def diagnostics(self, x, sigma, normalization, f_cen, one_delta,
                    external_sigma, external_delta, beta_max):
        """Evaluate a third physical moment and high-kappa offset probabilities.

        Intended for a best fit or a small posterior subsample, not every MCMC
        call. No additional tables are kept. The probabilities describe the
        geometric offset prior, not PDF-SYM weights or a guaranteed error bound.
        No critical denominator is evaluated or clipped.
        """
        from scipy.optimize import brentq
        from scipy.stats import ncx2

        x, sigma, a, fcen, e, p, beta_max = np.broadcast_arrays(
            x, sigma, normalization, f_cen, external_sigma, external_delta, beta_max)
        used_sigma = np.where(sigma >= self.min_sigma, sigma, 0.)
        f, d = nfw_projection(x)[0], nfw_esd(x)
        if self.cutoff is None:
            j0, j2 = _offset_moments(x, used_sigma, order=3, points=192)
            j03, j23 = j0[3], j2[3]
        else:
            j03, j23 = np.array(f**3), np.array(d*f**3)
            active = np.flatnonzero(used_sigma)
            for start in range(0, len(active), 128):
                idx = active[start:start+128]
                scale = used_sigma.flat[idx]*self.cutoff
                y, w0, w2 = truncated_kernel(x.flat[idx]/scale, self.cutoff)
                radius = y*scale[:, None]
                power = nfw_projection(radius)[0]**3
                j03.flat[idx] = (w0*power).sum(axis=1)
                j23.flat[idx] = (w2*power*nfw_esd(radius)).sum(axis=1)
        s1, s2, h1, h2, centered = self._halo_moments(x, sigma, a, fcen)
        s3 = a**3*(fcen*f**3+(1-fcen)*j03)
        h3 = a**4*(fcen*d*f**3+(1-fcen)*j23)
        t3 = h3+3*e*h2+3*e*e*h1+e**3*one_delta+p*(s3+3*e*s2+3*e*e*s1+e**3)
        kappa_reference = beta_max*(centered+e)

        # ==========================================
        # Function: probability
        # Method: Mix centered events with the full or conditional offset disk probability.
        # ==========================================
        def probability(threshold):
            answer = np.array(kappa_reference >= threshold, dtype=float)
            for index in np.ndindex(x.shape):
                if used_sigma[index] == 0 or fcen[index] == 1 or beta_max[index] <= 0:
                    continue
                target = (threshold/beta_max[index]-e[index])/a[index]
                if target <= 0:
                    offset_probability = 1.
                else:
                    # For very large F, F(y)=log(2/y)-1 up to exponentially
                    # small terms. The ordinary branch uses the analytic NFW.
                    if target > 35:
                        radius = 2*np.exp(-1-target)
                    else:
                        radius = np.exp(brentq(
                            lambda log_y: float(nfw_projection(np.array(np.exp(log_y)))[0])-target,
                            -40., 40.))
                    ss = used_sigma[index]
                    if self.cutoff is None:
                        offset_probability = ncx2.cdf((radius/ss)**2, 2, (x[index]/ss)**2)
                    else:
                        offset_probability = truncated_probability(x[index], ss, radius, self.cutoff)
                answer[index] = fcen[index]*answer[index]+(1-fcen[index])*offset_probability
            return answer

        return {"third_physical_moment": t3, "centered_reference_kappa": kappa_reference,
                "probability_kappa_above_half": probability(0.5),
                "probability_kappa_above_one": probability(1.)}
