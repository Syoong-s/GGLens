"""Centered and Rayleigh-miscentered NFW profiles in dimensionless radii."""

import numpy as np

RHO_CRITICAL = 2.77536627e11  # In (M_sun/h) / (Mpc/h)^3.


def halo_radius(mass, mean_density):
    """Return comoving r180m in Mpc/h for a mass in M_sun/h."""
    return np.cbrt(3*mass/(4*np.pi*180*mean_density))


def nfw_scales(mass, concentration, r180):
    scale_radius = r180/concentration
    normalization = mass / (2*np.pi*scale_radius**2*(np.log1p(concentration) -
                            concentration/(1+concentration))*1e12)
    return scale_radius, normalization


# ==========================================
# Function: nfw_projection
# Method: Evaluate the analytic projection and its regular limit at x=1.
# ==========================================
def nfw_projection(x):
    x = np.asarray(x, dtype=float)
    t = x*x - 1.0
    near = np.abs(t) < 1e-4
    inner = (t < 0) & ~near
    outer = (t > 0) & ~near
    h = np.empty_like(x)
    h[near] = 1 + t[near]*(-1/3 + t[near]*(1/5 - t[near]/7))
    h[inner] = np.arccosh(1.0/x[inner]) / np.sqrt(-t[inner])
    h[outer] = np.arctan(np.sqrt(t[outer])) / np.sqrt(t[outer])
    surface = np.empty_like(x)
    surface[near] = 1/3 + t[near]*(-1/5 + t[near]/7)
    surface[~near] = (1.0 - h[~near]) / t[~near]
    return surface, h


# ==========================================
# Function: nfw_esd
# Method: Subtract the analytic local surface density from its interior mean.
# ==========================================
def nfw_esd(x):
    x = np.asarray(x, dtype=float)
    surface, h = nfw_projection(x)
    small = x < 0.08
    g = np.array(np.log(x / 2.0) + h)
    z = x[small]
    s = np.sqrt(1.0 - z*z)
    # Rearrange the two large logarithms before dividing by x^2.
    g[small] = z*z * np.log(2.0/z) / (s*(1+s)) + np.log1p(-z*z / (2*(1+s))) / s
    return 2.0 * g / (x*x) - surface


# ==========================================
# Function: offset_surface
# Method: Integrate the NFW surface density convolved with a 2D isotropic Gaussian.
# ==========================================
def offset_surface(x, sigma, nodes, weights):
    from scipy.special import i0e

    lo = np.maximum(-x/sigma, -9.0)
    half = (9.0 - lo) / 2.0
    t = lo[:, None] + half[:, None] * (nodes + 1)
    u = x[:, None] + sigma * t
    # The exponential in I0 cancels the linear cross term in the Gaussian.
    kernel = np.exp(-0.5*t*t) * i0e(u*x[:, None]/(sigma*sigma)) * u/sigma
    return half * np.sum(weights * kernel * nfw_projection(u)[0], axis=1)


# ==========================================
# Class: OffsetNfw
# Method: Tabulate excess density after Rayleigh averaging of the projected density.
# ==========================================
class OffsetNfw:
    # ==========================================
    # Function: __init__
    # Method: Integrate a log grid after subtracting the constant central surface density.
    # ==========================================
    def __init__(self, min_x, max_x, max_sigma):
        from scipy.integrate import cumulative_simpson
        from scipy.interpolate import RectBivariateSpline
        from scipy.special import roots_legendre

        self.min_sigma = min(0.005, min_x/20, max_sigma/2)
        log_sigma = np.linspace(np.log(self.min_sigma), np.log(max_sigma), 128)
        log_x = np.linspace(np.log(min_x/256), np.log(max_x*1.01), 640)
        x = np.exp(log_x)
        nodes, weights = roots_legendre(96)
        table = np.empty((log_sigma.size, x.size))
        for i, sigma in enumerate(np.exp(log_sigma)):
            baseline = offset_surface(np.array([0.0]), sigma, nodes, weights)[0]
            surface = offset_surface(x, sigma, nodes, weights)
            difference = surface - baseline
            inner = x[0]**2 * difference[0] / 4.0
            diff_area = inner + cumulative_simpson(difference*x*x, x=log_x, initial=0)
            area = inner + baseline*x[0]**2/2.0
            area += cumulative_simpson(surface*x*x, x=log_x, initial=0)
            # Removing the constant is stable near the center; the direct integral
            # avoids subtracting two large areas in the outer halo.
            table[i] = np.where(x < sigma/4, 2*diff_area/(x*x) - difference,
                                2*area/(x*x) - surface)
        self.table = RectBivariateSpline(log_sigma, log_x, table)

    # ==========================================
    # Function: evaluate
    # Method: Interpolate the offset profile, taking the centered limit for vanishing width.
    # ==========================================
    def evaluate(self, x, sigma, centered):
        sigma = np.broadcast_to(sigma, x.shape)
        result = centered.copy()
        valid = sigma >= self.min_sigma
        result[valid] = self.table.ev(np.log(sigma[valid]), np.log(x[valid]))
        return result


# ==========================================
# Function: truncated_kernel
# Method: Integrate spin zero and spin two over the allowed angles at each true radius.
# ==========================================
def truncated_kernel(ratio, cutoff, points=56):
    """Return true radii and weights in units of the maximum offset K*R_sig.

    In the true-center plane y is the radius and t=R/(K*R_sig). The Gaussian
    density has support |y_vec - t_vec| <= 1. The two radial intervals cover
    full circles and arcs, respectively. Their common boundary is |1-t|.
    """
    from scipy.special import roots_legendre

    t = np.ravel(ratio)[:, None]
    nodes, weights = roots_legendre(points)
    v, w = (nodes+1)/2, weights/2
    # Resolve both tangencies and the integrable log cusp at the origin.
    z = np.sin(np.pi*v/2)**2
    dz = np.pi/2*np.sin(np.pi*v)*w
    full = np.maximum(1-t, 0)
    width = 2*np.minimum(t, 1)
    y = np.concatenate((np.where(t < 1, full*z, 1.), np.abs(t-1)+width*z), axis=1)
    dy = np.concatenate((full*dz, width*dz), axis=1)
    # (1-(y-t)^2)/(4*t*y) in the partial interval, stable at small t.
    u = np.minimum(t, 1)*(1-z)
    half_sine2 = u*(1-u)/(t*y[:, points:])
    arc = 2*np.arcsin(np.sqrt(np.clip(half_sine2, 0., 1.)))
    angle = np.concatenate((np.full_like(arc, np.pi), arc), axis=1)
    # Conditional 2D Gaussian density. expm1 keeps the small-cut limit uniform in area.
    k2 = cutoff**2
    norm = k2/(-np.expm1(-0.5*k2)) if k2 else 2.
    common = norm*y*dy*angle/np.pi*np.exp(-0.5*k2*(y-t)**2)
    phi = angle[..., None]*v
    angular = w*np.exp(-2*k2*(t*y)[..., None]*np.sin(phi/2)**2)
    return y, common*angular.sum(axis=-1), common*(angular*np.cos(2*phi)).sum(axis=-1)


# ==========================================
# Class: TruncatedOffsetNfw
# Method: Tabulate the conditional Rayleigh convolution in log width and log radius/cutoff.
# ==========================================
class TruncatedOffsetNfw:
    # ==========================================
    # Function: __init__
    # Method: Resolve the sharp offset edge at ratio one with a shared grid for all moments.
    # ==========================================
    def __init__(self, min_x, max_x, max_sigma, cutoff, reduced_shear):
        from scipy.interpolate import RectBivariateSpline

        self.cutoff = cutoff
        self.min_sigma = min(0.005, min_x/20, max_sigma/2)
        log_sigma = np.linspace(np.log(self.min_sigma), np.log(max_sigma), 128)
        lo = min(-1., np.log(min_x/(cutoff*max_sigma))-.01)
        hi = max(1., np.log(max_x/(cutoff*self.min_sigma))+.01)
        # Join non-overlapping grids. Near-coincident spline knots can amplify roundoff.
        edge = np.r_[np.geomspace(1.e-5, .1, 40), np.linspace(.1, 1., 55)[1:]]
        log_t = np.r_[-np.arange(1.04, -lo+.04, .04)[::-1], -edge[::-1], 0.,
                      edge, np.arange(1.04, hi+.04, .04)]
        y, w0, w2 = truncated_kernel(np.exp(log_t), cutoff)
        values = np.empty((5 if reduced_shear else 1, log_sigma.size, log_t.size))
        for i, sigma in enumerate(np.exp(log_sigma)):
            radius = y*(sigma*cutoff)
            spin = w2*nfw_esd(radius)
            values[0, i] = spin.sum(axis=1)
            if reduced_shear:
                f = nfw_projection(radius)[0]
                values[1:, i] = [(w*f).sum(axis=1) for w in (w0, w0*f, spin, spin*f)]
        self.table, *self.moment_tables = [RectBivariateSpline(log_sigma, log_t, val) for val in values]

    # ==========================================
    # Function: evaluate
    # Method: Interpolate the spin-two moment and retain the centered zero-width limit.
    # ==========================================
    def evaluate(self, x, sigma, centered):
        sigma = np.broadcast_to(sigma, x.shape)
        result = centered.copy()
        valid = sigma >= self.min_sigma
        result[valid] = self.table.ev(np.log(sigma[valid]), np.log(x[valid]/(sigma[valid]*self.cutoff)))
        return result
