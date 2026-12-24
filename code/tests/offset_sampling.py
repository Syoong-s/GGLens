"""Check the two flat coordinates, conditional Rayleigh moments and independent proposals."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import roots_legendre

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "script"))
from esd_archive import PARAMETERS
from esd_fit import FitProblem, reduced_shear_diagnostics
from esd_nfw import nfw_esd, nfw_projection, truncated_kernel
from esd_sampler import ensemble_diagnostics, sample_ensemble
from reduced_shear_physics import BETA, correlation_fixture


# ==========================================
# Function: reference
# Method: Integrate over the offset and its azimuth directly, splitting the cusp at offset R.
# ==========================================
def reference(x, sigma, cutoff):
    nodes, weights = roots_legendre(128)
    v, w = (nodes+1)/2, weights/2
    phi = np.pi*v**2
    total = np.zeros(5)
    split = min(x/sigma, cutoff)
    for lo, hi in ((0., split), (split, cutoff)):
        if lo == hi:
            continue
        u = (lo+(hi-lo)*np.sin(np.pi*v/2)**2)[:, None]
        du = ((hi-lo)*np.pi/2*np.sin(np.pi*v)*w)[:, None]
        radius = np.hypot(x-sigma*u*np.cos(phi), sigma*u*np.sin(phi))
        spin = nfw_esd(radius)*(1-2*(sigma*u*np.sin(phi)/radius)**2)
        surface = nfw_projection(radius)[0]
        weight = du*u*np.exp(-u**2/2)/(-np.expm1(-cutoff**2/2))*(2*v*w)
        total += [(weight*f).sum() for f in (spin, surface, surface**2, spin*surface, spin*surface**2)]
    return total


# ==========================================
# Function: check_model
# Method: Compare independent integration and both representations of identical physical widths.
# ==========================================
def check_model():
    for k in (.1, 1., 2.5, 8.9):
        _, weights, _ = truncated_kernel(np.r_[np.geomspace(1.e-4, 1.e4, 85), 1.], k)
        np.testing.assert_allclose(weights.sum(axis=1), 1., atol=3.e-10, rtol=0)

    r = np.geomspace(.1, 30., 10)
    beta = np.tile([BETA, BETA**2, BETA], (len(r), 1))
    bounds = dict(offset_truncated=True, offset_cutoff_sigma=1., rsig_prior="rs",
                  prior_min=[12., 1., .05, 0., .1], prior_max=[15.5, 10., .95, 10., 7.])
    args = (r, r*0, np.eye(len(r)), 1.e11, .315, correlation_fixture().tobytes(), beta, beta*0, 2)
    rs = FitProblem(*args, options=bounds)
    eta = FitProblem(*args, options=dict(bounds, rsig_prior="r180m", prior_max=[15.5, 10., .95, 1., 7.]))
    theta = np.array([[13.5, 5., .6, 2., 1.8], [13.2, 4., .4, 3., 1.]])
    converted = theta.copy()
    converted[:, 3] /= converted[:, 1]
    assert np.isfinite(rs.log_probability(theta)).all()
    np.testing.assert_allclose(rs.log_probability(theta), eta.log_probability(converted), rtol=1.e-12)
    np.testing.assert_array_equal(rs.log_prior(theta), 0.)
    for j in range(5):
        excluded = np.tile(theta[0], (2, 1))
        excluded[:, j] = rs.lower[j], rs.upper[j]
        assert np.isneginf(rs.log_probability(excluded)).all()
    assert np.isneginf(eta.log_probability(theta)).all()
    check = reduced_shear_diagnostics(rs, theta, 0)
    assert check["best_max_probability_kappa_above_half"] <= check["max_tail_bound"]+1.e-14

    for k, model in ((1., rs.model), (2.5, FitProblem(*args, options=dict(bounds, offset_cutoff_sigma=2.5)).model)):
        # Include a former near-coincident interpolation knot and points immediately around the edge.
        sigma = np.array([1., 2., .0852968, .3, 1., 1., 1., .4, 1., .1])
        t = np.array([.03, .5, .9085, .95, .99999, 1., 1.00001, 1.02, 2., 40.])
        x = t*sigma*k
        ref = np.array([reference(a, b, k) for a, b in zip(x, sigma)])
        values = np.column_stack((model.offset.evaluate(x, sigma, nfw_esd(x)),
                                  model.reduced_shear.offset_moments(x, sigma).T))
        print(f"Cutoff {k} max absolute difference per moment", np.abs(ref-values).max(axis=0))
        np.testing.assert_allclose(values, ref, rtol=3.e-5, atol=1.e-6)


# ==========================================
# Class: TwoModes
# Method: Supply a known two-mode density with 25 percent weight in the lower offset mode.
# ==========================================
class TwoModes:
    lower = np.zeros(5)
    upper = np.ones(5)

    # ==========================================
    # Function: log_probability
    # Method: Restrict the test mixture to its native open prior coordinate.
    # ==========================================
    @staticmethod
    def log_probability(theta):
        x = theta[:, 3]
        logp = np.logaddexp(-.5*((x-.2)/.035)**2, np.log(3.)-.5*((x-.8)/.035)**2)
        return np.where(np.all((theta > 0) & (theta < 1), axis=1), logp, -np.inf)


# ==========================================
# Function: check_sampling
# Method: Check reproducibility, relative mode weights, independent diagnostics and failure flags.
# ==========================================
def check_sampling():
    settings = (TwoModes(), 20, 500, 100, 872)
    samples = [sample_ensemble(*settings, i) for i in range(2)]
    assert samples[0] == sample_ensemble(*settings, 0) and samples[0] != samples[1]
    chain, stats = [np.asarray([np.frombuffer(b) for b in series]) for series in zip(*samples)]
    chain = chain.reshape(2, 400, 20, 6)
    np.testing.assert_allclose((chain[..., 3] < .5).mean(axis=(1, 2)), .25, atol=.05)
    diag = ensemble_diagnostics(chain, stats, PARAMETERS, 100)
    assert diag["min_ess"] > 0 and diag["max_rhat"] < 1.15
    assert ensemble_diagnostics(chain[:1], stats[:1], PARAMETERS, 100)["status"] == "insufficient"
    chain[0, ..., 3] += 1.
    shifted = ensemble_diagnostics(chain, stats, PARAMETERS, 100)
    assert shifted["max_rhat"] > 1.1 and shifted["status"] == "review"
    json.dumps(shifted, allow_nan=False)


if __name__ == "__main__":
    check_sampling()
    check_model()
    print("Offset and sampler checks passed")
