#!/usr/bin/env python3
"""Check model wiring and a noiseless weak-region physical profile injection.

The independent reference has a single source plane and explicitly restricts
the offset integral to kappa <= 0.5. This checks physical/model wiring, not
catalog or image-level calibration and not PDF-SYM compression for arbitrary
real catalogs. No file-hash verification is performed.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.integrate import IntegrationWarning, quad
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares

from reduced_shear_physics import BETA, correlation_fixture, load_baseline_fit, weak_reference


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--baseline", type=Path, help="Optional original repository for exact zero-order comparison")
    parser.add_argument("--correlation", type=Path, help="Optional two-column correlation .npy table")
    parser.add_argument("--output", type=Path, default=Path("reduced_shear_model_results.json"))
    args = parser.parse_args()
    sys.path.insert(0, str(args.repo.resolve()/"code/script"))
    from esd_fit import FitProblem, LOWER, UPPER, reduced_shear_diagnostics
    from esd_profiles import evaluate_profile_draws, curve_terms
    from esd_two_halo import TwoHalo
    from esd_nfw import nfw_scales, nfw_projection, nfw_esd, halo_radius, RHO_CRITICAL

    warnings.filterwarnings("ignore", category=IntegrationWarning)
    rho = 0.315*RHO_CRITICAL
    correlation = correlation_fixture(args.correlation)
    sphere = PchipInterpolator(correlation[:, 0], correlation[:, 1])
    radius = np.geomspace(0.1, 20, 18)
    response = np.column_stack((np.full(radius.size, BETA), np.full(radius.size, BETA**2),
                                np.full(radius.size, float(np.float32(BETA)))))
    response_noise = np.zeros((radius.size, 3))
    true = np.array([14.0, 5.0, 0.7, 0.2, 2.0])
    mass, concentration, fcen, eta, bias = 10**true[0], *true[1:]
    cutoff = halo_radius(mass, rho)
    rs, normalization = nfw_scales(mass, concentration, cutoff)
    two = bias*TwoHalo(radius, correlation, rho).evaluate(cutoff)
    injected = []
    excluded = []
    for i, r in enumerate(radius):
        lower, upper = np.arccosh(max(1, cutoff/r)), np.arccosh(correlation[-1, 0]/r)
        e = 2*bias*rho/1e12*quad(lambda u: float(sphere(r*np.cosh(u)))*r*np.cosh(u),
                               lower, upper, epsabs=1e-9, epsrel=1e-9, limit=250)[0]
        p = 1e11/(np.pi*r*r*1e12)+two[i]
        x = r/rs
        surface = normalization*float(nfw_projection(np.array(x))[0])+e
        assert BETA*surface < 0.5
        centered = (normalization*float(nfw_esd(np.array(x)))+p)/(1-BETA*surface)
        off = weak_reference(x, eta*concentration, normalization, e, p)
        tail = (1-fcen)*off["excluded_probability"]
        injected.append((fcen*centered+(1-fcen)*off["unconditional_weak_integral"])/(1-tail))
        excluded.append(tail)
    injected = np.array(injected)
    sigma = 0.01*np.maximum(abs(injected), 1)
    covariance = np.diag(sigma*sigma)
    common = (radius, injected, covariance, 1e11, 0.315, correlation.tobytes())
    problem = FitProblem(*common, response, response_noise, 2, 0.2, 0.001)
    legacy = FitProblem(*common, reduced_shear_order=0)
    first_order = FitProblem(*common, response, response_noise, 1, 0.2, 0.001)

    # Load original dependencies as well as the original HaloModel implementation.
    theta = np.array([true, [13.8, 4.0, 0.6, 0.15, 1.8], [14.1, 5.5, 0.8, 0.3, 2.2]])
    if args.baseline:
        baseline = load_baseline_fit(args.baseline.resolve())
        original = baseline.HaloModel(radius, 1e11, 0.315, correlation)
        original_two = baseline.TwoHalo(radius, correlation, rho)
        np.testing.assert_array_equal(legacy.prediction(theta)["total"],
                                      sum(original.components(theta, radius, original_two)))

    # Orders one/two and the full fixed-covariance likelihood use the same path.
    prediction = problem.prediction(theta)
    first = first_order.prediction(theta)
    np.testing.assert_allclose(prediction["correction"],
                               response[:, 0]*prediction["first"]+response[:, 1]*prediction["second"], rtol=1e-15)
    np.testing.assert_allclose(first["correction"], response[:, 0]*first["first"], rtol=1e-15)
    expected = -0.5*np.sum(((injected-prediction["total"])/sigma)**2, axis=1)
    np.testing.assert_allclose(problem.log_probability(theta), expected, rtol=1e-13, atol=1e-13)

    # The tail prior must reject some states that pass the centered proxy alone.
    rejected = None
    for logmass in (13.5, 14.0, 14.5):
        proposal = np.array([[logmass, 19.5, 0.001, 0.1, 2.0]])
        trial = problem.prediction(proposal)
        if np.max(abs(trial["kappa"])) < 0.2 and np.max(trial["tail"]) >= 0.001:
            assert np.isneginf(problem.log_probability(proposal)[0])
            rejected = dict(theta=proposal[0].tolist(), max_kappa=float(np.max(abs(trial["kappa"]))),
                            max_tail=float(np.max(trial["tail"])))
            break
    assert rejected is not None

    # Display/archive components reproduce the fit exactly at observed radii.
    curves = evaluate_profile_draws(problem, theta, 0, 3, 211)
    rr, _, _, _, total = curve_terms(curves, radius, problem.model.stellar_mass)
    at = np.searchsorted(rr, radius)
    np.testing.assert_array_equal(total[at][:, curves.rows].T, prediction["total"])
    assert curves.components.shape[0] == 3

    # One upward float32 step encloses each original positive double beta that
    # rounded to the stored value, including both sides of that rounding cell.
    stored = np.array([1e-7, 1e-5, 0.0004, 0.001], dtype=np.float32)
    lower = np.nextafter(stored, np.float32(-np.inf)).astype(float)
    upper = np.nextafter(stored, np.float32(np.inf)).astype(float)
    originals = np.stack((stored.astype(float)-0.49*(stored.astype(float)-lower),
                          stored.astype(float)+0.49*(upper-stored.astype(float))))
    np.testing.assert_array_equal(originals.astype(np.float32), np.broadcast_to(stored, originals.shape))
    assert np.all(originals <= upper)

    # Recover all five parameters of the independent, noiseless profile.
    fits = {}
    start_params = true+np.array([0.02, -0.3, -0.04, 0.015, 0.1])
    for label, fit_problem in (("uncorrected", legacy), ("second_order", problem)):
        def residual(parameters):
            return (fit_problem.prediction(parameters)["total"][0]-injected)/sigma
        fit = least_squares(residual, start_params, bounds=(LOWER+1e-6, UPPER-1e-6),
                            xtol=1e-10, ftol=1e-10, gtol=1e-10, max_nfev=200)
        assert fit.success, fit.message
        assert np.isfinite(fit_problem.log_probability(fit.x[None, :])[0])
        fits[label] = dict(parameters=fit.x.tolist(), chi2=float(np.dot(fit.fun, fit.fun)),
                           max_profile_residual_sigma=float(np.max(abs(fit.fun))), nfev=fit.nfev)
    assert fits["second_order"]["chi2"] < fits["uncorrected"]["chi2"]
    assert abs(fits["second_order"]["parameters"][0]-true[0]) < 0.01

    batch = np.tile(theta, (11, 1))[:32]
    timings = {}
    for label, fit_problem in (("uncorrected", legacy), ("second_order", problem)):
        start = time.perf_counter()
        for _ in range(200):
            fit_problem.log_probability(batch)
        timings[label] = (time.perf_counter()-start)/200
    diagnostics = reduced_shear_diagnostics(problem, theta, 0)
    report = dict(scope=__doc__, status="PASS", correlation_fixture="saved" if args.correlation else "analytic",
                  zero_order_exactly_unchanged=True if args.baseline else "not_requested",
                  correction_and_likelihood_consistent=True, tail_domain_rejection=rejected,
                  display_observed_points_exactly_match=True, float32_beta_upper_enclosure=True,
                  injected_parameters=true.tolist(), injection_max_excluded_probability=max(excluded),
                  profile_recovery=fits, seconds_per_32_walkers_18_radii=timings,
                  corrected_to_uncorrected_time_ratio=timings["second_order"]/timings["uncorrected"],
                  diagnostics=diagnostics)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))
    print(args.output.resolve())


if __name__ == "__main__":
    main()
