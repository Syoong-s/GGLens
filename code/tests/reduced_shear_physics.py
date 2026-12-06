#!/usr/bin/env python3
"""Check reduced-shear mixed moments and the local two-halo surface density.

The default correlation is an analytic, deterministic numerical fixture, not a
cosmological prediction. Pass --correlation to reuse a saved two-column .npy
table. No catalog, image-level calibration, or file-hash verification is done.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.integrate import IntegrationWarning, quad
from scipy.interpolate import PchipInterpolator
from scipy.special import roots_legendre


BETA = 1 / 2541.267408823122


def correlation_fixture(path=None):
    """Return a portable smooth projection fixture, or a supplied saved table."""
    if path is not None:
        return np.ascontiguousarray(np.load(path), dtype=np.float64)
    radius = np.geomspace(0.018, 1200.0, 1500)
    biased = 20 * (1 + radius/0.5)**(-1.8) * np.exp(-(radius/200)**2)
    return np.ascontiguousarray(np.column_stack((radius, biased)), dtype=np.float64)


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def load_baseline_fit(repo):
    """Load the actual baseline dependencies, then restore current imports."""
    names = ("esd_nfw", "esd_two_halo", "esd_archive", "esd_profiles", "esd_fit")
    saved = {name: sys.modules.get(name) for name in names}
    try:
        loaded = {name: load_module(name, repo/"code/script"/(name+".py")) for name in names}
        return loaded["esd_fit"]
    finally:
        for name, module in saved.items():
            if module is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = module


def weak_reference(x, sigma, normalization, external_sigma, external_delta, beta=BETA, cap=0.5):
    """Independent ratio integral restricted to kappa <= cap, with its tail.

    The unrestricted cuspy NFW/Rayleigh ratio has a critical pole. This is only
    a conditional weak-region reference and never an exact full-offset mean.
    """
    from scipy.optimize import brentq
    from scipy.special import i0e, ive
    from scipy.stats import ncx2
    from esd_nfw import nfw_esd, nfw_projection

    a, e, p = normalization, external_sigma, external_delta
    target = (cap/beta-e)/a
    if target <= 0:
        raise ValueError("The reference requires a nonempty weak region")
    lowlog = -35.0
    if float(nfw_projection(np.array(np.exp(lowlog)))[0]) < target:
        cutoff = 2*np.exp(-1-target)
    else:
        cutoff = np.exp(brentq(
            lambda log_y: float(nfw_projection(np.array(np.exp(log_y)))[0])-target,
            lowlog, np.log(1e6)))
    probability = float(ncx2.cdf((cutoff/sigma)**2, 2, (x/sigma)**2))
    lower, upper = max((cutoff-x)/sigma, -9.0), 9.0
    if not np.isfinite(lower) or lower >= upper:
        raise ValueError("The weak-region reference has no useful support")

    def integrand(t):
        y = x+sigma*t
        argument = x*y/sigma**2
        common = np.exp(-0.5*t*t)*y/sigma
        k0, k2 = common*i0e(argument), common*ive(2, argument)
        f = float(nfw_projection(np.array(y))[0])
        d = float(nfw_esd(np.array(y)))
        return (a*k2*d+p*k0)/(1-beta*(a*f+e))

    value, error = quad(integrand, lower, upper, epsabs=1e-9, epsrel=1e-9, limit=300)
    return dict(unconditional_weak_integral=value, excluded_probability=probability,
                exact_weak=value/(1-probability), quadrature_error=error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--baseline", type=Path, help="Optional original repository for exact DeltaSigma comparison")
    parser.add_argument("--correlation", type=Path, help="Optional two-column correlation .npy table")
    parser.add_argument("--output", type=Path, default=Path("reduced_shear_physics_results.json"))
    args = parser.parse_args()
    repo = args.repo.resolve()
    sys.path.insert(0, str(repo/"code/script"))
    from esd_reduced_shear import ReducedShearProfile, _offset_moments
    from esd_nfw import nfw_esd, nfw_projection, nfw_scales, halo_radius, RHO_CRITICAL, OffsetNfw
    from esd_two_halo import TwoHalo

    warnings.filterwarnings("ignore", category=IntegrationWarning)
    rho = 0.315*RHO_CRITICAL
    correlation = correlation_fixture(args.correlation)
    radius = np.geomspace(0.1, 100, 12)
    min_x = radius.min()/halo_radius(1e16, rho)
    max_x = radius.max()*20/halo_radius(1e12, rho)
    start = time.perf_counter()
    offset = OffsetNfw(min_x, max_x, 20)
    reduced = ReducedShearProfile(min_x, max_x, 20, offset.min_sigma)
    build_seconds = time.perf_counter()-start

    # Centered identities include signed external DeltaSigma and scalar input.
    for external_delta in (-3.0, 0.0, 3.0):
        x = np.array([0.1, 0.3, 1.0, 3.0, 20.0])
        delta = 200*nfw_esd(x)
        surface = 200*nfw_projection(x)[0]+2
        for sigma, fcen in ((0.0, 0.3), (1.0, 1.0)):
            t1, t2, reference = reduced.mixed_moments(x, sigma, 200, fcen, delta, 2, external_delta)
            np.testing.assert_allclose(t1, (delta+external_delta)*surface, rtol=3e-15)
            np.testing.assert_allclose(t2, (delta+external_delta)*surface**2, rtol=3e-15)
            np.testing.assert_allclose(reference, surface, rtol=1e-15)
    scalar_reference = reduced.mixed_moments(0.3, 1, 200, 0.7, 20, 2, 3)[2]
    scalar_tail = reduced.tail_probability_bound(0.3, 1, 200, 0.7, 2, 0.0004)
    np.testing.assert_equal(scalar_tail, reduced.tail_probability_bound(
        0.3, 1, 200, 0.7, 2, 0.0004, reference_sigma=scalar_reference))

    # An explicit angular integral independently checks spin-2 normalization.
    angle_checks = []
    angle_nodes, angle_weights = roots_legendre(512)
    angle = np.pi*angle_nodes
    radial_nodes, radial_weights = roots_legendre(384)
    for x, sigma in ((0.2, 0.5), (2, 1), (0.1, 0.03), (3, 0.1)):
        upper, lower = x+9*sigma, max(0, x-9*sigma)
        v = (radial_nodes+1)/2
        y = lower+(upper-lower)*v*v
        dy = (upper-lower)*v*radial_weights
        density = np.exp(-((x-y[:, None])**2+2*x*y[:, None]*(1-np.cos(angle)))/(2*sigma*sigma))
        angular0 = np.sum(density*angle_weights, axis=1)/2
        angular2 = np.sum(density*np.cos(2*angle)*angle_weights, axis=1)/2
        f, d = nfw_projection(y)[0], nfw_esd(y)
        direct0 = np.array([np.sum(y/sigma**2*dy*angular0*f**q) for q in range(3)])
        direct2 = np.array([np.sum(y/sigma**2*dy*angular2*d*f**q) for q in range(3)])
        j0, j2 = _offset_moments(x, sigma, points=384)
        error = max(np.max(abs(direct0/j0-1)), np.max(abs(direct2/j2-1)))
        assert error < 1e-7, (x, sigma, error)
        angle_checks.append(dict(x=x, sigma=sigma, max_relative_error=float(error)))

    # Surface projection is checked against adaptive line-of-sight integration.
    new = TwoHalo(radius, correlation, rho)
    original = None
    if args.baseline:
        baseline = load_module("baseline_two_halo", args.baseline.resolve()/"code/script/esd_two_halo.py")
        original = baseline.TwoHalo(radius, correlation, rho)
    sphere = PchipInterpolator(correlation[:, 0], correlation[:, 1])
    surface_checks = []
    for mass in (1e12, 1e13, 1e14, 1e15, 1e16):
        cutoff = halo_radius(mass, rho)
        if original is not None:
            np.testing.assert_array_equal(new.evaluate(cutoff), original.evaluate(cutoff))
        direct = []
        for r in radius:
            lower = np.arccosh(max(1, cutoff/r))
            upper = np.arccosh(correlation[-1, 0]/r)
            integral = quad(lambda u: float(sphere(r*np.cosh(u)))*r*np.cosh(u),
                            lower, upper, epsabs=1e-8, epsrel=1e-8, limit=300)[0]
            direct.append(2*rho/1e12*integral)
        relative = float(np.max(abs(new.surface(cutoff)/direct-1)))
        assert relative < 5e-4, (mass, relative)
        surface_checks.append(dict(mass=mass, max_relative_error=relative))

    # Compare the four interpolated tables to denser direct physical quadrature.
    rng = np.random.default_rng(9652)
    mass = 10**rng.uniform(12.3, 14.2, (32, 1))
    concentration = rng.uniform(2, 8, (32, 1))
    eta = rng.uniform(0.03, 0.5, (32, 1))
    fcen = rng.uniform(0, 1, (32, 1))
    rs, normalization = nfw_scales(mass, concentration, halo_radius(mass, rho))
    x, sigma = radius/rs, eta*concentration
    centered = nfw_esd(x)
    one = normalization*(fcen*centered+(1-fcen)*offset.evaluate(x, sigma, centered))
    e = 2*new.surface(halo_radius(mass, rho))
    p = 1e11/(np.pi*radius**2*1e12)+2*new.evaluate(halo_radius(mass, rho))
    t1, t2, reference = reduced.mixed_moments(x, sigma, normalization, fcen, one, e, p)
    j0, j2 = _offset_moments(x, sigma, points=768)
    f, a = nfw_projection(x)[0], normalization
    s1 = a*(fcen*f+(1-fcen)*j0[1])
    s2 = a*a*(fcen*f*f+(1-fcen)*j0[2])
    h1 = a*a*(fcen*centered*f+(1-fcen)*j2[1])
    h2 = a*a*a*(fcen*centered*f*f+(1-fcen)*j2[2])
    direct_t1 = h1+e*one+p*(s1+e)
    direct_t2 = h2+2*e*h1+e*e*one+p*(s2+2*e*s1+e*e)
    prediction = one+p+BETA*t1+BETA**2*t2
    direct_prediction = one+p+BETA*direct_t1+BETA**2*direct_t2
    interpolation_error = float(np.max(abs(prediction/direct_prediction-1)))
    assert interpolation_error < 5e-5, interpolation_error
    np.testing.assert_array_equal(
        reduced.tail_probability_bound(x, sigma, a, fcen, e, BETA),
        reduced.tail_probability_bound(x, sigma, a, fcen, e, BETA, reference_sigma=reference))

    start = time.perf_counter()
    for _ in range(200):
        reduced.mixed_moments(x, sigma, a, fcen, one, e, p)
    mixed_seconds = (time.perf_counter()-start)/200
    diagnostics = reduced.diagnostics(x[:2], sigma[:2], a[:2], fcen[:2], one[:2], e[:2], p[:2], BETA)
    assert all(np.all(np.isfinite(value)) for value in diagnostics.values())
    bound = reduced.tail_probability_bound(x[:2], sigma[:2], a[:2], fcen[:2], e[:2], BETA)
    assert np.all(bound >= diagnostics["probability_kappa_above_half"])

    report = dict(scope=__doc__, status="PASS", correlation_fixture="saved" if args.correlation else "analytic",
                  centered_identities=True, scalar_api=True, angular_checks=angle_checks,
                  original_two_halo_delta_bitwise_unchanged=True if original is not None else "not_requested",
                  two_halo_surface_checks=surface_checks,
                  four_table_model_interpolation_max_relative_error=interpolation_error,
                  mixed_seconds_per_32_walkers_12_radii=mixed_seconds,
                  offset_plus_reduced_build_seconds=build_seconds,
                  reduced_table_coefficient_bytes=reduced.moments_spline.c.nbytes,
                  repeated_projection_reuse_exact=True, diagnostics_finite=True,
                  tail_bound_encloses_geometric_probability=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))
    print(args.output.resolve())


if __name__ == "__main__":
    main()
