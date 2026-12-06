#!/usr/bin/env python3
"""Independent population PDF-SYM response under exact reduced-shear injection.

The signed counts are analytic normal probabilities, so these comparisons have
no shape-noise realization error or histogram discretization. The inputs are
deliberately controlled synthetic distributions, not a claim about a catalog.
No production code or file-hash verification is used.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr


def normal_density(x):
    return np.exp(-np.asarray(x)**2/2)/np.sqrt(2*np.pi)


def pdf_edges(p, mean, sigma):
    upper = float(np.max(np.abs(mean)+12*sigma))
    def cdf(value):
        return float(p @ (ndtr((value-mean)/sigma)-ndtr((-value-mean)/sigma)))
    internal = [brentq(lambda value: cdf(value)-q, 0., upper, xtol=1e-15)
                for q in (.2, .4, .6, .8)]
    return np.r_[0., internal, np.inf]


def signed_counts(p, mean, sigma, edges):
    lo, hi = edges[:-1, None], edges[1:, None]
    positive = ndtr((hi-mean)/sigma)-ndtr((lo-mean)/sigma)
    negative = ndtr((-lo-mean)/sigma)-ndtr((-hi-mean)/sigma)
    return (positive-negative) @ p, (positive+negative) @ p


def response(p, beta, d, mean, sigma, edges):
    lo, hi = edges[:-1, None], edges[1:, None]
    boundary = (normal_density((lo-mean)/sigma)+normal_density((-lo-mean)/sigma)
                -normal_density((hi-mean)/sigma)-normal_density((-hi-mean)/sigma))/sigma
    derivatives = np.array([boundary @ (p*d*beta**q) for q in range(3)])
    _, occupancy = signed_counts(p, mean, sigma, edges)
    information = np.sum(derivatives[0]**2/occupancy)
    return np.array([np.sum(derivatives[0]*a/occupancy)/information
                     for a in derivatives[1:]])


def local_second_coefficient(p, beta, d, noise_center, sigma, edges, signal):
    """Exact second-order stationary-point coefficient at a symmetric baseline.

    Keeps derivatives of signed counts, total occupancy, and the score itself.
    Conditional symmetry makes the extra nonlinear contribution vanish; only
    unconditional symmetry does not. This is an independent smooth-population
    calculation, not an added production estimator or an estimated uncertainty.
    """
    lo, hi = edges[:-1, None], edges[1:, None]
    points = [(lo-noise_center)/sigma, (-lo-noise_center)/sigma,
              (hi-noise_center)/sigma, (-hi-noise_center)/sigma]
    densities = [normal_density(x) for x in points]
    slopes = [np.multiply(x, density, out=np.zeros_like(x), where=np.isfinite(x))
              for x, density in zip(points, densities)]
    kernel = (densities[0]+densities[1]-densities[2]-densities[3])/sigma
    second = (slopes[0]+slopes[1]-slopes[2]-slopes[3])/sigma**2
    total_derivative = (densities[0]-densities[1]-densities[2]+densities[3])/sigma
    signed, occupancy = signed_counts(p, noise_center, sigma, edges)
    if np.max(np.abs(signed)) > 1e-12:
        raise AssertionError("Taylor benchmark requires a symmetric baseline PDF")
    a0, a1, a2 = [kernel @ (p*d*beta**q) for q in range(3)]
    information = np.sum(a0*a0/occupancy)
    first = signal*np.sum(a0*a1/occupancy)/information
    linear_second = signal*np.sum(a0*a2/occupancy)/information
    residual_direction = signal*d*beta-d*first
    b1 = kernel @ (p*residual_direction)
    second_counts = second @ (p*residual_direction**2)
    score_change = second @ (p*d*residual_direction)
    total_change = total_derivative @ (p*residual_direction)
    total_score = total_derivative @ (p*d)
    extra = np.sum(.5*a0*second_counts/occupancy+b1*score_change/occupancy
                   -b1*a0*total_change/occupancy**2-.5*b1*b1*total_score/occupancy**2)/information
    return dict(first=first, linear_second=linear_second, nonlinear_second=extra,
                exact_second=linear_second+extra)


def population_fit(p, d, mean_g, sigma, edges, center, width):
    def cost(value):
        signed, total = signed_counts(p, mean_g-value*d, sigma, edges)
        return 0.5*np.sum(np.divide(signed*signed, total, out=np.zeros_like(total), where=total > 0))
    # The grid locates the relevant minimum before a scalar local refinement.
    grid = np.linspace(center-10*width, center+10*width, 4001)
    values = np.array([cost(value) for value in grid])
    index = int(np.argmin(values))
    if index in (0, len(grid)-1):
        raise AssertionError("Population minimum not bracketed")
    fitted = minimize_scalar(cost, bounds=(grid[index-1], grid[index+1]),
                             method="bounded", options={"xatol": 1e-11})
    if not fitted.success:
        raise AssertionError(fitted.message)
    return float(fitted.x), float(fitted.fun)


def run_case(name, probability, beta, gain, sigma, signal=30., noise_center=None):
    p, beta, gain, sigma = map(np.asarray, (probability, beta, gain, sigma))
    d = beta*gain
    noise_center = np.zeros_like(d) if noise_center is None else np.asarray(noise_center)
    baseline_mean = signal*d+noise_center
    baseline_edges = pdf_edges(p, baseline_mean, sigma)
    width = float(np.sqrt((p @ (sigma**2+noise_center**2))/(p @ d**2)))
    base_fit, _ = population_fit(p, d, baseline_mean, sigma, baseline_edges, signal, width)
    base_response = response(p, beta, d, baseline_mean-base_fit*d, sigma, baseline_edges)
    expansion = local_second_coefficient(p, beta, d, noise_center, sigma, baseline_edges, signal)
    rows = []
    kappas = (.005, .01, .02, .05, .1, .2) if np.any(noise_center) else (.05, .1, .2)
    for kappa in kappas:
        surface = kappa/np.max(beta)
        mean = noise_center+signal*d/(1-beta*surface)
        current_edges = pdf_edges(p, mean, sigma)
        center = float(p @ mean/(p @ d))
        fitted, cost = population_fit(p, d, mean, sigma, current_edges, center, width)
        observed_response = response(p, beta, d, mean-fitted*d, sigma, current_edges)
        first = signal*(1+observed_response[0]*surface)
        second = first+signal*observed_response[1]*surface**2
        base_prediction = signal*(1+base_response[0]*surface+base_response[1]*surface**2)
        rows.append(dict(kappa_max=kappa, sigma=surface, measured=fitted, baseline=base_fit,
                         observed_L1=float(observed_response[0]), observed_L2=float(observed_response[1]),
                         order1=first, order2=second, baseline_response_order2=base_prediction,
                         order1_minus_exact_over_signal=(first-fitted)/signal,
                         order2_minus_exact_over_signal=(second-fitted)/signal,
                         population_minimum_cost=cost))
    return dict(name=name, probability=p.tolist(), beta=beta.tolist(), gain=gain.tolist(),
                noise_sigma=sigma.tolist(), noise_center=noise_center.tolist(), delta_sigma=signal,
                baseline_response=base_response.tolist(), local_expansion=expansion, results=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reduced_shear_population_results.json"))
    args = parser.parse_args()
    cases = [
        run_case("constant_beta", [.5, .5], [2e-4, 2e-4], [1., 2.], [.2, .6]),
        run_case("same_noise_geometry_mixture", [.5, .5], [1e-4, 5e-4], [1., 1.], [.3, .3]),
        run_case("noise_correlated_with_geometry", [.7, .3], [1e-4, 5e-4], [.8, 1.5], [.2, .5]),
        run_case("signed_D_near_cancellation", [.5, .5], [1e-4, 5e-4], [1., -.18], [.3, .3]),
        run_case("low_noise_nonlinear_stress", [.5, .5], [1e-4, 5e-4], [1., 1.], [.001, .003]),
        run_case("conditionally_asymmetric_noise_stress", [.25]*4, [1e-4, 5e-4, 1e-4, 3e-4],
                 [1., .4, 2., 1.5], [.002, .002, .004, .004], noise_center=[-.005, .005, -.01, .01]),
    ]
    failures = 0
    for case in cases:
        print(case["name"])
        coefficients = case["local_expansion"]
        print(f"  local Sigma^2 coefficient: linear={coefficients['linear_second']:.10g}, "
              f"nonlinear={coefficients['nonlinear_second']:.10g}, exact={coefficients['exact_second']:.10g}")
        for row in case["results"]:
            print(f"  kappa_max={row['kappa_max']:.3g} measured={row['measured']:.9f} "
                  f"m1={row['order1']:.9f} m2={row['order2']:.9f} "
                  f"(m2-d)/DeltaSigma={row['order2_minus_exact_over_signal']:+.5%}")
            if case["name"] == "constant_beta":
                expected = case["delta_sigma"]/(1-row["kappa_max"])
                passed = abs(row["measured"]-expected) < 2e-5
                print(f"{'PASS' if passed else 'FAIL'} constant-beta exact reduced-shear identity")
                failures += not passed
            baseline_ok = abs(row["baseline"]-case["delta_sigma"]) < 2e-5
            if not baseline_ok:
                failures += 1
                print("FAIL baseline population did not recover injected DeltaSigma")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(cases, indent=2, allow_nan=False)+"\n")
    print(f"FAILURES={failures}")
    print(f"Results: {args.output.resolve()}")
    return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
