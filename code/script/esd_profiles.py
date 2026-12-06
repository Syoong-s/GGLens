"""Generate and restore the joint ESD curve draws."""

from dataclasses import dataclass

import numpy as np

from esd_archive import CurveArchive
from esd_nfw import RHO_CRITICAL, halo_radius, nfw_esd, nfw_scales

PERCENTILES = (2.5, 16, 50, 84, 97.5)


@dataclass(frozen=True)
class Profiles:
    radius: np.ndarray
    best: np.ndarray
    quantiles: np.ndarray


def stellar_profile(radius, stellar_mass):
    return stellar_mass / (np.pi*radius*radius*1e12)


def evaluate_profile_draws(problem, posterior, best_index, limit, seed):
    from esd_two_halo import TwoHalo

    count = min(limit, len(posterior))
    if count == len(posterior):
        indices = np.arange(count, dtype="<u4")
    else:
        rng = np.random.default_rng(np.random.SeedSequence([seed, 4796]))
        indices = np.sort(rng.choice(len(posterior), count, replace=False)).astype("<u4")

    smooth = np.geomspace(problem.r.min(), problem.r.max(), 180)
    radius = np.union1d(smooth, problem.r)
    extra_radii = np.setdiff1d(radius, problem.r).astype("<f8", copy=False)
    candidates = posterior[np.append(indices, best_index)]
    _, keep, mapping = np.unique(candidates.view(np.uint64), axis=0,
                                 return_index=True, return_inverse=True)
    mapping = mapping.reshape(-1)
    theta = candidates[keep]
    rows = mapping[:-1].astype("<u4")
    best_row = int(mapping[-1])

    model = problem.model
    two_halo = TwoHalo(radius, model.correlation, model.mean_density)
    curves = np.empty((3 if problem.reduced_shear_order else 2, len(radius), len(theta)), dtype="<f8")
    batch = 256
    for first in range(0, len(theta), batch):
        last = min(len(theta), first + batch)
        prediction = problem.prediction(theta[first:last], radius, two_halo)
        curves[0, :, first:last] = prediction["one"].T
        curves[1, :, first:last] = prediction["two"].T
        if problem.reduced_shear_order:
            curves[2, :, first:last] = prediction["correction"].T
    if not np.all(np.isfinite(curves)):
        raise ValueError("Non-finite ESD profile in the retained posterior")
    return CurveArchive(len(radius), extra_radii, indices, rows, best_row, curves)


def curve_terms(curves, observed_radii, stellar_mass):
    radius = curves.radius(observed_radii)
    one, two = curves.components[:2]
    stellar = stellar_profile(radius, stellar_mass)[:, None]
    total = (stellar+one)+two
    if len(curves.components) == 3:
        total = total+curves.components[2]
    return radius, stellar, one, two, total


def restore_draws(curves, observed_radii, stellar_mass):
    """Restore the original (draw, radius, component) curves and global best curve."""
    radius, stellar, one, two, total = curve_terms(curves, observed_radii, stellar_mass)
    terms = (np.broadcast_to(stellar, one.shape), one, two, total)
    draws = np.stack(tuple(term[:, curves.rows].T for term in terms), axis=-1)
    best = np.stack(tuple(term[:, curves.best_row] for term in terms), axis=-1)
    return radius, draws, best


def plot_profiles(curves, observed_radii, stellar_mass):
    """Prepare all best-fit curves and the posterior bands for their sum."""
    radius, stellar, one, two, total = curve_terms(curves, observed_radii, stellar_mass)
    row = curves.best_row
    terms = [stellar[:, 0], one[:, row], two[:, row]]
    if len(curves.components) == 3:
        terms.append(curves.components[2, :, row])
    best = np.column_stack((*terms, total[:, row]))
    quantiles = np.percentile(total[:, curves.rows], PERCENTILES, axis=1)
    return Profiles(radius, best, quantiles[:, :, None])


def split_one_halo(profiles, parameters, omega_m):
    """Split the best one-halo curve into its weighted centered and off-center terms."""
    log_mass, concentration, f_cen = np.atleast_2d(parameters).T[:3, :, None]
    mass = 10.0**log_mass
    r180 = halo_radius(mass, RHO_CRITICAL * omega_m)
    scale_radius, normalization = nfw_scales(mass, concentration, r180)
    centered = (normalization * (f_cen * nfw_esd(profiles.radius/scale_radius)))[0]
    stellar, one, *rest = profiles.best.T
    best = np.column_stack((stellar, centered, one-centered, *rest))
    return Profiles(profiles.radius, best, profiles.quantiles)
