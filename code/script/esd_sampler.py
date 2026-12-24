"""Independent pilot and production ensembles for the five-coordinate ESD fit."""

import emcee
import numpy as np
from scipy.special import expit, logit, ndtri
from scipy.stats import rankdata


PILOT = {"stretch": .70, "de": .25, "uniform": .05}
PRODUCTION = {"stretch": .18, "de": .22, "independence": .60}
MAX_PILOT = 4096
UNIFORM_FRACTION = .05


# ==========================================
# Class: FrozenProposal
# Method: Approximate the pilot density by a fixed mixture in logit coordinates plus uniform support.
# ==========================================
class FrozenProposal:
    # ==========================================
    # Function: __init__
    # Method: Split pilot draws by median along their widest logit directions and fit local Gaussians.
    # ==========================================
    def __init__(self, pilot, lower, upper, rng):
        self.lower, self.width = lower, upper-lower
        draws = pilot.reshape(-1, len(lower))
        if len(draws) > 12288:
            draws = draws[rng.choice(len(draws), 12288, replace=False)]
        # Regularization here affects the proposal only. No posterior sample is clipped.
        groups = [logit(np.clip((draws-lower)/self.width, 1.e-12, 1-1.e-12))]
        while len(groups) < 8 and min(map(len, groups)) >= 128:
            children = []
            for group in groups:
                axis = np.argmax(group.var(axis=0))
                order = np.argsort(group[:, axis])
                children.extend(np.array_split(group[order], 2))
            groups = children
        self.mean = np.array([group.mean(axis=0) for group in groups])
        cov = np.array([np.cov(group.T) for group in groups])
        self.factor = np.linalg.cholesky(1.2*cov + 1.e-6*np.eye(len(lower)))
        self.inverse = np.linalg.inv(self.factor)
        self.log_scale = (np.log((1-UNIFORM_FRACTION)/len(groups)) - .5*len(lower)*np.log(2*np.pi)
                          - np.log(np.diagonal(self.factor, axis1=1, axis2=2)).sum(axis=1))

    # ==========================================
    # Function: log_density
    # Method: Include the logit Jacobian and the uniform component in the independence MH ratio.
    # ==========================================
    def log_density(self, theta):
        u = (theta-self.lower)/self.width
        valid = np.all((u > 0) & (u < 1), axis=1)
        result = np.full(len(u), np.log(UNIFORM_FRACTION))
        unit = u[valid]
        delta = logit(unit)[None, :, :] - self.mean[:, None, :]
        whitened = delta @ self.inverse.transpose(0, 2, 1)
        terms = self.log_scale[:, None] - .5*np.sum(whitened**2, axis=2)
        jacobian = -np.sum(np.log(unit)+np.log1p(-unit), axis=1)
        result[valid] = np.logaddexp(result[valid], np.logaddexp.reduce(terms, axis=0)+jacobian)
        return result - np.log(self.width).sum()

    # ==========================================
    # Function: propose
    # Method: Draw independently of the current state and use the complete reverse-to-forward ratio.
    # ==========================================
    def propose(self, current, random):
        index = random.randint(len(self.mean), size=len(current))
        noise = random.normal(size=current.shape)
        unit = expit(self.mean[index] + np.einsum("nij,nj->ni", self.factor[index], noise))
        uniform = random.random(len(current)) < UNIFORM_FRACTION
        unit[uniform] = random.random((uniform.sum(), current.shape[1]))
        proposed = self.lower + self.width*unit
        return proposed, self.log_density(current)-self.log_density(proposed)


# ==========================================
# Function: run_ensemble
# Method: Initialize from finite prior positions and use a separate reproducible emcee stream per run.
# ==========================================
def run_ensemble(problem, walkers, steps, rng, moves, label):
    ndim = len(problem.lower)
    initial = np.empty((walkers, ndim))
    pending = np.arange(walkers)
    for _ in range(1000):
        initial[pending] = rng.uniform(problem.lower, problem.upper, size=(len(pending), ndim))
        pending = pending[~np.isfinite(problem.log_probability(initial[pending]))]
        if not len(pending):
            break
    if len(pending):
        raise ValueError("Cannot initialize MCMC inside the configured priors and weak domain")
    sampler = emcee.EnsembleSampler(walkers, ndim, problem.log_probability, moves=moves, vectorize=True)
    sampler.random_state = np.random.RandomState(rng.integers(2**32)).get_state()
    for i, _ in enumerate(sampler.sample(initial, iterations=steps, progress=False), 1):
        if i % 1000 == 0 or i == steps:
            print(f"{label} {i}/{steps}", flush=True)
    return sampler


# ==========================================
# Function: sample_ensemble
# Method: Discard a pilot, freeze its independent proposal, and restart a fresh production ensemble.
# ==========================================
def sample_ensemble(problem, walkers, steps, burn, seed, ensemble):
    rng = np.random.default_rng(np.random.SeedSequence([seed, ensemble]))
    ndim = len(problem.lower)

    # ==========================================
    # Function: uniform
    # Method: Draw a symmetric independence jump inside the open parameter bounds.
    # ==========================================
    def uniform(current, random):
        return random.uniform(problem.lower, problem.upper, size=current.shape), np.zeros(len(current))

    moves = [(emcee.moves.StretchMove(), PILOT["stretch"]), (emcee.moves.DEMove(), PILOT["de"]),
             (emcee.moves.MHMove(uniform, ndim), PILOT["uniform"])]
    pilot_steps = min(MAX_PILOT, steps)
    pilot = run_ensemble(problem, walkers, pilot_steps, rng, moves, f"Ensemble {ensemble+1} pilot")
    proposal = FrozenProposal(pilot.get_chain(discard=pilot_steps//2), problem.lower, problem.upper, rng)
    del pilot
    moves = [(emcee.moves.StretchMove(), PRODUCTION["stretch"]), (emcee.moves.DEMove(), PRODUCTION["de"]),
             (emcee.moves.MHMove(proposal.propose, ndim), PRODUCTION["independence"])]
    sampler = run_ensemble(problem, walkers, steps, rng, moves, f"Ensemble {ensemble+1} production")
    chain = sampler.get_chain(discard=burn)
    logp = sampler.get_log_prob(discard=burn)
    if not np.all(np.isfinite(logp)):
        raise ValueError("Non-finite MCMC log posterior in retained chain")
    with np.errstate(invalid="ignore", divide="ignore"):
        tau = (emcee.autocorr.integrated_time(chain, tol=0) if chain.shape[0] >= 8
               else np.full(ndim, np.nan))
    stats = np.r_[np.mean(sampler.acceptance_fraction), tau]
    packed = np.concatenate((chain, logp[:, :, None]), axis=2)
    return packed.astype(np.float64, copy=False).tobytes(), stats.astype(np.float64).tobytes()


# ==========================================
# Function: split_stats
# Method: Compute rank-normalized split R-hat and an initial positive, monotone sequence ESS.
# ==========================================
def split_stats(trace):
    n = trace.shape[1]//2
    split = np.concatenate((trace[:, :n], trace[:, -n:]))
    z = ndtri((rankdata(split).reshape(split.shape)-.375)/(split.size+.25))
    within = z.var(axis=1, ddof=1).mean()
    if not within > 0:
        return None, None
    variance = (1-1/n)*within + z.mean(axis=1).var(ddof=1)
    centered = z-z.mean(axis=1, keepdims=True)
    fft = np.fft.rfft(centered, n=2*n)
    acov = np.fft.irfft(np.abs(fft)**2, n=2*n)[:, :n].mean(axis=0)/n
    rho = 1-(within-acov)/variance
    rho[0] = 1.
    pairs = rho[:2*(n//2)].reshape(-1, 2).sum(axis=1)
    monotone = np.minimum.accumulate(pairs)
    tau = max(1., 2*monotone[monotone > 0].sum()-1.)
    return float(np.sqrt(variance/within)), float(z.size/tau)


# ==========================================
# Function: ensemble_diagnostics
# Method: Compare independent ensembles through walker means and both tail occupancies per step.
# ==========================================
def ensemble_diagnostics(chain, stats, parameters, burn):
    ensembles, steps, walkers, _ = chain.shape
    check = dict(pilot_steps=min(MAX_PILOT, steps+burn), pilot_moves=PILOT, production_moves=PRODUCTION,
                 uniform_fraction=UNIFORM_FRACTION, ensembles=ensembles, walkers=walkers,
                 retained_steps=steps, acceptance=stats[:, 0].tolist(), max_rhat=None, min_ess=None,
                 traces={}, status="insufficient", warnings=[])
    if ensembles < 2 or steps < 8:
        check["warnings"].append("Need at least two independent ensembles and eight retained steps")
        return check
    rhats, sizes = [], []
    for column, name in enumerate((*parameters, "log_posterior")):
        draws = chain[..., column]
        average = draws.mean(axis=2)
        lo, hi = np.quantile(draws, [.05, .95])
        rhat, bulk = split_stats(average)
        folded, _ = split_stats(np.abs(average-np.median(average)))
        left_rhat, left = split_stats((draws <= lo).mean(axis=2))
        right_rhat, right = split_stats((draws >= hi).mean(axis=2))
        check["traces"][name] = dict(rhat=rhat, folded_rhat=folded, ess=bulk,
                                     lower_rhat=left_rhat, upper_rhat=right_rhat,
                                     lower_ess=left, upper_ess=right,
                                     ensemble_means=average.mean(axis=1).tolist())
        values = [rhat, folded, left_rhat, right_rhat]
        if None in values:
            check["warnings"].append(f"{name} has a constant split trace")
        rhats.extend(v for v in values if v is not None)
        sizes.extend(v for v in (bulk, left, right) if v is not None)
    if rhats:
        check["max_rhat"] = max(rhats)
        if max(rhats) > 1.01:
            check["warnings"].append("Split R-hat exceeds 1.01")
    if sizes:
        check["min_ess"] = min(sizes)
        if min(sizes) < 1000:
            check["warnings"].append("ESS across ensemble steps below 1000")
    tau = stats[:, 1:]
    if not np.all(np.isfinite(tau) & (tau > 0) & (50*tau <= steps)):
        check["warnings"].append("Autocorrelation time unavailable or retained length below 50 tau")
    check["status"] = "review" if check["warnings"] else "ok"
    return check
