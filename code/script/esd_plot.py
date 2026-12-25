"""Plotting utilities for the fitted ESD and optional table comparison."""

from contextlib import ExitStack
import fcntl
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


# ==========================================
# Function: display_radius
# Method: Center a bounded group spread in log10(R), without changing data.
# ==========================================
def display_radius(radius, index, count, spread):
    offset = 0.0 if count == 1 else spread * (index / (count - 1) - 0.5)
    return np.asarray(radius) * 10.0 ** offset


# ==========================================
# Function: configure_ratio_axis
# Method: Compress deviations with asinh and place ticks in original units.
# ==========================================
def configure_ratio_axis(ax, width, limits):
    # ==========================================
    # Function: forward
    # Method: Smooth linear central region and logarithmic outer compression.
    # ==========================================
    def forward(values):
        return np.arcsinh((np.asarray(values) - 1.0) / width)

    # ==========================================
    # Function: inverse
    # Method: Recover the original ratio values for Matplotlib transforms.
    # ==========================================
    def inverse(values):
        with np.errstate(over="ignore", invalid="ignore"):
            return 1.0 + width * np.sinh(values)

    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

    ax.set_yscale("function", functions=(forward, inverse))
    if limits is not None:
        ax.set_ylim(*limits)
    low, high = ax.get_ylim()
    transformed_low, transformed_high = forward([low, high])
    min_spacing = (transformed_high - transformed_low) / 12.0
    extent = max(abs(low - 1.0), abs(high - 1.0))
    # Prefer ratio=1, then nearby rounded offsets, followed by coarser decades.
    offsets = [0.0]
    if extent > 0:
        first = int(np.floor(np.log10(width))) - 2
        last = int(np.ceil(np.log10(extent))) + 1
        offsets.extend(
            mantissa * 10.0 ** exponent
            for exponent in range(first, last + 1)
            for mantissa in (1.0, 2.0, 5.0)
        )
    ticks, positions = [], []
    for offset in offsets:
        candidates = (1.0,) if offset == 0 else (1.0 - offset, 1.0 + offset)
        for value in candidates:
            if not low <= value <= high:
                continue
            position = float(forward(value))
            if all(abs(position - old) >= min_spacing for old in positions):
                ticks.append(value)
                positions.append(position)
    if len(ticks) < 2:
        # Narrow manual limits may contain no rounded candidates.
        ticks = inverse(np.linspace(transformed_low, transformed_high, 5))
    ax.yaxis.set_major_locator(FixedLocator(sorted(ticks)))
    ax.yaxis.set_minor_locator(NullLocator())

    # ==========================================
# Function: save_figure
# Method: Commit a complete PNG in the destination directory and release figure state.
# ==========================================
def save_figure(fig, output, dpi):
    from matplotlib import pyplot as plt

    path = Path(output)
    temp = path.with_name(path.name + f".tmp.{os.getpid()}")
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        fig.tight_layout()
        fig.savefig(temp, format="png", dpi=dpi)
        os.replace(temp, path)
    finally:
        plt.close(fig)
        temp.unlink(missing_ok=True)


# ==========================================
# Function: render_fit
# Method: Draw the best-fit components and total posterior bands against the measured ESD.
# ==========================================
def render_fit(radius, measured, covariance, profiles, chi2, dof, path, title):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    r = profiles.radius
    best = profiles.best[:, -1]
    p025, p16, _, p84, p975 = profiles.quantiles[:, :, -1]
    fig, ax = plt.subplots(figsize=(7.4, 5.1))
    ax.set(xscale="log", yscale="log", ylim=(1e-1, 1e3),
           xlabel=r"$R\ [h^{-1}\,\mathrm{Mpc}]$", ylabel=r"$\Delta\Sigma\ [h\,M_\odot/\mathrm{pc}^2]$",
           title=title)
    ax.fill_between(r, p025, p975, color="#c9ddf1", label="95% posterior")
    ax.fill_between(r, p16, p84, color="#83b0dc", label="68% posterior")
    corrected = profiles.best.shape[1] == 6
    ax.plot(r, best, color="#123b65", linewidth=2,
            label="Reduced-shear best fit" if corrected else "Total best fit")
    component_styles = (
        ("Stellar", "#b6542b", ":"),
        ("Centered one-halo", "#247a69", "--"),
        ("Off-center one-halo", "#b14f61", (0, (5, 2, 1, 2, 1, 2))),
        ("Two-halo", "#80478a", "-."),
        ("Reduced-shear correction", "#8a7421", (0, (2, 2))),
    )
    for values, (label, color, linestyle) in zip(profiles.best.T[:-1], component_styles):
        ax.plot(r, values, label=label, color=color, linestyle=linestyle, linewidth=1.4)
    ax.errorbar(radius, measured, yerr=np.sqrt(np.diag(covariance)),
                color="#252525", fmt="o", ms=4, capsize=2, zorder=3, label="Measured ESD")
    ax.text(0.08, 0.06, rf"$\chi^2_{{\rm data,MAP}}/\nu_{{\rm nom}}={chi2:.2f}/{dof}$", transform=ax.transAxes)
    ax.legend(frameon=False, ncol=2, fontsize=9)
    save_figure(fig, path, 220)


def render_fd_test(path, points, calibration, limit, statistics):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.8))
    fig.suptitle("Field-distortion self-calibration")
    field = np.array([-limit, limit])
    for component, (ax, rows, (m, c)) in enumerate(zip(axes, points, calibration), 1):
        gf, shear, sigma = np.asarray(rows).reshape(-1, 3).T
        ax.plot(field, field, color="0.55", linestyle="--", linewidth=1.1, label=r"$\hat g = g_f$")
        sm, sc, chi2, dof = statistics[component-1]
        ax.plot(field, (1 + m)*field + c, color="#247a69", linewidth=1.5, label="Fit")
        summary = (rf"$m={m:.4g}\pm{sm:.2g}$" + "    "
                   + rf"$c=({1e4*c:.3g}\pm{1e4*sc:.2g})\times10^{{-4}}$" + "\n"
                   + rf"$\chi^2={chi2:.2f}$    dof = {dof}    valid bins = {dof+2}")
        ax.errorbar(gf, shear, yerr=sigma, fmt="o", color="#123b65", ms=3.5, capsize=2,
                    zorder=3, label="FD bins")
        ax.set(xlabel=rf"Field distortion $g_{{f,{component}}}$", title=rf"Component $g_{component}$")
        ax.set_xlabel(ax.get_xlabel()+"\n"+summary, fontsize=10)
        ax.ticklabel_format(style="sci", scilimits=(-2, 2), useMathText=True)
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel(r"Measured shear $\hat g$")
    lower = min(ax.get_ylim()[0] for ax in axes)
    upper = max(ax.get_ylim()[1] for ax in axes)
    for ax in axes:
        ax.set_ylim(lower, upper)
    save_figure(fig, path, 220)


def posterior_percentiles(samples, weights):
    order = np.argsort(samples)
    cumulative = np.cumsum(weights[order], dtype=np.int64)
    positions = (cumulative[-1] - 1) * np.array([.16, .5, .84])
    low = samples[order[np.searchsorted(cumulative, np.floor(positions), side="right")]]
    high = samples[order[np.searchsorted(cumulative, np.ceil(positions), side="right")]]
    fraction = positions - np.floor(positions)
    return np.where(fraction < .5, low + (high - low)*fraction,
                    high - (high - low)*(1 - fraction))


# ==========================================
# Function: render_posterior
# Method: Label the marginal and joint distributions with the archived offset coordinate.
# ==========================================
def render_posterior(samples, weights, path, rsig_prior="r180m"):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    offset = r"$R_{\rm sig}/r_s$" if rsig_prior == "rs" else r"$R_{\rm sig}/r_{180m}$"
    labels = (r"$\log_{10} M_{180m}$", r"$c$", r"$f_{\rm cen}$", offset, r"$b_h$")
    size = len(labels)
    edges = [np.histogram_bin_edges(values, bins=36) for values in samples]
    fig, axes = plt.subplots(size, size, figsize=(10.5, 10))
    for i, label in enumerate(labels):
        for j in range(size):
            ax = axes[i, j]
            if j > i:
                ax.set_axis_off()
                continue
            if i == j:
                counts, _ = np.histogram(samples[i], bins=edges[i], weights=weights)
                ax.stairs(counts / counts.sum(), edges[i], fill=True, color="#83b0dc")
                low, median, high = posterior_percentiles(samples[i], weights)
                for location, style in ((low, "--"), (median, "-"), (high, "--")):
                    ax.axvline(location, color="#123b65", linestyle=style, linewidth=1)
                ax.set_title(f"{label}  {median:.4g} [{low:.4g}, {high:.4g}]", fontsize=9)
                ax.set_yticks([])
            else:
                density, _, _ = np.histogram2d(samples[j], samples[i], bins=(edges[j], edges[i]), weights=weights)
                ax.pcolormesh(edges[j], edges[i], density.T, cmap="Blues", shading="auto")
                if j == 0:
                    ax.set_ylabel(label)
                else:
                    ax.tick_params(labelleft=False)
            if i == size - 1:
                ax.set_xlabel(labels[j])
                ax.tick_params(axis="x", labelrotation=35)
            else:
                ax.tick_params(labelbottom=False)
    save_figure(fig, path, 180)


# ==========================================
# Function: open_saved_fit
# Method: Read the archive and recover the settings that affect bin selection.
# ==========================================
def open_saved_fit(archive):
    from esd_archive import load_fit

    if not Path(archive).is_dir():
        raise FileNotFoundError(f"No completed fit archive at {archive}")
    fit = load_fit(archive)
    chain, _ = fit
    max_failed = chain.metadata.get("jackknife_max_failed", 0)
    selection = chain.metadata.get("radius_selection", {})
    boost = chain.metadata.get("systematics", {}).get("boost_mode", "off")
    if boost not in ("off", "diagnostic", "count", "external"):
        raise ValueError(f"Unknown archived boost mode: {boost}")
    return (fit, chain.measurement_path, chain.measurement_id, chain.jackknife_weight, max_failed,
            chain.metadata.get("separate", False), selection.get("requested_min"), selection.get("requested_max"),
            boost == "count")


# ==========================================
# Function: publish_saved_fit
# Method: Export the fitted model with the original measurement errors and fit metadata.
# ==========================================
def publish_saved_fit(saved, paths, radii, measured, covariance, context, table):
    from esd_archive import lock_directory
    from esd_profiles import PhotozProjection, plot_profiles, split_one_halo

    radii = np.asarray(radii)
    measured = np.asarray(measured)
    covariance = np.asarray(covariance).reshape((len(radii), len(radii)))
    chain, draws = saved
    from esd_systematics import selected_radii
    selection = selected_radii(context["audit"])
    archived = chain.metadata.get("radius_selection")
    if archived is not None and archived["bins"] != selection["bins"]:
        raise ValueError("Reconstructed radial selection disagrees with the archived fit")
    _, best = chain.best_sample()
    stats = chain.metadata.get("fit_statistics", {})
    chi2, dof = stats.get("chi2_map", -2 * best[-1]), len(radii) - 5
    settings = chain.metadata.get("systematics", {})
    boost = settings.get("boost_mode", "off")
    profiles = plot_profiles(draws, radii, context["stellar_mass"])
    projection = (PhotozProjection(radii, draws.photoz, profiles.radius)
                  if draws.photoz is not None else None)
    profiles = split_one_halo(profiles, best, context["omega_m"], projection)
    title = context["title"] or chain.title or f'{context["center"].upper()}-centered group lensing'

    destinations = {name: Path(path) for name, path in paths.items()}
    with ExitStack() as cleanup:
        staged = {}
        for name, path in destinations.items():
            if path.is_dir():
                raise IsADirectoryError(path)
            path.parent.mkdir(parents=True, exist_ok=True)
            directory = cleanup.enter_context(TemporaryDirectory(dir=path.parent, prefix=f".{path.name}."))
            staged[name] = Path(directory) / path.name
        rs = chain.metadata["reduced_shear"]
        annotation = (f"# fit_reduced_shear_order={rs['order']} "
                      f"max_kappa={rs.get('max_kappa', 'none')} "
                      f"max_tail={rs.get('max_tail', 'none')}\n")
        annotation += (f"# fit_radius_min={selection['requested_min']} fit_radius_max={selection['requested_max']} "
                       f"actual_min={selection['actual_min']:.17g} actual_max={selection['actual_max']:.17g} "
                       f"unit=comoving_Mpc_over_h bins={','.join(map(str, selection['bins']))}\n")
        if projection is not None:
            unchanged = "false" if boost == "count" else "true"
            annotation += f"# fit_photoz=rake-qbeta-v1 model_projection=true raw_ESD_unchanged={unchanged}\n"
        hartlap = chain.metadata.get("hartlap", {})
        annotation += (f"# fit_hartlap={str(hartlap.get('enabled', False)).lower()} "
                       f"factor={hartlap.get('factor', 1.0):.17g} "
                       f"regions_used={hartlap.get('regions_used', 'none')} "
                       f"n_bins={hartlap.get('n_bins', len(radii))} "
                       f"pair_min_neff={hartlap.get('pair_min_neff') or 'none'}\n")
        failed_summary = context.get("jackknife_failed_summary") or "none"
        annotation += (f"# jackknife_max_failed={chain.metadata.get('jackknife_max_failed', 0)} "
                       f"tolerated_bins={failed_summary}\n")
        if settings:
            signal = "count_corrected" if boost == "count" else "observed"
            annotation += (f"# hartlap_count={hartlap.get('count', 'regions')} "
                           f"random_mode={context['audit']['random_mode']} "
                           f"random_covariance={context['audit']['random_covariance']} "
                           f"halofit={settings.get('halofit_version', 'original')} "
                           f"boost={boost} table_signal={signal}\n")
        if "rsig_prior" in settings:
            annotation += (f"# offset_truncated={str(settings['offset_truncated']).lower()} "
                           f"offset_cutoff_sigma={settings['offset_cutoff_sigma']:.17g} "
                           f"rsig_prior={settings['rsig_prior']}\n")
            for name, lo, hi in zip(chain.parameters, settings["prior_min"], settings["prior_max"]):
                annotation += f"# fit_bound {name} {lo:.17g} {hi:.17g}\n"
        if "sampler" in chain.metadata:
            sampler = chain.metadata["sampler"]
            annotation += (f"# ensemble_check={sampler['status']} max_rhat={sampler['max_rhat']} "
                           f"min_ess={sampler['min_ess']}\n")
        if "minima" in hartlap:
            n, active, kish = hartlap["minima"]
            annotation += f"# minimum_regions={n:g} minimum_active={active:g} minimum_kish={kish:.17g}\n"
        if stats:
            annotation += (f"# data_chi2_at_MAP={chi2:.17g} nominal_dof={dof} "
                           f"min_data_chi2={stats['min_data_chi2']:.17g} "
                           f"loglike_MAP={stats['loglike_map']:.17g} logprior_MAP={stats['logprior_map']:.17g} "
                           f"logpost_MAP={stats['logpost_map']:.17g}\n")
        if settings.get("cross_null_test") or boost != "off":
            from esd_systematics import write_diagnostics
            rows = write_diagnostics(paths["table"], context["snapshot"], context["audit"], covariance,
                                     settings, paths.values())
            if boost == "external":
                fit = rows[:, 10].astype(bool)
                measured = rows[fit, -2]
                covariance = np.diag(rows[fit, -1]**2)
            if boost in ("count", "external"):
                title += " (boost corrected)"
        staged["table"].write_bytes(table+annotation.encode("utf-8"))
        render_fit(radii, measured, covariance, profiles, chi2, dof, staged["esd"], title)
        render_posterior(chain.states[:5], chain.weights, staged["posterior"], settings.get("rsig_prior", "r180m"))
        if "fd" in staged:
            render_fd_test(staged["fd"], **context["fd"])
        with lock_directory(destinations["table"].parent, fcntl.LOCK_EX):
            for name, path in destinations.items():
                os.replace(staged[name], path)
