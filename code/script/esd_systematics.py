"""Calibrated model options and snapshot diagnostics shared by fit, diagnose and pull."""

from hashlib import sha256
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


def read_table(text, kind):
    table = json.loads(text)
    if (not isinstance(table, dict) or table.get("kind") != kind or
            not isinstance(table.get("version"), (str, int)) or not table["version"]):
        raise ValueError(f"Expected a versioned {kind} calibration")
    return table, {"sha256": sha256(text.encode()).hexdigest(), "version": table["version"]}


class HaloPrior:
    """A normalized truncated lognormal in linear c180m or b_h, conditional on logM,z."""

    # ==========================================
    # Function: __init__
    # Method: Normalize an explicitly requested legacy calibration inside the configured bounds.
    # ==========================================
    def __init__(self, text, kind, redshift, omega_m, h, lower=(12., 1., 0., 0., .3),
                 upper=(16., 20., 1., 1., 10.)):
        table, self.info = read_table(text, kind)
        if (table.get("mass") != "M180m" or table.get("unit") != "Msun/h"
                or not np.allclose([table["omega_m"], table["h"]], [omega_m, h], rtol=1e-7, atol=0)):
            raise ValueError("Prior must use M180m in Msun/h and match omega_m and h")
        z = np.asarray(table["z"], float)
        mass = np.asarray(table["log10_mass"], float)
        for grid in (z, mass):
            if grid.ndim != 1 or len(grid) < 2 or not np.isfinite(grid).all() or np.any(np.diff(grid) <= 0):
                raise ValueError("Expected strictly increasing finite prior grids")
        if not z[0] <= redshift <= z[-1] or mass[0] > lower[0] or mass[-1] < upper[0]:
            raise ValueError("Prior table must cover the lens redshift and full log mass range selected for the fit")
        self.mass = mass
        self.info.update(mass="M180m", unit="Msun/h", z=redshift, omega_m=omega_m, h=h)
        for column in ("median", "sigma_ln"):
            a = np.asarray(table[column], float)
            if a.shape != (len(z), len(mass)) or not np.isfinite(a).all() or np.any(a <= 0):
                raise ValueError(f"Invalid [z, mass] prior grid for {column}")
            if column == "median":
                a = np.log(a)
            values = np.array([np.interp(redshift, z, v) for v in a.T])
            setattr(self, column, values)
        self.info.update(log10_mass=mass.tolist(), ln_median=self.median.tolist(),
                         sigma_ln=self.sigma_ln.tolist())
        self.index = 1 if kind == "concentration" else 4
        self.lo, self.hi = lower[self.index], upper[self.index]
        if self.lo <= 0:
            raise ValueError("Calibrated lognormal priors require positive lower bounds")
        if np.any((self.median < np.log(self.lo)) | (self.median > np.log(self.hi))):
            raise ValueError("Prior median outside the hard parameter bounds")

    def __call__(self, theta):
        from scipy.special import ndtr

        mu = np.interp(theta[:, 0], self.mass, self.median)
        width = np.interp(theta[:, 0], self.mass, self.sigma_ln)
        x = np.log(theta[:, self.index])
        norm = ndtr((np.log(self.hi)-mu)/width) - ndtr((np.log(self.lo)-mu)/width)
        return -.5*((x-mu)/width)**2 - x - np.log(width*norm*np.sqrt(2*np.pi))


def boost_calibration(text, measurement_id, bins):
    """Accept only an independent calibration of the random-subtracted estimator."""
    table, info = read_table(text, "pdf_sym_dilution")
    if (table.get("measurement_id") != f"{measurement_id:016x}" or table.get("bins") != list(bins)
            or table.get("independent") is not True):
        raise ValueError("Boost requires independent calibration for this measurement ID and exact fitted bins")
    a = np.asarray(table["response"], float)
    c = np.asarray(table["covariance"], float)
    n = len(bins)
    if (not n or a.shape != (n,) or not np.isfinite(a).all() or np.any((a <= 0) | (a > 1))
            or c.shape != (n, n) or not np.isfinite(c).all() or not np.allclose(c, c.T, rtol=1e-12, atol=1e-15)
            or np.any(np.diag(c) < 0) or np.linalg.eigvalsh(c)[0] < -1e-12):
        raise ValueError("Invalid boost response or covariance")
    info.update(response=a.tolist(), covariance=c.tolist(), bins=list(bins), independent=True,
                measurement_id=table["measurement_id"])
    return a, c, info


# Keep this order aligned with from_measurement in esd_fit_input.cpp.
AUDIT_FIELDS = "r_low r_high r_eff pairs random_pairs esd sigma cross cross_sigma B_count fitted".split()
for component in ("t", "x"):
    AUDIT_FIELDS.extend(component+"_"+name for name in
                        "regions active kish real_active real_kish random_active random_kish shared".split())
COUNT_MODES = ("regions", "active", "kish")


def hartlap_summary(rows, use, component, mode):
    if not np.any(use):
        return {}
    counts = {}
    for name in COUNT_MODES:
        v = rows[use, AUDIT_FIELDS.index(component+"_"+name)]
        n = float(np.min(v))
        pos = int(np.flatnonzero(use)[np.argmin(v)])
        counts[name] = dict(n=n, bin=pos+1,
                            factor=(n-len(v)-2)/(n-1) if n > len(v)+2 else None)
        if name != "regions":
            lens = rows[pos, AUDIT_FIELDS.index(component+"_real_"+name)]
            random = rows[pos, AUDIT_FIELDS.index(component+"_random_"+name)]
            counts[name]["catalog"] = "random" if n < lens else "both" if lens == random else "real"
    return dict(mode=mode, counts=counts, bins=(np.flatnonzero(use)+1).tolist())


def cross_null(rows, cov, mask, mode, scale):
    from scipy.special import gammaincc

    use = mask & np.isfinite(rows[:, 7]) & np.isfinite(rows[:, 8]) & (rows[:, 8] > 0)
    out = hartlap_summary(rows, use, "x", mode)
    if not out:
        return {"status": "no valid cross bins"}
    y = rows[use, 7]
    mat = cov[np.ix_(use, use)]
    if not np.isfinite(mat).all():
        return dict(out, status="nonfinite covariance")
    corr = mat / np.outer(rows[use, 8], rows[use, 8])
    rank = int(np.linalg.matrix_rank(corr))
    if rank < len(y):
        return dict(out, status="singular covariance", rank=rank)
    try:
        r = np.linalg.solve(np.linalg.cholesky(mat), y)
    except np.linalg.LinAlgError:
        return dict(out, status="non-positive-definite covariance", rank=rank)
    q = float(r@r)
    out.update(status="ok", rank=rank, condition=float(np.linalg.cond(corr)), chi2=q, dof=len(y),
               nominal_pte=float(gammaincc(len(y)/2, q/2)))
    alpha = out["counts"][mode]["factor"]
    if scale and alpha is not None:
        out.update(scaled_chi2=q*alpha, scaled_nominal_pte=float(gammaincc(len(y)/2, q*alpha/2)))
    return out


def selected_radii(audit):
    rows = np.frombuffer(audit["rows"], float).reshape(-1, len(AUDIT_FIELDS))
    indices = np.flatnonzero(rows[:, AUDIT_FIELDS.index("fitted")])
    return dict(audit["radius_selection"], bins=(indices+1).tolist(),
                actual_min=float(rows[indices[0], 0]) if len(indices) else None,
                actual_max=float(rows[indices[-1], 1]) if len(indices) else None)


def diagnostics(audit, covariance, settings):
    rows = np.frombuffer(audit["rows"], float).reshape(-1, len(AUDIT_FIELDS)).copy()
    n = len(rows)
    cross = np.frombuffer(audit["cross"], float).reshape(n, n)
    fit = rows[:, 10].astype(bool)
    ct = np.asarray(covariance).reshape(fit.sum(), fit.sum())
    mode = settings["hartlap_count"]
    meta = {key: audit[key] for key in ("weight", "random_covariance", "random_mode", "max_failed",
                                         "pixel_scale", "selfcal_weight", "nz", "regions")}
    meta.update(radius_selection=selected_radii(audit), measurement_id=f"{audit['measurement_id']:016x}", boost_mode=settings["boost_mode"],
                hartlap=hartlap_summary(rows, fit, "t", mode), hartlap_enabled=settings["hartlap_enabled"])
    if fit.any():
        corr = ct / np.outer(rows[fit, 6], rows[fit, 6])
        cond = np.linalg.cond(corr)
        meta["tangential_rank"] = int(np.linalg.matrix_rank(corr))
        meta["tangential_correlation_condition"] = float(cond) if np.isfinite(cond) else None
    arrays = dict(tangential_covariance=ct, tangential_bins=np.flatnonzero(fit)+1,
                  cross_covariance=cross, cross_bins=np.arange(1,n+1))
    k = audit["regions"]
    removed = np.frombuffer(audit["removed"], float).reshape(n, -1).astype(np.int64)
    status = np.frombuffer(audit["status"], float).reshape(n, -1).astype(np.uint8)
    arrays["real_removed"] = removed[:, :k]
    arrays["real_status"] = status[:, :2*(k+1)].reshape(n, 2, k+1)
    if audit["random_mode"] != "none":
        arrays["random_removed"] = removed[:, k:]
        arrays["random_status"] = status[:, 2*(k+1):].reshape(n, 2, -1)
    if audit["parents"]:
        arrays["parent_counts"] = np.frombuffer(audit["parents"], float).reshape(2,k).astype(np.int64)
    meta["pdf_status_codes"] = ["valid", "too_few", "unbracketed", "invalid_curve"]
    meta["radius_unit"] = "comoving Mpc/h"
    meta["esd_unit"] = "comoving h Msun/pc^2"
    if settings["cross_null_test"]:
        for key, mask in (("cross_null", np.ones(n, bool)), ("cross_common", fit)):
            meta[key] = cross_null(rows, cross, mask, mode, settings["hartlap_enabled"])
        print("Cross null:", meta["cross_null"], flush=True)
    extra = np.full((n, 4), np.nan)
    if settings["boost_mode"] == "off":
        rows[:, 9] = np.nan
    else:
        if not audit["nz"]:
            raise ValueError("No parent normalization for boost diagnostics")
        nz = np.asarray(audit["nz"][2:]).reshape(2, 10)
        meta["nz_total_variation"] = float(np.abs(np.diff(nz/nz.sum(axis=1, keepdims=True),axis=0)).sum()/2)
        # Nonlinear count ratios use common equal-area-index deletions, never the signal's pair odds.
        if audit["boost"]:
            b = np.frombuffer(audit["boost"], float).reshape(n,-1)
            d = np.frombuffer(audit["signal"], float).reshape(n,-1)
            k = b.shape[1]
            ub, ud = ((a-a.mean(axis=1,keepdims=True))*np.sqrt((k-1)/k) for a in (b,d))
            arrays.update(count_replicas=b, signal_replicas=d, count_covariance=ub@ub.T,
                          count_signal_covariance=ub@ud.T, equal_signal_covariance=ud@ud.T)
            extra[:,0] = np.linalg.norm(ub,axis=1)
            meta["count_errors"] = "equal matched region deletions"
        elif settings["boost_mode"] == "count":
            raise ValueError("Count boost requires matched random jackknife replicas")
        else:
            meta["count_errors"] = "unavailable with fixed random"
        if settings["boost_mode"] == "count":
            # C++ already corrected both components and rebuilt their covariances.
            meta["table_signal"] = "count_corrected"
            arrays["corrected_signal_replicas"] = b*d
            arrays["corrected_display_covariance"] = ct
            extra[:, 1:] = rows[:, [9, 5, 6]]
        elif settings["boost_mode"] == "external":
            calibration = settings["boost"]
            if calibration["bins"] != (np.flatnonzero(fit)+1).tolist():
                raise ValueError("Boost bins changed after fitting")
            a = np.asarray(calibration["response"])
            y = rows[fit, 5]
            # Display errors are linearized. The likelihood marginalizes the response exactly.
            j = y/a**2
            corr = ct/np.outer(a,a)+np.outer(j,j)*np.asarray(calibration["covariance"])
            arrays["corrected_display_covariance"] = corr
            extra[fit,1:] = np.column_stack((1/a, y/a, np.sqrt(np.diag(corr))))
            meta["boost"] = calibration
    return np.column_stack((rows, extra)), arrays, meta


def write_diagnostics(table, snapshot, audit, covariance, settings, reserved=()):
    rows, arrays, meta = diagnostics(audit, covariance, settings)
    stem = Path(table).with_suffix("")
    paths = [Path(str(stem)+suffix) for suffix in ("_diagnostics.tsv", "_covariance.npz")]
    protected = {Path(p).resolve() for p in (table,snapshot,*reserved)}
    if any(p.resolve() in protected for p in paths):
        raise ValueError("Diagnostic output would overwrite a reserved file")
    stem.parent.mkdir(parents=True, exist_ok=True)
    summary = json.dumps(meta, sort_keys=True, allow_nan=False)
    columns = AUDIT_FIELDS + ["B_count_sigma", "B_eff", "corrected_esd", "corrected_sigma"]
    with TemporaryDirectory(dir=stem.parent) as tmp:
        tsv, npz = [Path(tmp)/p.name for p in paths]
        np.savetxt(tsv, rows, delimiter="\t", fmt="%.17g", header=summary+"\n"+"\t".join(columns))
        np.savez(npz, metadata=summary, **arrays)
        for src,dest in zip((tsv,npz),paths):
            os.replace(src,dest)
    print("Saved diagnostics:", *paths, flush=True)
    return rows


def diagnose(table, snapshot, audit, covariance, options, bins):
    settings = dict(options, cross_null_test=True)
    if options["boost_mode"] == "external":
        settings["boost"] = boost_calibration(options["boost_json"], audit["measurement_id"], bins)[2]
    write_diagnostics(table, snapshot, audit, covariance, settings)
