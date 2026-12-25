"""Check calibrated likelihoods and matched random deletion against independent calculations."""

import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

import numpy as np
from scipy.integrate import quad
from scipy.stats import multivariate_normal

from stages import CATALOG_SETTINGS, FIT_SETTINGS, load_measurement, measurement_path, write_inputs
from esd_archive import load_fit
from esd_fit import FitProblem
from esd_profiles import restore_draws
from esd_systematics import AUDIT_FIELDS, HaloPrior, boost_calibration, cross_null


def check_models():
    for kind, index, bounds in [("concentration", 1, (1., 20.)), ("halo_bias", 4, (.3, 10.))]:
        table = dict(kind=kind, version="test", mass="M180m", unit="Msun/h", omega_m=.28, h=.7,
                     z=[.1, .6], log10_mass=[12, 16], median=[[1.01, 8.], [2., 9.99]],
                     sigma_ln=[[.25, .6], [.3, .7]])
        prior = HaloPrior(json.dumps(table), kind, .35, .28, .7)
        for mass in (12, 13.75, 16):
            def density(x):
                t = np.array([[mass, 1., .5, .5, 1.]])
                t[0, index] = x
                return np.exp(prior(t)[0])
            np.testing.assert_allclose(quad(density, *bounds)[0], 1., atol=1e-9)
        for change in (dict(mass="M200c"), dict(z=[.4, .6]), dict(h=.68), dict(log10_mass=[12, 15])):
            with np.testing.assert_raises(ValueError):
                HaloPrior(json.dumps(dict(table, **change)), kind, .35, .28, .7)

    p = FitProblem.__new__(FitProblem)
    p.dilution = np.array([.9, .75])
    p.dilution_cov = np.array([[.01, .005], [.005, .025]])
    p.y = np.array([18., 15.])
    p.data_cov = np.array([[2., .1], [.1, 3.]])/.8
    p.base_logdet = np.linalg.slogdet(p.data_cov)[1]
    models = np.array([[20., 20.], [10., 30.]])
    q, det = p.likelihood_terms(models)
    assert q[0] == 0 and det[0] > 0
    for i, model in enumerate(models):
        cov = p.data_cov + np.diag(model) @ p.dilution_cov @ np.diag(model)
        lp = multivariate_normal.logpdf(p.y, mean=model*p.dilution, cov=cov)
        np.testing.assert_allclose(lp, -.5*(q[i]+det[i]+p.base_logdet) - np.log(2*np.pi))
    rows = np.ones((2, len(AUDIT_FIELDS)))
    use = np.ones(2, bool)
    assert cross_null(rows, np.ones((2, 2)), use, "regions", True)["status"] == "singular covariance"


def contributions(full, replicas, removed):
    f = removed/removed.sum(axis=1, keepdims=True)
    odds = np.divide(1-f, f, where=f>0, out=np.ones_like(f))
    diff = np.where(f>0, (full[:, None]-replicas)*odds, 0)
    center = np.sum(f*diff, axis=1, keepdims=True)
    return np.where(f>0, (diff-center)/np.sqrt((f>0).sum(axis=1, keepdims=True)*odds), 0)


def legacy_snapshot(snapshot, old_version, k, n):
    raw = bytearray(snapshot.read_bytes())
    random_bytes = 8+n*(34+(26*k if old_version == 4 else 0))
    end = len(raw)-8-random_bytes
    del raw[end-12-8*k-176:end]
    struct.pack_into("<I", raw, 8, old_version)
    checksum = 14695981039346656037
    for byte in raw[:-8]:
        checksum = ((checksum ^ byte) * 1099511628211) & ((1 << 64)-1)
    struct.pack_into("<Q", raw, len(raw)-8, checksum)
    path = snapshot.with_name(f"v{old_version}.bin")
    path.write_bytes(raw)
    return path


def check_measurement_controls(root, run):
    """Test two camera scales, both stellar cuts and a nonconstant FD weight."""
    inputs = root/"inputs"
    for i in range(2):
        header, *lines = (inputs/f"sources{i}.dat").read_text().splitlines()
        output = [header+" mag exp flux area psf"]
        for j, line in enumerate(lines):
            v = line.split()
            z, step, psf = (.65, -.001, .55) if j%2 else (1.3, .001, .38)
            field = -.015 + .01*((j//2)%4) + step
            v[2] = str(z)
            v[3] = str(float(v[3])*.15 + field)
            v[4] = str(float(v[4])*.15 - field)
            v[8:] = [str(field), str(-field)]
            output.append(" ".join(v)+f" 35 {i+1} 100 16 {psf}")
        (inputs/f"camera{i}.dat").write_text("\n".join(output)+"\n")
    (inputs/"camera.list").write_text("camera0.dat\ncamera1.dat\n")
    settings = CATALOG_SETTINGS.replace("inputs/shear.list", "inputs/camera.list")
    camera = settings.replace("[shear_columns]", """
ext-mag-stellar-locus = `mag`
ext-expo-num = `exp`
[shear_columns]
int-half_light_flux = `flux`
int-half_light_area = `area`
int-psf_FWHM = `psf`""")
    for cut in ("star", "expo"):
        for scale, count in ((.2628, 9216), (.168, 4608)):
            name = f"{cut}-{scale}"
            run(name, "measure", camera+f"[cut]\n{cut}-bar-mltp = 1\npixel-scale = {scale}\n")
            snapshot = measurement_path(root/name)
            assert load_measurement(snapshot)[5]["count"].sum() == count
            assert struct.unpack_from("<d", snapshot.read_bytes(), -16)[0] == scale

    fd = settings.replace("self-calibrate = false", "self-calibrate = true\nselfcal-fd-bins = 4\ngf-lim = .02\n")
    run("beta", "measure", fd+"selfcal-weight = beta-sum\n")
    points = np.genfromtxt(root/"beta/measurement/sample_fd_points.dat", names=True)
    def distance(z):
        return quad(lambda a: 1/np.sqrt(.28*(1+a)**3+.72), 0, z)[0]
    w = [1-distance(.35)/distance(z) for z in (.65, 1.3)]
    shift = np.average([-.001, .001], weights=w)
    expected = np.array([-.015, -.005, .005, .015])
    np.testing.assert_allclose(points["gf_mean"], np.r_[expected+shift, expected-shift], atol=1.e-13)
    assert np.all(points["status"] == 0)
    notes = (root/"beta/measurement/sample_fd_points.dat").read_text().splitlines()
    assert any(line.startswith("# fd_calibration weight=beta-sum ") for line in notes)
    fits = [dict(t.split("=", 1) for t in line.split()[2:]) for line in notes if line.startswith("# fd_fit ")]
    assert len(fits) == 2
    for i, fit in enumerate(fits, 1):
        p = points[points["component"] == i]
        assert int(fit["component"]) == i and fit["status"] == "ok"
        assert int(fit["n_valid"]) == len(p) and int(fit["n_sources"]) == p["n_sources"].sum()
        x = np.column_stack([p["gf_mean"], np.ones(len(p))])/p["sigma"][:, None]
        y = p["shear"]/p["sigma"]
        cov = np.linalg.inv(x.T @ x)
        coef = np.linalg.lstsq(x, y, rcond=None)[0]
        chi2 = np.sum((x @ coef-y)**2)
        dof = len(p)-2
        for key, expected_value in dict(m=coef[0]-1, c=coef[1], sigma_m=np.sqrt(cov[0,0]),
                                        sigma_c=np.sqrt(cov[1,1]), cov_mc=cov[0,1],
                                        chi2=chi2, dof=dof, reduced_chi2=chi2/dof).items():
            np.testing.assert_allclose(float(fit[key]), expected_value, atol=1e-12)
    run("beta", "diagnose", FIT_SETTINGS)


def check_measurement_tables(directory, groups, rows, removed):
    data = np.genfromtxt(directory/"sample_lens_bins.dat", names=True)
    np.testing.assert_array_equal(data["n_pair"], rows["count"])
    valid = rows["count"] > 0
    assert np.all(data["n_lens"][valid] == 16) and np.all(data["n_lens"][~valid] == 0)
    assert np.all(np.isnan(data["mean_z"][~valid])) and np.all(data["neff"][~valid] == 0)
    np.testing.assert_array_equal(data["active_reg"], (removed > 0).sum(axis=1))
    np.testing.assert_allclose(data["neff"][valid], rows["count"][valid]**2/(removed[valid]**2).sum(axis=1))
    for key, expected in dict(mean_z=.35, mean_halo_mass=10**13.5, mean_stellar_mass=1e11/.7,
                              mean_cos2phi=1, mean_sin2phi=0).items():
        np.testing.assert_allclose(data[key][valid], expected, atol=1e-12)

    reg = np.genfromtxt(directory/"sample_jackknife_regions.dat", names=True)
    np.testing.assert_array_equal(reg["n_lens"], groups)
    assert np.all(reg["rms_radius_deg"] <= reg["max_radius_deg"]+1e-10)
    ra = reg["center_ra_deg"]
    delta = np.abs((ra[:, None]-ra[None, :]+180) % 360-180)
    np.fill_diagonal(delta, np.inf)
    np.testing.assert_allclose(reg["nearest_center_deg"], delta.min(axis=1))
    np.testing.assert_allclose(reg["nearest_center_deg"], delta[np.arange(len(reg)), reg["nearest_region"].astype(int)-1])
    np.testing.assert_allclose(reg["rmax_over_spacing"], reg["theta_rmax_deg"]/reg["nearest_center_deg"])
    assert np.all(reg["theta_rmax_deg"] > 0)


def check_count(root, run, snap, baseline, read, tsv):
    groups, _, stars, _, _, rows, replicas, removed, (nq, rand) = load_measurement(snap, with_random=True)
    real, random = baseline["parent_counts"]
    mask = rows["count"] > 0
    factor = (rows["count"][mask]/real.sum())/(rand["count"][mask]/nq)
    deleted = ((rows["count"][mask, None]-removed[mask])/(real.sum()-real) /
               ((rand["count"][mask, None]-rand["removed"][mask])/(nq-random)))
    assert np.any(factor != 1) and np.any(deleted != factor[:, None])
    settings = FIT_SETTINGS + f"input = {snap}\nboost-mode = count\ncross-null-test = true\nreduced-shear-order = 0\n"
    run("beta", "diagnose", FIT_SETTINGS+"boost-mode = count\n", "parent counts")
    run("fixed", "diagnose", FIT_SETTINGS+"boost-mode = count\n", "matched random")
    run("count", "fit", settings+"boost-response-file = unused.json\n")
    # Pull must use the archived mode even if this INI says off.
    run("count", "pull", FIT_SETTINGS+"boost-mode = off\n")
    chain, curves = load_fit(root/"count/fit/sample")
    assert chain.metadata["systematics"]["boost_mode"] == "count"
    path = root/"count/sample.dat"
    assert "boost=count table_signal=count_corrected" in path.read_text()
    table = np.loadtxt(path)
    np.testing.assert_allclose(table[:, 4:], tsv("count")[:, 5:9])
    assert np.isnan(table[~mask, 4:]).all()
    run("equal", "diagnose", "[measurement]\njackknife-weight = equal\n"+settings)
    run("legacy", "diagnose", settings+"random-covariance = legacy\n")

    def equal(x):
        return (x.mean(axis=1, keepdims=True)-x)*np.sqrt((len(groups)-1)/len(groups))

    for name in ("count", "equal", "legacy"):
        data = read(name)
        values = tsv(name)[mask]
        np.testing.assert_allclose(data["count_replicas"][mask], deleted)
        np.testing.assert_allclose(values[:, -3], factor)
        np.testing.assert_allclose(values[:, -2:], values[:, 5:7])
        for c, key in enumerate(("tangential", "cross")):
            l, q = rows[key][mask], rand[key][mask]
            lr, qr = replicas[c, mask], rand["replicas"][mask, c]
            y = factor*(l-q)
            yr = deleted*(lr-qr)
            if name == "equal":
                u = equal(yr)
            elif name == "legacy":
                u = contributions(y, yr, removed[mask])
            else:
                pair = contributions(l, lr, removed[mask])-contributions(q, qr, rand["removed"][mask])
                u = equal(yr)+factor[:, None]*(pair-equal(lr-qr))
            cov = u @ u.T
            np.testing.assert_allclose(values[:, 5+2*c], y)
            np.testing.assert_allclose(values[:, 6+2*c], np.sqrt(np.diag(cov)))
            if c:
                np.testing.assert_allclose(data["cross_covariance"][np.ix_(mask, mask)], cov)
                chi2 = json.loads(str(data["metadata"]))["cross_common"]["chi2"]
                np.testing.assert_allclose(chi2, y @ np.linalg.solve(cov, y))
            else:
                np.testing.assert_allclose(data["tangential_covariance"], cov)
                np.testing.assert_allclose(data["corrected_signal_replicas"][mask], yr)
                if name == "count":
                    radius, draws, _ = restore_draws(curves, rows["radius"][mask], stars)
                    residual = y-draws[:, np.searchsorted(radius, rows["radius"][mask]), -1]
                    chi2 = np.sum(residual*np.linalg.solve(cov, residual.T).T, axis=1)
                    logp = chain.expand().reshape(-1, 6)[curves.chain_indices, -1]
                    np.testing.assert_allclose(chain.metadata["hartlap"]["factor"]*chi2, -2*logp)


def check_pipeline(root):
    executable, launcher = Path(sys.argv[1]).resolve(), sys.argv[2:]
    write_inputs(root/"inputs")
    random = root/"random.dat"
    galaxies = (root/"inputs/galaxies.dat").read_text().splitlines()
    # Duplicate one center, omit two, and include a center outside every source aperture.
    catalog = "".join(f"{row.split()[1]} 0 .36\n" for row in galaxies[2:]+galaxies[-1:])+"10 60 .36\n"
    measure = CATALOG_SETTINGS + "[measurement]\njackknife-weight = pair\n[random_catalog]\nenabled = true\npath = random.dat\n"
    def run(name, stage, settings, error=None):
        ini = root/f"{name}.ini"
        ini.write_text(f"[run]\noutput-dir = {name}\noutput = sample.dat\n"+settings)
        proc = subprocess.run([*launcher, "-n", "2", executable, "--stage", stage, ini],
                              cwd=root, capture_output=True, text=True, timeout=140)
        if error:
            assert proc.returncode and error in proc.stderr, proc.stdout+proc.stderr
        else:
            assert proc.returncode == 0, proc.stdout+proc.stderr

    check_measurement_controls(root, run)
    diagnostics = FIT_SETTINGS + "boost-mode = diagnostic\nhartlap-count = kish\n"
    for name, repeat in [("one", 1), ("two", 2), ("fixed", 1)]:
        random.write_text(catalog*repeat)
        run(name, "measure", measure + ("jackknife = false\n" if name == "fixed" else ""))
        run(name, "diagnose", diagnostics)
    random.unlink()
    snap = measurement_path(root/"one")
    groups, _, _, _, _, rows, replicas, removed, (nq, rand) = load_measurement(snap, with_random=True)
    check_measurement_tables(snap.parent, groups, rows, removed)
    read = lambda name: np.load(root/name/"sample_covariance.npz")
    a = read("one")
    meta = json.loads(str(a["metadata"]))
    assert meta["random_covariance"] == "separate" and nq == len(galaxies)
    tsv = lambda name: np.loadtxt(root/name/"sample_diagnostics.tsv")
    values = tsv("one")
    mask = values[:, 10].astype(bool)
    assert mask.sum() == 6
    np.testing.assert_array_equal(a["real_removed"], removed)
    np.testing.assert_array_equal(a["random_removed"], rand["removed"])
    np.testing.assert_array_equal(a["random_status"], rand["status"])
    np.testing.assert_array_equal(a["parent_counts"].sum(axis=1), [len(galaxies), nq])
    np.testing.assert_allclose(values[mask, 9], rows["count"][mask]/rand["count"][mask])
    np.testing.assert_allclose(values[:, 9], tsv("two")[:, 9])
    np.testing.assert_allclose(a["count_covariance"], read("two")["count_covariance"])
    assert "count_covariance" not in read("fixed")
    for c, key in enumerate(("tangential", "cross")):
        u = contributions(rows[key][mask], replicas[c, mask], removed[mask])
        v = contributions(rand[key][mask], rand["replicas"][mask, c], rand["removed"][mask])
        cov = (u-v) @ (u-v).T
        if c:
            np.testing.assert_allclose(a["cross_covariance"][np.ix_(mask, mask)], cov)
            d = (rows[key]-rand[key])[mask]
            np.testing.assert_allclose(meta["cross_common"]["chi2"], d @ np.linalg.solve(cov, d))
        else:
            np.testing.assert_allclose(a["tangential_covariance"], cov)
            np.testing.assert_allclose(read("fixed")["tangential_covariance"], u @ u.T)

    selected = diagnostics+f"input = {snap}\nradius-min = .4\nradius-max = 12.8\n"
    run("range", "diagnose", selected)
    cut = read("range")
    ids = [2, 4, 5, 6]
    np.testing.assert_array_equal(cut["tangential_bins"], ids)
    np.testing.assert_allclose(cut["tangential_covariance"], a["tangential_covariance"][1:-1, 1:-1])
    info = json.loads(str(cut["metadata"]))
    assert info["cross_common"]["bins"] == info["radius_selection"]["bins"] == ids
    assert info["cross_null"]["bins"] == meta["cross_null"]["bins"]
    run("short", "fit", selected+"reduced-shear-order = 0\n", "at least six usable")
    run("partial", "diagnose", selected.replace(".4\n", ".41\n").replace("12.8", ".79"), "No complete")
    run("invalid", "diagnose", selected.replace("12.8", ".3"), "fit.radius-min")

    for version, name in ((4, "one"), (5, "fixed")):
        old = legacy_snapshot(measurement_path(root/name), version, len(groups), len(rows))
        run("old", "diagnose", FIT_SETTINGS+f"input = {old}\nrandom-covariance = separate\n")
        np.testing.assert_allclose(read("old")["tangential_covariance"], read(name)["tangential_covariance"])
        run("old", "diagnose", diagnostics+f"input = {old}\n", "parent counts")

    check_count(root, run, snap, a, read, tsv)
    bins = a["tangential_bins"].tolist()
    table = dict(kind="pdf_sym_dilution", version="mock", independent=True, bins=bins,
                 measurement_id=meta["measurement_id"], response=[.9]*len(bins),
                 covariance=(np.eye(len(bins))*.0001).tolist())
    for change in (dict(independent=False), dict(bins=bins[::-1]), dict(response=[0]*len(bins)),
                   dict(covariance=(-np.eye(len(bins))).tolist()), dict(measurement_id="other")):
        with np.testing.assert_raises(ValueError):
            boost_calibration(json.dumps(dict(table, **change)), int(table["measurement_id"], 16), bins)
    response = root/"response.json"
    response.write_text(json.dumps(table))
    external = diagnostics.replace("diagnostic", "external")
    run("one", "diagnose", diagnostics.replace("diagnostic", "apply"), "fit.boost-mode")
    run("one", "diagnose", external, "requires fit.boost-response-file")
    external += "boost-response-file = response.json\nreduced-shear-order = 0\n"
    run("fixed", "diagnose", external, "matched random")
    run("external", "diagnose", external+f"input = {snap}\n")
    np.testing.assert_allclose(tsv("external")[mask, -2], values[mask, 5]/.9)
    run("one", "fit", external+"radius-min = .19\nradius-max = 26\n")
    response.unlink()
    run("one", "pull", FIT_SETTINGS+"random-covariance = legacy\nradius-min = 1.6\n")
    np.testing.assert_allclose(tsv("one")[mask, -2], values[mask, 5]/.9)
    np.testing.assert_allclose(read("one")["tangential_covariance"], a["tangential_covariance"])
    chain, _ = load_fit(root/"one/fit/sample")
    assert chain.metadata["radius_selection"] == dict(requested_min=.19, requested_max=26, bins=bins)
    np.testing.assert_array_equal(read("one")["tangential_bins"], bins)
    h = chain.metadata["hartlap"]
    n = np.min(values[mask, AUDIT_FIELDS.index("t_kish")])
    np.testing.assert_allclose(h["factor"], (n-len(bins)-2)/(n-1))
    assert chain.metadata["separate"] and chain.metadata["systematics"]["boost"]["version"] == "mock"
    assert chain.metadata["systematics"]["boost_mode"] == "external"
    stats = chain.metadata["fit_statistics"]
    assert stats["min_data_chi2"] <= stats["chi2_map"] < -2*stats["loglike_map"]


if __name__ == "__main__":
    check_models()
    with tempfile.TemporaryDirectory(prefix="fq-esd-systematics-") as tmp:
        check_pipeline(Path(tmp))
    print("Systematics tests passed")
