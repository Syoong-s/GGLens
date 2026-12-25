"""End-to-end MPI checks for annulus selection, repeated sources and analytic mean response."""
from collections import Counter
from pathlib import Path
import struct
import tempfile

import numpy as np

from measurement_options import run
from reduced_shear_catalogs import beta_at
from stages import (CATALOG_SETTINGS, FIT_SETTINGS, check_fit_covariance,
                    load_measurement, measurement_path, write_inputs)

ONE = CATALOG_SETTINGS.replace("n-r-bins = 7\nn-jack = 12", "n-r-bins = 1\nn-jack = 16")
MAPPED = ONE.replace("[shear_columns]", "[shear_columns]\nint-SNR_F = `SNR_F`")


def overlapping(inputs):
    """Two lenses per sightline, two exposure files, 40 positions and 160 pairs."""
    write_inputs(inputs)
    ras = [10+40*(i//2)+.002*(i%2) for i in range(16)]
    (inputs/"galaxies.dat").write_text("".join(
        f"{i} {a} 0 0 0 1 0 0 0 11 0 0 0 0 1\n" for i, a in enumerate(ras, 1)))
    (inputs/"random.dat").write_text("".join(f"{a} 0 .35\n" for a in ras))
    header = "# ra dec zp g1 g2 de h1 h2 gf1 gf2 SNR_F"
    files = [[header], [header]]
    data = []
    for j in range(40):
        ra = ras[2*(j//5)] + .05 + .003*(j%5)
        z = (.75, .9, 1.15)[j%3]
        for k in range((1, 2, 3, 2, 2)[j%5]):
            snr = 4+j%13+3*k
            g1, g2, de = .007*(1+j+k), -.004*(j%9+3*k), 1+.1*(j%7)
            files[k%2].append(f"{ra} 0 {z} {g1} {g2} {de} .3 -.12 0 0 {snr}")
            for lens in (2*(j//5), 2*(j//5)+1):
                data.append((lens, ra, snr, beta_at(z), -g1, -g2, de))
    for k, rows in enumerate(files):
        (inputs/f"sources{k}.dat").write_text("\n".join(rows)+"\n")
    return np.array(data).T


def expected(data, scale):
    """Directly delete individual lenses without recomputing multiplicities."""
    lens, ra, snr, beta, gt, gx, de = data
    multiplicities = Counter(ra)
    x = snr/scale
    w = x**2/(1+np.array([multiplicities[a] for a in ra])*x**4)
    den = w*beta**2*de
    numerator = np.array([w*beta*gt, w*beta*gx, den*beta, den*beta**2])
    return np.array([numerator[:, lens != k].sum(1)/den[lens != k].sum()
                     for k in range(-1, 16)]).T


def check_mean(root, data):
    for ranks, scale, weight in [(1, 7, "equal"), (3, 7, "equal"), (3, 5, "pair")]:
        name = f"mean-{ranks}-{scale}"
        ini = MAPPED
        if weight == "pair":
            ini = ini.replace("`SNR_F`", "11") + "[measurement]\nmean-snrf-scale = 5\njackknife-weight = pair\n"
        log = run(root, name, "measure", ini, ranks)
        assert "estimator=SNR_F mean pairs=160 sources=40" in log
        path = measurement_path(root/name)
        assert struct.unpack_from("<I", path.read_bytes(), struct.calcsize("<8s4I8d3q3I5d"))[0] == (weight=="equal")
        groups, _, _, _, _, bins, jk, removed, resp = load_measurement(path, with_response=True)
        assert np.all(groups==1) and np.all(removed==10)
        r = resp[0]
        assert r["analytic_mean"] and not r["constant_beta"] and r["status"] == 0
        observed = [bins["tangential"][0], bins["cross"][0], r["beta1"], r["beta2"]]
        ref = expected(data, scale)
        np.testing.assert_allclose(observed, ref[:, 0], rtol=2e-9)
        actual = np.vstack([jk[:, 0], r["replicas"]])
        np.testing.assert_allclose(np.sort(actual, axis=1), np.sort(ref[:, 1:], axis=1), rtol=2e-9)
    for flag in ("false", "true"):
        ini = MAPPED + f"[random_catalog]\nenabled = true\npath = inputs/random.dat\njackknife = {flag}\n"
        run(root, "random"+flag, "measure", ini, 3)
        ret = load_measurement(measurement_path(root/("random"+flag)), with_random=True)
        rand = ret[-1][1]
        for key in ["tangential", "cross"]:
            np.testing.assert_allclose(rand[key], ret[5][key])
        if flag == "true":
            np.testing.assert_allclose(rand["replicas"][0], ret[6][:, 0])
    print("MPI multiplicities, mean, analytic responses and randoms passed", flush=True)


def check_decisions(root):
    run(root, "missing", "measure", ONE, 3, error="int-SNR_F")
    settings = MAPPED+"[measurement]\npdf-min-sources = 40\n"
    log = run(root, "boundary", "measure", settings, 3)
    assert "estimator=local PDF-SYM boundaries=1 rise=5" in log
    log = run(root, "pair-only", "measure", settings+"pdf-min-pairs = 161\n", 3)
    assert "estimator=SNR_F mean" in log
    log = run(root, "local", "measure", settings+"pdf-sparse-bins = 3\npdf-bins = 2\npdf-sparse-max-pairs = 160\n", 3)
    assert "estimator=local PDF-SYM boundaries=3" in log
    log = run(root, "ordinary", "measure", settings+"pdf-sparse-max-pairs = 159\npdf-bins = 2\npdf-rise = 13\n", 3)
    assert "estimator=ordinary PDF-SYM boundaries=2 rise=13" in log
    log = run(root, "disabled", "measure", ONE+"[measurement]\npdf-min-pairs = 0\npdf-min-sources = 0\n", 3)
    assert "estimator=local PDF-SYM" in log
    for key, bad in [("pdf-min-pairs", -1), ("pdf-min-sources", -1), ("mean-snrf-scale", 0),
                     ("pdf-rise", 0), ("pdf-sparse-bins", 0)]:
        run(root, "invalid", "measure", MAPPED+f"[measurement]\n{key} = {bad}\n", error=key)
    print("Routing on both sides of inclusive and strict thresholds passed", flush=True)


def check_spill(root):
    """Force means on disjoint apertures and check a complete archive read in diagnose."""
    inputs = root/"inputs"
    write_inputs(inputs)
    for k in range(2):
        p = inputs/f"sources{k}.dat"
        header, *rows = p.read_text().splitlines()
        p.write_text(header+" SNR_F\n"+"".join(row+" 7\n" for row in rows))
    settings = CATALOG_SETTINGS.replace("[shear_columns]", "[shear_columns]\nint-SNR_F = 11")
    settings += "[measurement]\npdf-min-pairs = 2000\n"
    log = run(root, "spill", "measure", settings, 3)
    assert log.count("estimator=SNR_F mean pairs=1536 sources=1536") == 6
    path = measurement_path(root/"spill")
    groups, _, _, _, _, bins, _, _, r = load_measurement(path, with_response=True)
    assert all(v["constant_beta"] and v["analytic_mean"] for i, v in enumerate(r) if i != 2)
    all_g = np.vstack([np.loadtxt(inputs/f"sources{k}.dat") for k in range(2)])[:, 3:5]
    values = -all_g.reshape(16, 6, 96, 2).mean(axis=(0,2))/beta_at(.9)
    actual = np.stack([bins["tangential"], bins["cross"]], axis=1)[bins["count"]>0]
    np.testing.assert_allclose(actual, values, rtol=2e-9, atol=1e-10)
    run(root, "diagnose", "diagnose", f"[fit]\ninput = {path}\n")
    print("Direct spool, constant geometry and archive read passed", flush=True)


def check_mixed(root):
    """Mix three estimators and recover the joint likelihood from the deletion matrix."""
    for p in (root/"inputs").glob("sources*.dat"):
        header, *rows = p.read_text().splitlines()
        with p.open("w") as stream:
            print(header, file=stream)
            for i, row in enumerate(rows):
                ring, j = divmod(i % (6*96), 96)
                if ring == 0:
                    if j >= 4:
                        continue
                    parts = row.split()
                    parts[2] = str(.8 + .1*j)
                    row = " ".join(parts)
                elif ring == 1 and j >= 80:
                    continue
                print(row, file=stream)
    ini = CATALOG_SETTINGS.replace("[shear_columns]", "[shear_columns]\nint-SNR_F = 11")
    ini += "[measurement]\npdf-sparse-max-pairs = 1280\n"
    output = run(root, "mixed", "all", ini+FIT_SETTINGS, 3)
    assert output.count("estimator=SNR_F mean") == 1
    assert output.count("estimator=local PDF-SYM boundaries=1") == 1
    assert output.count("estimator=ordinary PDF-SYM boundaries=4") == 4
    path = measurement_path(root/"mixed")
    *measurement, responses = load_measurement(path, with_response=True)
    assert responses[0]["analytic_mean"] and not responses[0]["constant_beta"]
    assert not any(r["analytic_mean"] for r in responses[1:])
    check_fit_covariance(root/"mixed", measurement, "equal")
    run(root, "reweight", "fit", "[measurement]\njackknife-weight = pair\n"
        + FIT_SETTINGS + f"input = {path}\n")
    run(root, "reweight", "pull", FIT_SETTINGS)
    check_fit_covariance(root/"reweight", measurement, "pair")
    print("Mixed annuli, full covariance and archived reweighting passed", flush=True)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="esd-mean-") as tmp:
        root = Path(tmp)
        data = overlapping(root/"inputs")
        check_mean(root, data)
        check_decisions(root)
    with tempfile.TemporaryDirectory(prefix="esd-mean-large-") as tmp:
        check_spill(Path(tmp))
        check_mixed(Path(tmp))
