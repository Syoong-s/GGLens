"""End-to-end dual photo-z calibration using independent synthetic spectra."""
from pathlib import Path
import argparse
import struct
import subprocess
import tempfile

import numpy as np
from scipy.integrate import quad

from stages import CATALOG_SETTINGS, FIT_SETTINGS, measurement_path, write_inputs
from esd_archive import load_fit
from esd_profiles import PhotozProjection

MEASURE = CATALOG_SETTINGS.replace("[external_columns]", """
[group_columns]
richness = 2
[external_columns]
ext-mag-i = `mag`
ext-zp-err = `err`
ext-color = `color`""")

PHOTOZ = """
[photoz_calibration]
enabled = true
selection = verified
mode = diagnose
[photoz_lens_columns]
path = lens.spec
fmt-header = true
fmt-delimiter = comma
ra = `lon`
dec = `lat`
z-phot = 3
z-spec = `ref`, 4
log-mh = 6
richness = 5
[photoz_source_columns]
path = source.spec
ra = 1
dec = 2
z-phot = 3
z-spec = 4
mag = 5
color = 6
z-phot-err = 7
id = 8
"""
APPLY = PHOTOZ.replace("mode = diagnose", "mode = apply")


def distance(z):
    return quad(lambda x: 2997.92458 / np.sqrt(.28*(1+x)**3+.72), 0, z)[0]


def beta(lens, source):
    return (1+lens)*distance(lens)*max(0., 1-distance(lens)/distance(source))/1.6629165402e6


def catalogs(root):
    write_inputs(root/"inputs")
    for i in range(2):
        path = root/f"inputs/sources{i}.dat"
        header, *rows = path.read_text().splitlines()
        # Equal contribution of two magnitude classes in each non-empty bin.
        data = [header+" mag color err bdf_mag_r"]
        data += [line+f" {24.25 if j%2 else 22.75} .8 .04 {25.05 if j%2 else 23.55}"
                 for j, line in enumerate(rows)]
        path.write_text("\n".join(data)+"\n")
    lenses = [f"{i/100},20,.35,.38,1,13.5" for i in range(2000)]
    (root/"lens.spec").write_text("lon,lat,z,ref,n,m\n"+"\n".join(lenses+[lenses[0]])+"\n")
    # The calibration sample has 80% bright objects. The faint ones are foreground.
    rows = [f"{i/100} -25 .9 "+("1 22.75" if i%5 else ".31 24.25")+f" .8 .04 {i}"
            for i in range(10000)]
    (root/"source.spec").write_text("\n".join(rows+[rows[0]])+"\n")
    galaxies = (root/"inputs/galaxies.dat").read_text().splitlines()
    (root/"random.dat").write_text("".join(f"{r.split()[1]} 0 .36\n" for r in galaxies))
    groups = [f"{i} {r.split()[1]} 0 .35 13.5 11 1" for i, r in enumerate(galaxies, 1)]
    (root/"one.dat").write_text("\n".join(groups)+"\n")


def check(root, exe, launcher):
    catalogs(root)

    def run(name, stage, settings, ranks=2, error=None):
        ini = root/f"{name}-{stage}.ini"
        ini.write_text(f"[run]\noutput-dir = {name}\noutput = sample.dat\n"+settings)
        result = subprocess.run([*launcher, "-n", str(ranks), exe, "--stage", stage, ini],
                                cwd=root, capture_output=True, text=True, timeout=240)
        if error:
            assert result.returncode and error in result.stderr, result.stdout+result.stderr
        else:
            assert result.returncode == 0, result.stdout+result.stderr
        print(name, stage, "rejected as expected" if error else "OK", flush=True)
        return result.stdout

    def diagnostics(name):
        base = root/name/"measurement"
        data = np.loadtxt(base/"sample_photoz_coverage.dat", usecols=range(17))
        return data, np.loadtxt(base/"sample_photoz_kernel.dat", ndmin=2)

    run("raw", "measure", MEASURE)
    run("cal", "measure", MEASURE+PHOTOZ)
    run("single", "measure", MEASURE+PHOTOZ, ranks=1)
    data, kernel = diagnostics("cal")
    derived = MEASURE.replace("ext-color = `color`", "ext-color = `bdf_mag_r` - `mag`")
    run("derived", "measure", derived+PHOTOZ, ranks=3)
    np.testing.assert_allclose(diagnostics("derived")[0], data, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(diagnostics("derived")[1], kernel, rtol=1e-10)
    np.testing.assert_allclose(data, diagnostics("single")[0], rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(kernel, diagnostics("single")[1], rtol=1e-10)
    good = data[:, 3] > 0
    assert good.sum() == 6 and not good[2]
    active = data[good]
    np.testing.assert_allclose(active[:, 4:7], 1)
    np.testing.assert_allclose(active[:, 7], 2000)
    np.testing.assert_allclose(active[:, 8], 6400)
    np.testing.assert_allclose(active[:, 9], 2000)
    np.testing.assert_allclose(active[:, 10], 10000)
    ratio = distance(.38)/distance(.35)
    factor = .5*beta(.38, 1.)/beta(.35, .9)
    np.testing.assert_allclose(active[:, 16], factor, rtol=1e-10)
    np.testing.assert_allclose(kernel[:, 1], ratio, rtol=1e-10)
    np.testing.assert_allclose(kernel[:, 2], factor, rtol=1e-10)
    print("Exact check: D =", factor, "scale =", ratio, "max absolute error =",
          max(abs(active[:, 16]-factor)), flush=True)
    # The original PDF-SYM measurements, jackknife replicates and responses stay intact.
    raw = measurement_path(root/"raw").read_bytes()
    saved = measurement_path(root/"cal").read_bytes()
    assert struct.unpack_from("<I", saved, 8)[0] == 8
    assert saved[12:len(raw)-8] == raw[12:-8]

    direct = MEASURE.replace("group-entry = list", "group-entry = file\ngroup-file = one.dat")+"""
[group_file_columns]
fmt-header = false
grp-id = 1
grp-bcg-ra = 2
grp-bcg-dec = 3
grp-zp = 4
grp-log-halo-mass = 5
grp-log-stellar-mass = 6
grp-richness = 7
"""
    run("direct", "measure", direct+PHOTOZ)
    np.testing.assert_allclose(diagnostics("direct")[0], data)
    run("limited", "measure", MEASURE+PHOTOZ+"mag-max = 23.5\n")
    limited = diagnostics("limited")[0][good]
    np.testing.assert_allclose(limited[:, 6], .5, rtol=1e-11)
    run("risk", "measure", MEASURE+PHOTOZ.replace("verified", "unknown"))
    run("random", "measure", MEASURE+PHOTOZ+"[random_catalog]\nenabled = true\npath = random.dat\n")
    np.testing.assert_allclose(diagnostics("random")[0], data)
    run("random", "diagnose", FIT_SETTINGS)
    # An independent spectrum table with perfect redshifts must give the identity.
    truth_lens = root/"truth-lens.spec"
    truth_source = root/"truth-source.spec"
    truth_lens.write_text((root/"lens.spec").read_text().replace(",.38,", ",.35,"))
    truth_source.write_text((root/"source.spec").read_text().replace(".9 1 ", ".9 .9 ").replace(".9 .31 ", ".9 .9 "))
    perfect = PHOTOZ.replace("lens.spec", "truth-lens.spec").replace("source.spec", "truth-source.spec")
    run("identity", "measure", MEASURE+perfect)
    np.testing.assert_allclose(diagnostics("identity")[1][:, 1:], 1., rtol=1e-11)

    # A bright-class match exists only at a redshift absent in this radius
    # bin. Its coarser cell at .9 has support from the neighbouring magnitude.
    gap_settings = MEASURE.replace("inputs/shear.list", "inputs/gap.list") + perfect
    (root/"inputs/gap.list").write_text("sources0.dat\nsources1.dat\ngap.dat\n")
    header = (root/"inputs/sources0.dat").read_text().splitlines()[0]
    extra = [f"{10.016+j*.00001} 0 .9 .01 .02 1 0 0 0 0 23.25 .8 .04 24.05" for j in range(96)]
    (root/"inputs/gap.dat").write_text("\n".join([header]+extra)+"\n")
    expected = data[0, 3]/(data[0, 3]+len(extra))
    for name, zp in [("precut", .49), ("raked", .7)]:
        (root/"audit.spec").write_text(truth_source.read_text()+f"110 -25 {zp} .7 23.25 .8 .04 11000\n")
        settings = gap_settings.replace("truth-source.spec", "audit.spec").replace(
            "mode = diagnose", "mode = diagnose\nsave-support = true")
        run(name, "measure", settings)
        base = root/name/"measurement"
        table = base/"sample_photoz_coverage.dat"
        assert "passes=10" in table.read_text().splitlines()[0]
        coverage, d, initial, lost, lost_l, lost_s = np.loadtxt(
            table, usecols=(6, 16, 24, 25, 26, 27))[0]
        raw = expected if name=="precut" else 1.
        np.testing.assert_allclose([coverage,d,initial,lost,lost_l,lost_s],
                                   [expected,1.,raw,raw-expected,0.,raw-expected],atol=1e-10)
        assert (base/"sample_photoz_support.dat").is_file()

    # The two high-z reference rows share the initial coarse magnitude cell
    # with real sources, but their fine magnitude class has zero target weight.
    with truth_source.open("a") as stream:
        for j, z in enumerate((1.44, 1.46)):
            stream.write(f"{110+j} -25 {z} {z} 23.25 .8 .04 {11000+j}\n")
    for name, fraction in [("tiny", 2.27427306e-6), ("combined", 1.2e-5)]:
        rows = [header]
        for j, z in enumerate((1.44, 1.46)):
            response = data[0, 3]*beta(.35, .9)*fraction/(2*(1-fraction)*beta(.35, z))
            rows.append(f"{10.016+j*.001} 0 {z} .01 .02 {response} 0 0 0 0 22.75 .8 .04 23.55")
        (root/"inputs/gap.dat").write_text("\n".join(rows)+"\n")
        run(name, "measure", gap_settings)
        qc, nodes = diagnostics(name)
        raw_cov, missing = np.loadtxt(root/name/"measurement/sample_photoz_coverage.dat",
                                      usecols=(22, 23))[0]
        np.testing.assert_allclose([raw_cov, missing, qc[0, 6]], [1., fraction, 1-fraction], rtol=1e-9)
        np.testing.assert_allclose(qc[1:, 16], good[1:], atol=1e-11)
        if name == "tiny":
            np.testing.assert_allclose(qc[0, 16], 1., atol=1e-11, rtol=0)
        else:
            assert qc[0, 16] == 0 and not np.any(nodes[:, 0] == 1)
    # Exercise the version-8 FD extension and random replicas in the same snapshot.
    for part in range(2):
        path = root/f"inputs/sources{part}.dat"
        head, *lines = path.read_text().splitlines()
        changed = [head]
        for j, line in enumerate(lines):
            fields = line.split()
            field = -.015 + .01*((j//2) % 4)
            fields[3] = str(float(fields[3])*.15 + field)
            fields[4] = str(float(fields[4])*.15 - field)
            fields[8:10] = [str(field), str(-field)]
            changed.append(" ".join(fields))
        path.write_text("\n".join(changed)+"\n")
    fd = MEASURE.replace("self-calibrate = false",
                         "self-calibrate = true\nselfcal-fd-bins = 4\ngf-lim = .02\nselfcal-weight = beta-sum")
    run("fd", "measure", fd+PHOTOZ+"[random_catalog]\nenabled = true\npath = random.dat\n")
    run("fd", "diagnose", FIT_SETTINGS)
    np.testing.assert_allclose(diagnostics("fd")[1], kernel, rtol=1e-10)
    run("missing", "measure", MEASURE.replace("ext-color = `color`", "")+PHOTOZ, error="ext-color")
    run("bounds", "measure", MEASURE+PHOTOZ.replace("mode = diagnose", "min-pair-coverage = 2"),
        error="Invalid [photoz_calibration]")
    # Standalone stages must not require either external spectrum table.
    for path in root.glob("*.spec"):
        path.rename(path.with_suffix(".moved"))
    run("raw", "fit", APPLY+FIT_SETTINGS, error="Missing photo-z kernel")
    run("risk", "fit", APPLY+FIT_SETTINGS, error="Photo-z selection risk")
    run("limited", "fit", APPLY+FIT_SETTINGS, error="Insufficient photo-z")
    run("combined", "fit", APPLY+FIT_SETTINGS, error="Insufficient photo-z")
    run("raked", "fit", APPLY+FIT_SETTINGS, error="Insufficient photo-z")
    run("tiny", "fit", APPLY.replace("mode = apply", "mode = apply\nmin-pair-coverage = 1")
        +FIT_SETTINGS, error="Insufficient photo-z")
    run("cal", "fit", APPLY.replace("mode = apply", "mode = apply\nmin-neff-source = 6401")
        +FIT_SETTINGS, error="Insufficient photo-z")
    run("cal", "fit", APPLY+FIT_SETTINGS)
    run("cal", "pull", FIT_SETTINGS)
    chain, curves = load_fit(root/"cal/fit/sample")
    kernel = chain.metadata["systematics"]["photoz_kernel"]
    radii = chain.metadata["radius_selection"]
    assert len(radii["bins"]) == 6
    grid = np.geomspace(.2, 25.6, 6)
    projection = PhotozProjection(grid, kernel)
    np.testing.assert_allclose(projection.project(projection.radius**-2), factor*(ratio*grid)**-2)
    assert "# fit_photoz=rake-qbeta-v1" in (root/"cal/sample.dat").read_text()
    assert curves.photoz == kernel
    print("Photo-z projection and archive recovery OK", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    parser.add_argument("executable", type=Path)
    parser.add_argument("launcher", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if args.output:
        args.output.mkdir(parents=True)
        check(args.output.resolve(), args.executable.resolve(), args.launcher)
    else:
        with tempfile.TemporaryDirectory(prefix="fq-photoz-") as tmp:
            check(Path(tmp), args.executable.resolve(), args.launcher)
