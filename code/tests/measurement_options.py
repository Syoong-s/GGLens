"""Exercise the new measurement and fitting controls through the compiled MPI program."""

from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from stages import CATALOG_SETTINGS, FIT_SETTINGS, load_fit, load_measurement, measurement_path, write_inputs


# ==========================================
# Function: run
# Method: Launch the local executable with a self-contained synthetic catalog and isolated outputs.
# ==========================================
def run(root, name, stage, settings, ranks=2, error=None):
    ini = root/f"{name}.ini"
    ini.write_text(f"[run]\noutput-dir = {name}\noutput = sample.dat\nstage = {stage}\n"+settings)
    executable = Path(sys.argv[1]).resolve()
    result = subprocess.run([*sys.argv[2:], "-n", str(ranks), executable, ini], cwd=root,
                            capture_output=True, text=True, timeout=120)
    if error:
        assert result.returncode and error in result.stderr, result.stdout+result.stderr
    else:
        assert not result.returncode, result.stdout+result.stderr
    return result.stdout


# ==========================================
# Function: check_sparse
# Method: Probe both sides of the inclusive pair threshold and a second chi-square rise.
# ==========================================
def check_sparse(root):
    signals = []
    for maximum, rise in ((1535, 5), (1536, 5), (1536, 20)):
        settings = CATALOG_SETTINGS.replace("[measurement]\n", "[measurement]\n"
            f"pdf-sparse-max-pairs = {maximum}\npdf-sparse-rise = {rise}\n")
        name = f"pdf-{maximum}-{rise}"
        output = run(root, name, "measure", settings)
        assert output.count(f"Sparse PDF-SYM rise={rise},") == (6 if maximum == 1536 else 0)
        *_, rows, replicas, removed = load_measurement(measurement_path(root/name))
        active = rows["count"] > 0
        assert np.all(rows["count"][active] == 1536)
        assert np.isfinite(replicas[:, active]).all()
        signals.append(rows["tangential"][active])
    assert not np.allclose(signals[0], signals[1]) and not np.allclose(signals[1], signals[2])
    print("Sparse solver threshold and rise checks passed", flush=True)


# ==========================================
# Function: check_fit_options
# Method: Ensure archive and pull preserve all bounds and the native sampling coordinate.
# ==========================================
def check_fit_options(root):
    path = measurement_path(root/"pdf-1535-5")
    low, high = [12.8, 2., .2, 1.1, .5], [14.3, 9., .9, 8., 4.]
    settings = FIT_SETTINGS+f"input = {path}\noffset-truncated = true\noffset-cutoff-sigma = 1.25\nrsig-prior = rs\n"
    for key, a, b in zip(("logm", "c", "fcen", "rsig", "bh"), low, high):
        settings += f"prior-{key}-min = {a}\nprior-{key}-max = {b}\n"
    run(root, "fit", "fit", settings)
    chain, _ = load_fit(root/"fit"/"fit"/"sample")
    assert chain.parameters[3] == "R_sig_over_rs"
    samples = chain.expand()[..., :5]
    assert np.all((samples > low) & (samples < high))
    opts = chain.metadata["systematics"]
    assert opts["prior_min"] == low and opts["prior_max"] == high
    assert opts["offset_truncated"] and opts["offset_cutoff_sigma"] == 1.25
    assert chain.metadata["sampler"]["status"] == "review"
    run(root, "fit", "pull", FIT_SETTINGS+"rsig-prior = r180m\n")
    text = (root/"fit"/"sample.dat").read_text()
    assert "rsig_prior=rs" in text and "fit_bound R_sig_over_rs" in text and "ensemble_check=review" in text
    for option, error in (("prior-fcen-max = 1.1", "fcen within"), ("prior-bh-max = .1", "prior-bh-min"),
                          ("rsig-prior = bad", "rsig-prior"), ("offset-cutoff-sigma = 0", "cutoff-sigma")):
        run(root, "invalid", "fit", FIT_SETTINGS+option+"\n", error=error)
    for option in ("pdf-sparse-rise = 0", "pdf-sparse-max-pairs = -1"):
        run(root, "invalid", "measure", CATALOG_SETTINGS+"[measurement]\n"+option+"\n", error="pdf-sparse")
    print("Embedded fitter, invalid INI and archived pull checks passed", flush=True)


# ==========================================
# Function: check_fd
# Method: Split unequal shape distributions across workers and compare both Cartesian FD fits.
# ==========================================
def check_fd(root):
    rng = np.random.default_rng(610)
    fields = np.linspace(-.001125, .001125, 4)
    for file in range(2):
        path = root/"inputs"/f"sources{file}.dat"
        header, *rows = path.read_text().splitlines()
        groups = np.array_split(rows, len(fields))
        with path.open("w") as stream:
            print(header, file=stream)
            for gf, group in zip(fields, groups):
                noise = rng.normal(0, (.01, .045)[file], (len(group)//2, 2))
                for row, (x, y) in zip(group, rng.permutation(np.vstack([noise, -noise]))):
                    parts = row.split()
                    parts[3:5] = [str(x+1.1*gf), str(y-.9*gf)]
                    parts[8:] = [str(gf), str(-gf)]
                    print(*parts, file=stream)
    settings = CATALOG_SETTINGS.replace("self-calibrate = false", "self-calibrate = true\nselfcal-fd-bins = 4")
    results = []
    for ranks in (2, 3):
        name = f"fd-{ranks}"
        output = run(root, name, "measure", settings, ranks=ranks)
        assert "exact global FD quantiles" in output
        data = np.loadtxt(root/name/"measurement"/"sample_fd_points.dat")
        assert np.all(data[:, -1] == 0)
        results.append(data)
    np.testing.assert_allclose(*results, rtol=1.e-10, atol=1.e-14)
    print("Two- and three-rank FD results agree", flush=True)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="esd-options-") as directory:
        root = Path(directory)
        write_inputs(root/"inputs")
        check_sparse(root)
        check_fit_options(root)
        check_fd(root)
