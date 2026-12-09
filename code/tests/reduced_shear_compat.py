#!/usr/bin/env python3
"""Check reduced-shear archive modes and genuine legacy measurement compatibility.

Accepts explicit current/legacy repository and binary paths. A short real MCMC
run is solely an integration smoke test; it does not certify convergence. Legacy
fixtures are written by the supplied legacy code, not by editing file checksums.
No separate file-hash verification is generated.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
from pathlib import Path
import shlex
import struct
import subprocess
import sys
import tempfile

import numpy as np


def module_from_file(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("--legacy-repo", type=Path, required=True)
    parser.add_argument("--executable", type=Path)
    parser.add_argument("--legacy-executable", type=Path, required=True)
    parser.add_argument("--mpiexec")
    parser.add_argument("--python-path", default=os.environ.get("FQ_GGLENS_TEST_PYTHON_PATH", ""))
    parser.add_argument("--output-dir", type=Path, default=Path("reduced_shear_compat_results"))
    args = parser.parse_args()
    repo, output = args.repo.resolve(), args.output_dir.resolve()
    executable = (args.executable or repo/"code/esd_bcg_mpi").resolve()
    output.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(repo/"code/script"))
    import esd_archive as current
    from esd_profiles import restore_draws, stellar_profile
    legacy = module_from_file("legacy_archive_fixture", args.legacy_repo.resolve()/"code/script/esd_archive.py")
    fixtures = module_from_file("stage_fixture", repo/"code/tests/stages.py")
    checks, failures = 0, 0
    def check(ok, label):
        nonlocal checks, failures
        checks += 1
        failures += not ok
        print(f"{'PASS' if ok else 'FAIL'} {label}", flush=True)
    launcher = [] if args.mpiexec is None else shlex.split(args.mpiexec)+["-n", "1"]
    with tempfile.TemporaryDirectory(prefix="rs-compatibility-", dir=output) as temporary:
        work = Path(temporary)
        chain = np.arange(144, dtype=float).reshape((1, 2, 12, 6))
        diagnostics = np.array([[.4, 1., 2., 3., 4., np.nan]])
        context = dict(measurement_id=123, measurement_path=work/"measurement.bin", title="", burn_in=4,
                       seed=42, jackknife_weight=0)
        for order in (0, 1, 2):
            components = np.arange((3 if order else 2)*2*2, dtype="<f8").reshape((-1, 2, 2))
            curve = current.CurveArchive(2, np.empty(0), np.array([0, 1], dtype="<u4"),
                                          np.array([0, 1], dtype="<u4"), 1, components)
            metadata = dict(order=order, max_kappa=.2, max_tail=.001, method="test-metadata")
            destination = work/"fit"/f"order{order}"
            current.save_fit(destination, chain, diagnostics, curve, dict(context, reduced_shear=metadata))
            loaded, curves = current.load_fit(destination)
            check(loaded.version == 4 and loaded.metadata["reduced_shear"] == metadata,
                  f"archive v4 preserves order {order} and its domain settings")
            check(np.array_equal(loaded.expand(), chain) and np.array_equal(curves.components, components),
                  f"archive order {order} preserves chain and all model components")
            radius, restored, _ = restore_draws(curves, [1., 2.], 4.)
            expected = stellar_profile(radius, 4.)[:, None]+components.sum(axis=0)
            check(np.allclose(restored[:, :, -1], expected.T, rtol=0, atol=1e-14),
                  f"restored total includes the saved correction for order {order}")
        old_curves = legacy.CurveArchive(2, np.empty(0), np.array([0, 1], dtype="<u4"),
                                        np.array([0, 1], dtype="<u4"), 1, np.arange(8., dtype="<f8").reshape(2, 2, 2))
        old_fit = work/"fit"/"legacy3"
        legacy.save_fit(old_fit, chain, diagnostics, old_curves, context)
        loaded, curves = current.load_fit(old_fit)
        check(loaded.version == 3 and loaded.metadata["reduced_shear"]["order"] == 0,
              "genuine legacy v3 fit archive is explicitly historical order zero")
        check(np.array_equal(loaded.expand(), chain) and np.array_equal(curves.components, old_curves.components),
              "legacy v3 fit archive preserves its original chain and curves")

        fixtures.write_inputs(work/"inputs")
        old_config = work/"legacy-measure.ini"
        old_config.write_text("[run]\nstage = measure\noutput-dir = legacy-measure\noutput = sample.dat\n"
                              + fixtures.CATALOG_SETTINGS.split("[external_columns]", 1)[0]
                              + """[external_columns]
ra = 1
dec = 2
zp = 3
[calibration]
self-calibrate = false
[cuts]
snrlow = -9999
starcut = -9999
chi2-thresh = -9999
imaxcut = -9999
jmaxcut = -9999
""")
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                   MPLCONFIGDIR=str(work/"matplotlib"))
        old = subprocess.run(launcher+[str(args.legacy_executable.resolve()), str(old_config)], cwd=work,
                             env=env, capture_output=True, text=True, timeout=120)
        (output/"legacy-measure.txt").write_text(old.stdout+old.stderr)
        check(old.returncode == 0, "legacy binary creates a genuine measurement fixture")
        snapshot = work/"legacy-measure/measurement/sample_measurement.bin"
        check(struct.unpack_from("<I", snapshot.read_bytes(), 8)[0] == 2,
              "compatibility fixture is a version-two measurement")
        settings = f"""[run]
stage = fit
output-dir = legacy-refit
output = sample.dat
[fit]
input = {snapshot}
walkers = 12
steps = 12
burn-in = 4
ensembles = 1
profile-draws = 8
python-path = {args.python_path}
"""
        def run(name, text, *options):
            ini = work/(name+".ini")
            ini.write_text(text)
            completed = subprocess.run(launcher+[str(executable), *options, str(ini)], cwd=work, env=env,
                                       capture_output=True, text=True, timeout=180)
            (output/(name+".txt")).write_text(completed.stdout+completed.stderr)
            return completed
        for order in (1, 2):
            failed = run(f"old-v2-order{order}", settings+f"reduced-shear-order = {order}\n")
            check(failed.returncode != 0 and "Missing responses" in failed.stderr and "stage=measure" in failed.stderr
                  and "reduced-shear-order=0" in failed.stderr,
                  f"old v2 measurement with order {order} explicitly asks for remeasurement")
        for name, option in (("bad-order", "reduced-shear-order = 3"),
                             ("bad-kappa", "reduced-shear-max-kappa = 0"),
                             ("bad-tail", "reduced-shear-max-tail = 0")):
            failed = run(name, settings+option+"\n")
            check(failed.returncode != 0 and "reduced-shear" in failed.stderr,
                  name+" rejects its invalid configuration")
        accepted = run("old-v2-order0", settings+"reduced-shear-order = 0\n")
        check(accepted.returncode == 0, "explicit order zero fits the genuine old v2 measurement")
        if accepted.returncode == 0:
            fitted, curves = current.load_fit(work/"legacy-refit/fit/sample")
            check(fitted.metadata["reduced_shear"]["order"] == 0 and curves.components.shape[0] == 2,
                  "historical fit stores order zero and two original profile terms")
            pulled = run("legacy-pull-new-settings", settings+"reduced-shear-order = 2\nreduced-shear-max-kappa = 0.1\n",
                         "--stage", "pull")
            check(pulled.returncode == 0 and (work/"legacy-refit/sample.dat").is_file(),
                  "pull restores archived order zero despite the current order-two configuration")
            check("CAMB" not in pulled.stdout, "historical pull uses saved curves without refitting")
        summary = dict(mpi_ranks=1, multi_rank_validated=False, short_chain_is_smoke_only=True,
                       passed_checks=checks-failures, failed_checks=failures)
        (output/"results.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(f"FAILURES={failures}", flush=True)
    return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
