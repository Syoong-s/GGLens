#!/usr/bin/env python3
"""Run actual catalog -> pairing -> PDF-SYM under controlled reduced shear.

Every injection reuses exactly the same symmetric source-noise realization as
its unreduced baseline. Only a single narrow radial bin and one lens redshift
are used, so this validates the measurement response, not a full halo model or
an astrophysical source population. No file hashes are generated or checked.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shlex
import struct
import subprocess
import tempfile

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtri


# ==========================================
# Function: beta_at
# Method: Integrate the distance and derive the critical-density prefactor from SI and IAU constants.
# ==========================================
def beta_at(source_z, lens_z=.35):
    light_speed = 299792458
    mpc_in_meters = 3.0856775814913673e22
    solar_gm = 1.3271244e20
    prefactor = light_speed**2 * mpc_in_meters / (4*np.pi*solar_gm)

    def chi(redshift):
        return light_speed/1.e5 * quad(lambda z: 1/np.sqrt(.28*(1+z)**3+.72), 0., redshift,
                                      epsabs=1e-11, epsrel=1e-12)[0]
    lens, source = chi(lens_z), chi(source_z)
    return 1e12*lens*(source-lens)*(1+lens_z)/(prefactor*source)


def read_measurement(path):
    data = path.read_bytes()
    header = struct.Struct("<8s4I8d3q3I5d")
    magic, version, center, n, regions, *_ = header.unpack_from(data)
    if (magic, version, center, n) != (b"FQESDMEA", 3, 0, 1):
        raise AssertionError("Unexpected measurement schema/dimensions")
    offset = header.size+4+4*regions+8*(n+1)
    radius, count, measured, cross = struct.unpack_from("<dqdd", data, offset)
    offset += 32*n
    replicas = np.frombuffer(data, dtype="<f8", count=2*n*regions, offset=offset).copy()
    offset += 8*2*n*regions
    offset += n*(8*regions+2*(regions+1))
    status, constant, pilot, *values, widths = struct.unpack_from("<BBq8dI", data, offset)
    response = dict(zip(("L1", "L2", "beta_min", "beta_max", "information", "noise_information",
                         "bandwidth_change", "response_change"), values))
    response.update(status=status, constant=constant, pilot=pilot, bandwidth_count=widths)
    return dict(radius=radius, count=count, measured=measured, cross=cross,
                response=response, replicas=replicas)


def write_lenses(inputs, ras):
    (inputs/"groups.list").write_text("# group_cat galaxy_cat member_cat\n1\ngroups.dat\ngalaxies.dat\nmembers.dat\n")
    (inputs/"shear.list").write_text("sources.dat\n")
    groups, galaxies, members = [], [], []
    for index, ra in enumerate(ras, 1):
        groups.append(f"{index} 1 0 0 0.35 13.5")
        galaxies.append(f"{index} {ra:.17g} 0 0 0 1 0 0 0 11 0 0 0 0 1")
        members.append(f"{index} {index} 1")
    for name, rows in (("groups", groups), ("galaxies", galaxies), ("members", members)):
        (inputs/(name+".dat")).write_text("\n".join(rows)+"\n")


def source_rows(ras, probability, zs, gain, noise_sigma):
    count = 8192
    counts = [2*round(count*p/2) for p in probability[:-1]]
    counts.append(count-sum(counts))
    rows = []
    # Quantiles eliminate ordinary shape-noise shifts while leaving the real
    # finite histogram/search implementation intact. Independent permutation
    # gives a non-ordered spatial assignment without changing each multiset.
    rng = np.random.default_rng(28411)
    for lens_ra in ras:
        for n, redshift, de, sigma in zip(counts, zs, gain, noise_sigma):
            noise = sigma*ndtri((np.arange(n)+.5)/n)
            noise = noise[rng.permutation(n)]
            cross = sigma*ndtri((np.arange(n)+.5)/n)[rng.permutation(n)]
            ra = lens_ra+np.rad2deg((.95+.1*np.arange(n)/n)/1000.)
            geometry = beta_at(redshift)
            rows.append(np.column_stack((ra, np.full(n, redshift), np.full(n, de),
                                         np.full(n, geometry), noise, cross)))
    return np.concatenate(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--mpiexec")
    parser.add_argument("--output-dir", type=Path, default=Path("reduced_shear_catalog_results"))
    args = parser.parse_args()
    executable, output = args.executable.resolve(), args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    checks, failures, results = 0, 0, []
    def check(ok, label):
        nonlocal checks, failures
        checks += 1
        failures += not ok
        print(f"{'PASS' if ok else 'FAIL'} {label}", flush=True)
    command = ([] if args.mpiexec is None else shlex.split(args.mpiexec)+["-n", "1"])+[str(executable)]
    with tempfile.TemporaryDirectory(prefix="reduced-catalog-", dir=output) as temporary:
        work = Path(temporary)
        inputs = work/"inputs"
        inputs.mkdir()
        ras = np.arange(10., 360., 45.)
        write_lenses(inputs, ras)
        cases = [
            ("constant_beta", [1.], [.9], [1.], [.03]),
            ("same_noise_geometry_mixture", [.5, .5], [.6, 1.2], [1., 1.], [.03, .03]),
            ("noise_correlated_with_geometry", [.7, .3], [.6, 1.2], [.8, 1.5], [.02, .05]),
        ]
        for name, probability, zs, gain, noise in cases:
            rows = source_rows(ras, probability, zs, gain, noise)
            ra, redshift, de, geometry, intrinsic, cross_noise = rows.T
            baseline = None
            for kappa in (0., .05, .1, .2):
                surface = kappa/np.max(geometry)
                tangential = 30.*geometry*de/(1-geometry*surface)+intrinsic
                catalog = np.column_stack((ra, np.zeros(len(rows)), redshift, -tangential, -cross_noise,
                                           de, np.zeros((len(rows), 4))))
                np.savetxt(inputs/"sources.dat", catalog, fmt="%.17g",
                           header="ra dec zp g1 g2 de h1 h2 gf1 gf2")
                run_name = f"{name}-{kappa:.2f}"
                settings = f"""[run]
stage = measure
output-dir = {run_name}
output = sample.dat
group-entry = list
group-list = inputs/groups.list
shear-list = inputs/shear.list
memory-mb = 64
[measurement]
logm-max = 14.2
reduced-shear-response = true
r-min = 0.5
r-max = 1.5
n-r-bins = 1
n-jack = 8
omega-m = 0.28
h = 0.7
[external_columns]
ext-ra = `ra`
ext-dec = `dec`
ext-zp = `zp`
[shear_columns]
int-g1 = `g1`
int-g2 = `g2`
int-de = `de`
int-h1 = `h1`
int-h2 = `h2`
int-gf1 = `gf1`
int-gf2 = `gf2`
[calibration]
self-calibrate = false
"""
                config = work/(run_name+".ini")
                config.write_text(settings)
                completed = subprocess.run(command+[str(config)], cwd=work, capture_output=True,
                                           text=True, timeout=120, env=dict(os.environ, OMP_NUM_THREADS="1"))
                (output/(run_name+".txt")).write_text(completed.stdout+completed.stderr)
                check(completed.returncode == 0, run_name+" runs actual catalog measurement")
                if completed.returncode:
                    continue
                measured = read_measurement(work/run_name/"measurement/sample_measurement.bin")
                check(measured["count"] == len(rows) and np.isfinite(measured["measured"]),
                      run_name+" retains all intended pairs and a finite PDF estimate")
                check(measured["response"]["status"] == 0, run_name+" has valid saved response")
                if kappa == 0:
                    baseline = measured
                    check(abs(measured["measured"]-30.) < .15, run_name+" recovers the symmetric baseline")
                    if name == "constant_beta":
                        check(measured["response"]["L1"] == float(np.float32(geometry[0])),
                              "measured beta agrees with the independent SI/IAU calculation at stored precision")
                        disabled = run_name+"-off"
                        config.write_text(settings.replace(run_name, disabled).replace(
                            "reduced-shear-response = true", "reduced-shear-response = false"))
                        off_run = subprocess.run(command+[str(config)], cwd=work, capture_output=True,
                                                 text=True, timeout=120, env=os.environ)
                        (output/(disabled+".txt")).write_text(off_run.stdout+off_run.stderr)
                        check(off_run.returncode == 0, "disabling response still measures ESD")
                        off = read_measurement(work/disabled/"measurement/sample_measurement.bin")
                        unchanged = (off["measured"] == measured["measured"] and off["cross"] == measured["cross"]
                                     and np.array_equal(off["replicas"], measured["replicas"], equal_nan=True))
                        check(unchanged and off["response"]["status"] == 1,
                              "response on/off preserves original data and every ESD jackknife replica")
                elif baseline is not None:
                    r = measured["response"]
                    shift = measured["measured"]-baseline["measured"]
                    prediction1 = 30*r["L1"]*surface
                    prediction2 = prediction1+30*r["L2"]*surface**2
                    result = dict(name=name, kappa_max=kappa, surface_density=surface,
                                  baseline=baseline["measured"], measured=measured["measured"],
                                  observed_shift=shift, first_order_shift=prediction1, second_order_shift=prediction2,
                                  second_order_minus_observed_over_delta_sigma=(prediction2-shift)/30,
                                  response={key: (float(value) if np.isfinite(value) else None)
                                            for key, value in r.items()})
                    results.append(result)
                    print(f"RESULT {run_name} d0={baseline['measured']:.9g} d={measured['measured']:.9g} "
                          f"shift={shift:.9g} pred1={prediction1:.9g} pred2={prediction2:.9g} "
                          f"(pred2-shift)/DeltaSigma={(prediction2-shift)/30:+.4%}", flush=True)
                    check(abs(prediction2-shift)/30 < .015,
                          run_name+" second-order moment prediction within 1.5 percent of injected DeltaSigma")
        summary = dict(mpi_ranks=1, multi_rank_validated=False, symmetric_noise=True,
                       passed_checks=checks-failures, failed_checks=failures, cases=results)
        (output/"results.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    print(f"FAILURES={failures}", flush=True)
    return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
