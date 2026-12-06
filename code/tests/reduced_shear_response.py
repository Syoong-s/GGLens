#!/usr/bin/env python3
"""Compile the real MPI response implementation and test analytic mixtures.

This small deterministic suite isolates geometry calibration from the PDF
search. Gaussian quantiles approximate known population densities. The signed-D
stress case is allowed to fail its information guard, but never to be clipped.
No file hashes are generated or checked. Runs exactly one actual MPI rank.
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
from scipy.special import ndtri

from reduced_shear_population import pdf_edges, response


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("--mpicxx", default="mpicxx")
    parser.add_argument("--mpiexec")
    parser.add_argument("--output-dir", type=Path, default=Path("reduced_shear_response_results"))
    args = parser.parse_args()
    root, here, output = args.repo.resolve(), Path(__file__).resolve().parent, args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    cases = [
        ("constant_beta", [.5, .5], [2e-4, 2e-4], [1., 2.], [.2, .6]),
        ("same_noise_geometry_mixture", [.5, .5], [1e-4, 5e-4], [1., 1.], [.3, .3]),
        ("noise_correlated_with_geometry", [.7, .3], [1e-4, 5e-4], [.8, 1.5], [.2, .5]),
        ("signed_D_near_cancellation", [.5, .5], [1e-4, 5e-4], [1., -.18], [.3, .3]),
        ("narrow_component_stress", [.1, .9], [1e-4, 5e-4], [1., 1.], [1e-5, 1.]),
    ]
    results, failures, checks = [], 0, 0
    def check(ok, message):
        nonlocal failures, checks
        checks += 1
        failures += not ok
        print(f"{'PASS' if ok else 'FAIL'} {message}", flush=True)
    with tempfile.TemporaryDirectory(prefix="response-test-", dir=output) as temporary:
        work = Path(temporary)
        binary = work/"response_probe"
        sources = ["bcg_reduced_shear.cpp", "bcg_pair_store.cpp", "bcg_source_moments.cpp", "bcg_stream.cpp"]
        build_command = shlex.split(args.mpicxx)+["-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic",
            "-I", str(root/"code/include"), str(here/"reduced_shear_response_probe.cpp")]
        build_command += [str(root/"code/src"/name) for name in sources]+["-o", str(binary)]
        built = subprocess.run(build_command, capture_output=True, text=True, timeout=180)
        (output/"build.txt").write_text(built.stdout+built.stderr)
        if built.returncode:
            print(built.stdout+built.stderr)
            return built.returncode
        for name, p, beta, gain, sigma in cases:
            p, beta, gain, sigma = map(np.asarray, (p, beta, gain, sigma))
            d, center, regions, count = beta*gain, 30., 12, 200000
            edges = pdf_edges(p, center*d, sigma)
            expected = response(p, beta.astype("f4").astype(float), d, np.zeros_like(d), sigma, edges)
            rows = []
            for probability, geometry, dd, noise in zip(p, beta, d, sigma):
                n = int(round(count*probability))
                quantile = ndtri((np.arange(n)+.5)/n)*noise
                rows.append(np.column_stack((center*dd+quantile, np.full(n, dd),
                                             np.full(n, geometry), np.arange(n)%regions)))
            rows = np.concatenate(rows)
            rng = np.random.default_rng(17831)
            rows = rows[rng.permutation(len(rows))]
            fixture = work/(name+".bin")
            fixture.write_bytes(struct.pack("<QIId4d", len(rows), regions, 0, center, *edges[1:-1])
                                +rows.astype("<f8").tobytes())
            scratch = work/(name+"-scratch")
            scratch.mkdir()
            command = ([] if args.mpiexec is None else shlex.split(args.mpiexec)+["-n", "1"])
            command += [str(binary), str(fixture), str(scratch)]
            completed = subprocess.run(command, text=True, capture_output=True, timeout=90, env=os.environ)
            (output/(name+".txt")).write_text(completed.stdout+completed.stderr)
            check(completed.returncode == 0, name+" runs the actual MPI-linked response estimator")
            if completed.returncode:
                continue
            record = next(line for line in completed.stdout.splitlines() if line.startswith("RESULT "))
            actual = {key: float(value) for key, value in (item.split("=") for item in record.split()[1:])}
            numeric = np.array([actual["beta1"], actual["beta2"]])
            item = dict(name=name, expected=expected.tolist(), actual=actual,
                        relative_error=(numeric/expected-1).tolist())
            results.append(item)
            print(f"RESULT {name} status={actual['status']:g} expected={expected} actual={numeric} "
                  f"relative_error={numeric/expected-1}", flush=True)
            if name == "constant_beta":
                check(actual["status"] == 0 and actual["constant_beta"] == 1,
                      name+" uses its exact geometric identity")
                check(np.array_equal(numeric, np.array([float(np.float32(beta[0])), float(np.float32(beta[0]))**2])),
                      name+" coefficients equal beta and beta squared without kernel noise")
            elif name == "signed_D_near_cancellation":
                check(np.all(numeric < 0), name+" retains negative response coefficients")
                check(actual["status"] in (0, 6, 7), name+" is explicitly accepted or marked weak/unstable")
            else:
                check(actual["status"] == 0, name+" passes finite-response diagnostics")
                check(np.max(np.abs(numeric/expected-1)) < .05,
                      name+" agrees with the independent population response within 5 percent")
            replicas = [list(map(float, line.split()[2:])) for line in completed.stdout.splitlines()
                        if line.startswith("REPLICA ")]
            check(len(replicas) == regions, name+" preserves one response replica per region")
    for item in results:
        item["actual"] = {key: (value if np.isfinite(value) else None) for key, value in item["actual"].items()}
    summary = dict(mpi_ranks=1, multi_rank_validated=False, passed_checks=checks-failures,
                   failed_checks=failures, cases=results)
    (output/"results.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    print(f"FAILURES={failures}", flush=True)
    return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
