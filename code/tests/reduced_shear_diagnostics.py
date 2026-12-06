#!/usr/bin/env python3
"""Test the bounded read-only response export with the real MPI-linked code.

Runs one actual MPI rank. It checks complete small samples, stratified bounded
large samples, exact row identities, deterministic output, unchanged response
results, and atomic-publication failure. No file hashes are generated or checked.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
from pathlib import Path
import shlex
import struct
import subprocess
import tempfile

import numpy as np


LIMIT = 65536


def response_lines(stdout):
    # MPI/UCX may print timestamped startup notices on stdout. Compare every
    # literal probe result/replica line, excluding unrelated runtime notices.
    return '\n'.join(line for line in stdout.splitlines()
                     if line.startswith(('MPI_RANKS=', 'RESULT ', 'REPLICA ')))


def fixture_rows(count, regions, constant_beta):
    index = np.arange(count, dtype=np.float64)
    beta = np.full(count, 0.0004) if constant_beta else 0.0002+0.0006*(index+0.5)/max(count, 1)
    derivative = 0.0004*(1.0+0.7*np.cos(index*0.371))
    measured = np.sin(index*0.213)+0.15*np.cos(index*0.057)+30*derivative
    if count:
        measured[0] = -0.0
        derivative[0] = -0.0
    return np.column_stack((measured, derivative, beta, index % regions)).astype('<f8')


def parse_export(path):
    metadata, body = {}, []
    for line in path.read_text(encoding='utf-8').splitlines():
        if line.startswith('# '):
            key, value = line[2:].split('=', 1)
            metadata[key] = value
        else:
            body.append(line)
    reader = csv.DictReader(io.StringIO('\n'.join(body)), delimiter='\t')
    expected = ['global_index', 'G_t', 'D_t', 'beta', 'lens_index', 'region']
    if reader.fieldnames != expected:
        raise AssertionError(f'Unexpected diagnostic columns: {reader.fieldnames}')
    rows = list(reader)
    indices = np.array([int(row['global_index']) for row in rows], dtype=np.uint64)
    values = np.array([[float(row[key]) for key in expected[1:]] for row in rows],
                      dtype=np.float64).reshape((-1, 5))
    return metadata, indices, values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo', type=Path)
    parser.add_argument('--mpicxx', default='mpicxx')
    parser.add_argument('--mpiexec')
    parser.add_argument('--output-dir', type=Path, default=Path('reduced_shear_diagnostics_results'))
    args = parser.parse_args()
    repo, here, output = args.repo.resolve(), Path(__file__).resolve().parent, args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    checks, failures, results = 0, 0, []

    def check(ok, message):
        nonlocal checks, failures
        checks += 1
        failures += not bool(ok)
        print(f"{'PASS' if ok else 'FAIL'} {message}", flush=True)

    with tempfile.TemporaryDirectory(prefix='response-export-', dir=output) as tmp:
        work = Path(tmp)
        binary = work/'response_probe'
        sources = ['bcg_reduced_shear.cpp', 'bcg_pair_store.cpp', 'bcg_source_moments.cpp', 'bcg_stream.cpp']
        command = shlex.split(args.mpicxx)+['-std=c++17', '-O2', '-Wall', '-Wextra', '-Wpedantic',
            '-I', str(repo/'code/include'), str(here/'reduced_shear_response_probe.cpp')]
        command += [str(repo/'code/src'/name) for name in sources]+['-o', str(binary)]
        build = subprocess.run(command, text=True, capture_output=True, timeout=180)
        (output/'build.txt').write_text(build.stdout+build.stderr)
        if build.returncode:
            print(build.stdout+build.stderr)
            return build.returncode
        prefix = [] if args.mpiexec is None else shlex.split(args.mpiexec)+['-n', '1']
        regions, center = 12, 30.
        edges = np.array([.05, .15, .4, .8])
        last_fixture = None
        for name, count, constant in [('empty', 0, False), ('full_475', 475, False),
                                     ('constant_31', 31, True), ('full_limit', LIMIT, False),
                                     ('sampled_large', 2*LIMIT+41, False)]:
            source = fixture_rows(count, regions, constant)
            fixture = work/(name+'.bin')
            fixture.write_bytes(struct.pack('<QIId4d', count, regions, 0, center, *edges)+source.tobytes())
            last_fixture = fixture
            scratch = work/(name+'-scratch')
            scratch.mkdir()
            export = work/'exports'/name/'response.tsv'
            base = prefix+[str(binary), str(fixture), str(scratch)]
            original = subprocess.run(base, text=True, capture_output=True, timeout=90, env=os.environ)
            exported = subprocess.run(base+[str(export)], text=True, capture_output=True, timeout=90, env=os.environ)
            (output/(name+'.txt')).write_text(exported.stdout+exported.stderr)
            check(original.returncode == 0 and exported.returncode == 0,
                  name+' executes actual MPI-linked code with and without export')
            if original.returncode or exported.returncode:
                continue
            check(response_lines(original.stdout) == response_lines(exported.stdout), name+' leaves status, coefficients and replicas byte-for-byte unchanged')
            metadata, indices, values = parse_export(export)
            wanted = min(count, LIMIT)
            check(metadata['format'] == 'FQ_REDUCED_SHEAR_DIAGNOSTICS_V1'
                  and int(metadata['total_pairs']) == count and int(metadata['sample_count']) == wanted
                  and int(metadata['mpi_ranks']) == 1 and len(indices) == wanted,
                  name+' records exact format and global/sample sizes')
            check(int(metadata['complete_sample']) == int(count <= LIMIT),
                  name+' explicitly distinguishes full data from a bounded subset')
            check(np.array_equal(np.fromstring(metadata['pdf_edges'], sep=' '), edges)
                  and float(metadata['full_fit']) == center and metadata['full_fit_status'] == '0'
                  and all(key in metadata for key in ('kernel_widths', 'H', 'V', 'dH', 'dL', 'status')),
                  name+' preserves fit, PDF edges and response diagnostics in the header')
            check(np.all(indices < count) and (len(indices) < 2 or np.all(indices[1:] > indices[:-1])),
                  name+' keeps unique increasing global indices')
            selected = source[indices.astype(np.int64)]
            expected = np.column_stack((selected[:, :2], selected[:, 2].astype('f4').astype(float),
                                        selected[:, 3], selected[:, 3]))
            check(np.array_equal(values.view(np.uint64), expected.view(np.uint64)),
                  name+' exports the exact stored Gt, Dt, float32 beta and integer lens/region row')
            if count <= LIMIT:
                check(np.array_equal(indices, np.arange(count, dtype=np.uint64)),
                      name+' saves every projected pair when below the limit')
            else:
                # Integer arithmetic mirrors the specified stratum boundaries,
                # independent of the RNG's platform-specific sample choices.
                j = np.arange(LIMIT, dtype=np.uint64)
                quotient, remainder = divmod(count, LIMIT)
                low = quotient*j+(remainder*j)//LIMIT
                high = quotient*(j+1)+(remainder*(j+1))//LIMIT
                check(np.all((indices >= low) & (indices < high)),
                      name+' selects exactly one source index from each global stratum')
                check('not the full' in metadata['sample_note'],
                      name+' labels the subset as insufficient to replace full PDF-SYM data')
            if name == 'full_475':
                check(metadata['status'] == 'too_few' and np.isnan(float(metadata['L1'])),
                      name+' does not manufacture a valid response for the reported 475-pair failure')
            if constant:
                beta = float(np.float32(.0004))
                check(metadata['status'] == 'valid' and metadata['constant_beta'] == '1'
                      and float(metadata['L1']) == beta and float(metadata['L2']) == beta*beta,
                      name+' retains the exact constant-geometry control')
            before = export.read_bytes()
            repeated = subprocess.run(base+[str(export)], text=True, capture_output=True, timeout=90, env=os.environ)
            check(repeated.returncode == 0 and export.read_bytes() == before
                  and response_lines(repeated.stdout) == response_lines(original.stdout),
                  name+' repeats deterministically and atomically replaces the same output')
            check(not list(export.parent.glob('.fq-esd.*')), name+' leaves no staging directory after success')
            results.append(dict(case=name, total_pairs=count, sample_count=wanted,
                                status=metadata['status'], complete_sample=bool(int(metadata['complete_sample'])),
                                output_bytes=len(before)))

        # A failed rename must leave an existing destination directory intact
        # and remove the staged product instead of publishing a partial file.
        if last_fixture is not None:
            destination = work/'must_stay_directory'
            destination.mkdir()
            marker = destination/'keep.txt'
            marker.write_text('existing result must remain\n')
            scratch = work/'failed-export-scratch'
            scratch.mkdir()
            failed = subprocess.run(prefix+[str(binary), str(last_fixture), str(scratch), str(destination)],
                                    text=True, capture_output=True, timeout=90, env=os.environ)
            (output/'failed_publication.txt').write_text(failed.stdout+failed.stderr)
            check(failed.returncode != 0 and marker.read_text() == 'existing result must remain\n'
                  and not list(work.glob('.fq-esd.*')),
                  'failed atomic publication preserves the destination and removes staging files')
    summary = dict(mpi_ranks=1, multi_rank_transport_validated=False, passed_checks=checks-failures,
                   failed_checks=failures, cases=results, sample_limit=LIMIT,
                   explicit_root_array_bound_bytes=f'88*{LIMIT}+16*ranks = {88*LIMIT}+16*ranks',
                   limitations=['No actual user-pair reconstruction from an old snapshot.',
                                'No multi-rank transport was tested by this singleton suite.',
                                'A large-bin diagnostic is a subset, not a replacement for the complete PDF.'])
    (output/'results.json').write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n')
    print(f'FAILURES={failures}', flush=True)
    return int(failures != 0)


if __name__ == '__main__':
    raise SystemExit(main())
