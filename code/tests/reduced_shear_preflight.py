#!/usr/bin/env python3
"""Exercise real catalog measurement, failed-response sidecars and fit preflight.

A synthetic eight-lens catalog produces two bins of 384 nonconstant-beta pairs,
so ESD can be measured while the current response estimator reports too_few.
Diagnostics must preserve the complete measurement bytes and export the actual
failed-bin records. A constant-beta control verifies that valid responses do not
produce failure sidecars. Same-prefix reruns must retain separate, immutable
diagnostic directories with matching snapshot copies. Optional --actual-snapshot
checks a user-supplied file
in place without copying it into the test fixtures. The test performs no
separate file-hash verification; the program retains its native archive
integrity checks.

This is a single-rank integration test, not a repaired response calibration,
a scientific small-scale validation, or an MCMC convergence test.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
from pathlib import Path
import re
import shlex
import struct
import subprocess
import tempfile

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtri

from reduced_shear_catalogs import beta_at, write_lenses


STATUS = ('valid', 'missing', 'invalid_pdf', 'invalid_input', 'too_few',
          'bandwidth_failure', 'weak_response', 'unstable_response')


def snapshot_summary(path):
    """Read sufficient v3 fields for assertions; skip the existing integrity word."""
    data = path.read_bytes()
    header = struct.Struct('<8s4I8d3q3I5d')
    magic, version, center, count, regions, *_ = header.unpack_from(data)
    if magic != b'FQESDMEA' or version != 3 or center != 0:
        raise AssertionError('Expected a version-three BCG measurement')
    weight, = struct.unpack_from('<I', data, header.size)
    at = header.size+4+4*regions+8*(count+1)
    row_type = np.dtype([('radius', '<f8'), ('count', '<i8'),
                         ('tangential', '<f8'), ('cross', '<f8')])
    rows = np.frombuffer(data, dtype=row_type, count=count, offset=at)
    at += rows.nbytes
    replicas = np.frombuffer(data, dtype='<f8', count=2*count*regions, offset=at).reshape(2, count, regions)
    at += replicas.nbytes
    record = np.dtype([('removed', '<i8', regions), ('status', 'u1', (2, regions+1))])
    stats = np.frombuffer(data, dtype=record, count=count, offset=at)
    at += stats.nbytes
    responses = []
    response_header = struct.Struct('<BBq8dI')
    for _ in range(count):
        status, constant, pilot, *values, widths = response_header.unpack_from(data, at)
        at += response_header.size+8*widths+16*regions
        if status >= len(STATUS):
            raise AssertionError('Invalid response status')
        responses.append(dict(status=STATUS[status], constant=bool(constant), pilot=pilot,
                              L1=values[0], L2=values[1], beta_min=values[2], beta_max=values[3]))
    if at+8 != len(data):
        raise AssertionError('Unexpected snapshot length')
    # Select the bins with defined, nonzero production-convention JK variance.
    eligible = []
    for i, row in enumerate(rows):
        removed = stats['removed'][i]
        active = removed > 0
        v = replicas[0, i]
        if not np.isfinite(row['tangential']) or not row['count'] or active.sum() < 2:
            continue
        if weight == 1:
            u = np.sqrt((regions-1)/regions)*(np.mean(v)-v)
        else:
            if not np.isfinite(v[active]).all():
                continue
            n = int(row['count'])
            odds = (n-removed[active].astype(np.longdouble))/removed[active]
            center_value = np.sum((n-removed[active].astype(np.longdouble))/n*(row['tangential']-v[active]))
            u = (odds*(row['tangential']-v[active])-center_value)/np.sqrt(active.sum()*odds)
        variance = float(u@u)
        if np.isfinite(variance) and variance > 0:
            eligible.append(i)
    return dict(rows=rows, replicas=replicas, responses=responses, regions=regions,
                eligible=eligible, raw=data)


def write_sources(inputs, ras, constant=False):
    """48 rows per lens per bin, with symmetric noise and lens-level shifts."""
    chi_lens = 2997.92458*quad(lambda z: 1/np.sqrt(.28*(1+z)**3+.72), 0, .35)[0]
    rng = np.random.default_rng(86193)
    lines = []
    shifts = np.array([[-3., 2.], [-2., -1.], [-1., 3.], [0., -2.],
                       [1., 0.], [2., 4.], [3., -3.], [4., 1.]])
    cross_shifts = np.array([[.002, -.001], [-.001, .002], [.003, .001], [-.002, -.002],
                            [.001, .003], [-.003, -.003], [.004, .002], [-.004, -.001]])
    for lens, lens_ra in enumerate(ras):
        for radial, (low, high) in enumerate(((.65, .85), (1.3, 1.7))):
            for plane in range(2):
                z = .9 if constant else (.8, 1.2)[plane]
                n = 24
                intrinsic = .03*ndtri((np.arange(n)+.5)/n)[rng.permutation(n)]
                cross_noise = .03*ndtri((np.arange(n)+.5)/n)[rng.permutation(n)]
                # Separate the two source planes spatially so no adjacent
                # duplicate-location policy is involved in this fixture.
                radii = low+(high-low)*(2*np.arange(n)+plane+.5)/(2*n)
                ra = lens_ra+np.rad2deg(radii/chi_lens)
                signal = (40., 25.)[radial]+shifts[lens, radial]
                gt = beta_at(z)*signal+intrinsic
                gx = cross_noise+cross_shifts[lens, radial]
                lines.append(np.column_stack((ra, np.zeros(n), np.full(n, z), -gt, -gx,
                                              np.ones(n), np.zeros((n, 4)))))
    np.savetxt(inputs/'sources.dat', np.concatenate(lines), fmt='%.17g',
               header='ra dec zp g1 g2 de h1 h2 gf1 gf2')


def read_sidecar(path):
    metadata, records = {}, []
    for line in path.read_text().splitlines():
        if line.startswith('#'):
            key, separator, value = line[1:].strip().partition('=')
            if separator:
                metadata[key] = value
        elif line:
            records.append(line)
    table = list(csv.DictReader(io.StringIO('\n'.join(records)), delimiter='\t'))
    return metadata, table


def diagnostic_directories(snapshot):
    return set(path for path in snapshot.parent.glob(snapshot.stem+'_response_diagnostics.*') if path.is_dir())


def directory_bytes(directory):
    return {str(path.relative_to(directory)): path.read_bytes()
            for path in directory.rglob('*') if path.is_file()}


def read_manifest(directory):
    metadata, table = {}, []
    for line in (directory/'run.txt').read_text().splitlines():
        if '\t' in line:
            table.append(line)
        else:
            key, separator, value = line.partition('=')
            if separator:
                metadata[key] = value
    return metadata, list(csv.DictReader(io.StringIO('\n'.join(table)), delimiter='\t'))


# ==========================================
# Function: measure_settings
# Method: Configure the minimal source layout and optional response diagnostics.
# ==========================================
def measure_settings(name, diagnostics, response=True):
    return f'''[run]
stage = measure
output-dir = {name}
output = sample.dat
group-entry = list
group-list = inputs/groups.list
shear-list = inputs/shear.list
memory-mb = 64
[measurement]
logm-max = 14.2
r-min = 0.5
r-max = 2
n-r-bins = 2
n-jack = 8
pdf-bins = 8
pdf-sparse-bins = 8
omega-m = 0.28
h = 0.7
reduced-shear-response = {str(response).lower()}
reduced-shear-diagnostics = {str(diagnostics).lower()}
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
'''


# ==========================================
# Function: fit_settings
# Method: Configure a short fit from a specific measurement snapshot.
# ==========================================
def fit_settings(name, snapshot):
    return f'''[run]
stage = fit
output-dir = {name}
output = sample.dat
[fit]
input = {snapshot}
reduced-shear-order = 2
walkers = 12
steps = 12
burn-in = 4
ensembles = 1
profile-draws = 8
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--mpiexec')
    parser.add_argument('--output-dir', type=Path, default=Path('reduced_shear_preflight_results'))
    parser.add_argument('--actual-snapshot', type=Path,
                        help='Optional existing v3 snapshot, read in place; no private data enters repository fixtures')
    args = parser.parse_args()
    executable, output = args.executable.resolve(), args.output_dir.resolve()
    if not executable.is_file():
        parser.error('Executable does not exist')
    output.mkdir(parents=True, exist_ok=True)
    launcher = [] if args.mpiexec is None else shlex.split(args.mpiexec)+['-n', '1']
    command = launcher+[str(executable)]
    checks, failures, events = 0, 0, []

    def check(ok, label):
        nonlocal checks, failures
        ok = bool(ok)
        checks += 1
        failures += not ok
        events.append(dict(check=label, passed=ok))
        print(f'{"PASS" if ok else "FAIL"} {label}', flush=True)

    def check_preflight(completed, summary, label):
        text = completed.stdout+'\n'+completed.stderr
        unavailable = [(i, summary['responses'][i]['status']) for i in summary['eligible']
                       if summary['responses'][i]['status'] != 'valid']
        expected = f'{len(unavailable)}/{len(summary["eligible"])} fitted radial bins'
        check(completed.returncode != 0 and expected in text,
              label+' rejects once with the complete unavailable-bin count')
        reported = [(int(i)-1, state) for i, state in re.findall(
            r'^\s+bin (\d+):[^\n]*status=([a-z_]+)', text, re.MULTILINE)]
        check(reported == unavailable, label+' lists every affected bin and its correct status')
        attempted = any(state != 'missing' for _, state in unavailable)
        check((not attempted or ('Response estimation was attempted' in text
              and 'rerunning only stage=fit cannot repair' in text
              and 'reduced-shear-diagnostics=true' in text)),
              label+' distinguishes failed estimation from a disabled measurement option')
        check('CAMB' not in text and 'Saved fit archives:' not in text,
              label+' stops before model construction or sampling')
        return dict(expected_unavailable=len(unavailable), fitted_bins=len(summary['eligible']),
                    reported_bins=[i+1 for i, _ in unavailable])

    actual_result = None
    with tempfile.TemporaryDirectory(prefix='response-preflight-', dir=output) as temporary:
        work = Path(temporary)
        inputs = work/'inputs'
        inputs.mkdir()
        ras = np.arange(10., 360., 45.)
        write_lenses(inputs, ras)
        write_sources(inputs, ras)
        env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')

        def run(name, settings):
            config = work/(name+'.ini')
            config.write_text(settings)
            completed = subprocess.run(command+[str(config)], cwd=work, env=env,
                                       text=True, capture_output=True, timeout=120)
            (output/(name+'.log')).write_text(completed.stdout+completed.stderr)
            return completed

        snapshots = {}
        first_diagnostic = None
        first_diagnostic_bytes = None
        for name, diagnostics in (('diagnostics-off', False), ('diagnostics-on', True)):
            measured = run(name, measure_settings(name, diagnostics))
            check(measured.returncode == 0, name+' completes actual catalog measurement')
            path = work/name/'measurement/sample_measurement.bin'
            if measured.returncode or not path.is_file():
                continue
            summary = snapshot_summary(path)
            snapshots[name] = (path, summary)
            check(len(summary['rows']) == 2 and np.array_equal(summary['rows']['count'], [384, 384]),
                  name+' retains exactly 384 intended pairs in each radial bin')
            check(summary['eligible'] == [0, 1] and np.isfinite(summary['replicas']).all(),
                  name+' preserves two usable ESD/jackknife bins')
            check([r['status'] for r in summary['responses']] == ['too_few', 'too_few'],
                  name+' preserves both failed response states')
            directories = diagnostic_directories(path)
            check(len(directories) == (1 if diagnostics else 0),
                  name+' creates a unique diagnostic directory only when explicitly requested')
            if diagnostics and len(directories) == 1:
                first_diagnostic = next(iter(directories))
                meta_run, rows_run = read_manifest(first_diagnostic)
                check(meta_run.get('format') == 'FQ_REDUCED_SHEAR_DIAGNOSTIC_RUN_V1'
                      and meta_run.get('complete') == '1'
                      and meta_run.get('snapshot') == 'measurement.bin'
                      and meta_run.get('sample_limit') == '65536'
                      and [(r['bin'], r['pairs'], r['status'], r['sample_file']) for r in rows_run]
                          == [('1', '384', 'too_few', 'bin_1.tsv'), ('2', '384', 'too_few', 'bin_2.tsv')],
                      'failed-bin diagnostic manifest is complete and maps both bins to their samples')
                check((first_diagnostic/'measurement.bin').read_bytes() == summary['raw']
                      and str(first_diagnostic) in measured.stdout,
                      'failed-bin diagnostic run preserves its exact matching snapshot and logs its directory')
                check(len(list(first_diagnostic.glob('bin_*.tsv'))) == 2,
                      'failed-bin diagnostic run contains exactly two requested sidecars')
                for index in (1, 2):
                    sidecar = first_diagnostic/f'bin_{index}.tsv'
                    if not sidecar.is_file():
                        continue
                    meta, table = read_sidecar(sidecar)
                    check(meta.get('format') == 'FQ_REDUCED_SHEAR_DIAGNOSTICS_V1'
                          and meta.get('status') == 'too_few' and meta.get('complete_sample') == '1'
                          and meta.get('total_pairs') == '384' and meta.get('sample_count') == '384',
                          f'bin {index} sidecar declares the complete failed-bin sample')
                    check(len(table) == 384 and [int(row['global_index']) for row in table] == list(range(384)),
                          f'bin {index} sidecar contains each actual projected pair once')
                    values = np.array([[float(row[k]) for k in ('G_t', 'D_t', 'beta')] for row in table])
                    lens = np.array([int(row['lens_index']) for row in table])
                    region = np.array([int(row['region']) for row in table])
                    check(np.isfinite(values).all() and np.all(values[:, 2] > 0)
                          and np.allclose(values[:, 1], values[:, 2], rtol=2e-7, atol=0)
                          and np.array_equal(np.unique(lens), np.arange(8))
                          and np.array_equal(np.bincount(lens), np.full(8, 48))
                          and np.all((region >= 0) & (region < 8)),
                          f'bin {index} sidecar contains calibrated finite values and valid lens/region labels')
                    check(np.isfinite(float(meta['full_fit'])) and len(meta.get('pdf_edges', '').split()) == 8,
                          f'bin {index} sidecar retains the original PDF fit and edges')
                first_diagnostic_bytes = directory_bytes(first_diagnostic)
        if len(snapshots) == 2:
            check(snapshots['diagnostics-off'][1]['raw'] == snapshots['diagnostics-on'][1]['raw'],
                  'diagnostics on/off preserves every measurement byte without hashes')
            snapshot, summary = snapshots['diagnostics-on']
            stopped = run('synthetic-fit-preflight', fit_settings('synthetic-fit', snapshot))
            check_preflight(stopped, summary, 'synthetic two-bin preflight')

        # Reuse the same output prefix with a valid constant-beta catalog.
        # Old diagnostics remain available but must never masquerade as current.
        shared_snapshot = work/'diagnostics-on/measurement/sample_measurement.bin'
        before_valid = diagnostic_directories(shared_snapshot)
        write_sources(inputs, ras, constant=True)
        control = run('same-prefix-constant-beta', measure_settings('diagnostics-on', True))
        check(control.returncode == 0, 'same-prefix constant-beta control measures successfully with diagnostics enabled')
        if control.returncode == 0 and shared_snapshot.is_file():
            constant = snapshot_summary(shared_snapshot)
            check(all(r['status'] == 'valid' and r['constant'] for r in constant['responses']),
                  'constant-beta responses remain valid below 512 pairs')
            after_valid = diagnostic_directories(shared_snapshot)
            added = after_valid-before_valid
            check(len(added) == 1 and before_valid <= after_valid,
                  'same-prefix enabled rerun adds one unique run without removing earlier diagnostics')
            if len(added) == 1:
                current = next(iter(added))
                meta_run, rows_run = read_manifest(current)
                check(meta_run.get('complete') == '1'
                      and [(r['bin'], r['pairs'], r['status'], r['sample_file']) for r in rows_run]
                          == [('1', '384', 'valid', '-'), ('2', '384', 'valid', '-')]
                      and not list(current.glob('bin_*.tsv')),
                      'current valid run maps bins to no sample files and contains no stale failure sidecars')
                check((current/'measurement.bin').read_bytes() == constant['raw']
                      and str(current) in control.stdout
                      and all(str(previous) not in control.stdout for previous in before_valid),
                      'current valid run logs only its new directory and stores its matching snapshot')
            if first_diagnostic is not None:
                check(directory_bytes(first_diagnostic) == first_diagnostic_bytes,
                      'same-prefix valid rerun preserves every earlier failed-run file byte for byte')

            before_off = {directory: directory_bytes(directory) for directory in after_valid}
            # Change the catalog again, now with diagnostics disabled. The main
            # snapshot changes, while both complete prior diagnostic runs stay.
            write_sources(inputs, ras, constant=False)
            disabled = run('same-prefix-diagnostics-off', measure_settings('diagnostics-on', False))
            check(disabled.returncode == 0, 'same-prefix diagnostics-disabled rerun measures successfully')
            check(diagnostic_directories(shared_snapshot) == set(before_off)
                  and all(directory_bytes(directory) == content for directory, content in before_off.items()),
                  'same-prefix disabled rerun creates no directory and preserves all older diagnostic files')
            check('Reduced-shear diagnostic directory:' not in disabled.stdout
                  and 'Completed reduced-shear diagnostic run:' not in disabled.stdout,
                  'disabled rerun does not claim any older diagnostic directory as current')
            if disabled.returncode == 0:
                check(shared_snapshot.read_bytes() != constant['raw'],
                      'same-prefix preservation test also verifies that the current main snapshot really changed')

        # An empty third radial bin has a manifest entry, but no sample file.
        # Existing sources stop below R=1.7; .5--4 with three log bins has
        # exact intended edges .5, 1, 2, 4.
        write_sources(inputs, ras, constant=False)
        empty_settings = measure_settings('empty-third-bin', True).replace(
            'r-max = 2\n', 'r-max = 4\n').replace('n-r-bins = 2\n', 'n-r-bins = 3\n')
        empty_run = run('empty-third-bin', empty_settings)
        check(empty_run.returncode == 0, 'measurement succeeds with an explicitly empty third radial bin')
        empty_snapshot = work/'empty-third-bin/measurement/sample_measurement.bin'
        if empty_run.returncode == 0 and empty_snapshot.is_file():
            empty = snapshot_summary(empty_snapshot)
            check(np.array_equal(empty['rows']['count'], [384, 384, 0])
                  and empty['eligible'] == [0, 1],
                  'empty-bin fixture preserves both populated bins and excludes the empty bin from ESD fitting')
            empty_directories = diagnostic_directories(empty_snapshot)
            check(len(empty_directories) == 1
                  and (next(iter(empty_directories))/'measurement.bin').read_bytes() == empty['raw'],
                  'empty-bin diagnostic run retains its exact three-bin snapshot')
            if len(empty_directories) == 1:
                directory = next(iter(empty_directories))
                meta_run, rows_run = read_manifest(directory)
                check(meta_run.get('complete') == '1'
                      and [(r['bin'], r['pairs'], r['status'], r['sample_file']) for r in rows_run]
                          == [('1', '384', 'too_few', 'bin_1.tsv'),
                              ('2', '384', 'too_few', 'bin_2.tsv'), ('3', '0', 'missing', '-')]
                      and not (directory/'bin_3.tsv').exists(),
                      'empty bin is recorded with zero pairs and no claimed or written sample file')

        # Force the final public snapshot rename to fail without changing input
        # data or directory permissions. The existing target is a directory
        # containing a marker, which a regular archive file cannot replace.
        blocked_snapshot = work/'publication-failure/measurement/sample_measurement.bin'
        blocked_snapshot.mkdir(parents=True)
        marker = blocked_snapshot/'keep.txt'
        marker_value = b'pre-existing output target must remain untouched\n'
        marker.write_bytes(marker_value)
        failed_publish = run('publication-failure', measure_settings('publication-failure', True))
        check(failed_publish.returncode != 0, 'final snapshot publication failure is reported as a failure')
        check(blocked_snapshot.is_dir() and marker.is_file() and marker.read_bytes() == marker_value
              and set(path.name for path in blocked_snapshot.iterdir()) == {'keep.txt'},
              'failed publication leaves the pre-existing target and its marker untouched')
        failed_directories = diagnostic_directories(blocked_snapshot)
        unfinished_ok = len(failed_directories) == 1
        if unfinished_ok:
            directory = next(iter(failed_directories))
            meta_run, rows_run = read_manifest(directory)
            unfinished_ok = meta_run.get('complete') == '0' and not rows_run
        check(unfinished_ok and 'Completed reduced-shear diagnostic run:' not in failed_publish.stdout
              and 'Saved ESD measurement:' not in failed_publish.stdout,
              'publication failure never marks the diagnostic run complete or prints success')
        if len(failed_directories) == 1:
            own_snapshot = next(iter(failed_directories))/'measurement.bin'
            check(own_snapshot.is_file()
                  and np.array_equal(snapshot_summary(own_snapshot)['rows']['count'], [384, 384]),
                  'failed public publication preserves this run own fully serialized diagnostic snapshot')

        invalid = run('invalid-diagnostics-config', measure_settings('invalid-config', True, response=False))
        invalid_text = invalid.stdout+'\n'+invalid.stderr
        check(invalid.returncode != 0 and 'reduced-shear-diagnostics requires reduced-shear-response=true' in invalid_text,
              'diagnostics enabled while response disabled fails with the explicit configuration reason')

        if args.actual_snapshot:
            actual = args.actual_snapshot.resolve()
            before = actual.read_bytes()
            summary = snapshot_summary(actual)
            stopped = run('actual-fit-preflight', fit_settings('actual-fit', actual))
            actual_result = check_preflight(stopped, summary, 'optional existing snapshot preflight')
            check(actual.read_bytes() == before, 'optional existing snapshot is unchanged byte for byte')

    summary = dict(mpi_ranks=1, multi_rank_validated=False, scientific_model_certified=False,
                   no_response_imputed=True, measurement_comparison='direct byte comparison; no hashes',
                   passed_checks=checks-failures, failed_checks=failures, checks=events,
                   optional_existing_snapshot=actual_result)
    (output/'results.json').write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n')
    print(f'FAILURES={failures}', flush=True)
    return int(failures != 0)


if __name__ == '__main__':
    raise SystemExit(main())
