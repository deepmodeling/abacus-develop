#!/usr/bin/env python3
"""Run a dedicated Autotest fixture and check spectral/DOS/TS output contracts.

Autotest checks scalar references. Additional checks below compare the full DOS
with independent dense-H spectra and exercise expected low-order failures.
Only the Python standard library is needed for ordinary PR runs.
"""
import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def numerical_rows(path, columns):
    result = []
    for line in path.read_text().splitlines():
        try:
            row = [float(x) for x in line.split()]
        except ValueError:
            continue
        if len(row) == columns:
            assert all(math.isfinite(x) for x in row), path
            result.append(row)
    assert result, path
    return result


def validate(case, reference):
    log = (case / 'OUT.autotest/running_scf.log').read_text()
    assert '#SCF IS CONVERGED#' in log, 'SCF did not converge'
    energy = float(re.findall(r'!FINAL_ETOT_IS\s+(\S+)', log)[-1])
    ts = float(re.findall(r'E_entropy\(-TS\)\s+(\S+)', log)[-1])
    assert abs(energy - reference['energy_eV']) < 1e-5, 'energy regression'
    assert abs(ts - reference['entropy_Ry']) < 1e-7, 'TS regression'
    tails = [float(x)*1e-9 for x in re.findall(r'TSRelative Chebyshev Precision:\s+(\S+)E-09', log)]
    assert len(tails) == len(reference['ts_tails']), 'SCF iteration count changed; recompute independent reference'
    for actual, expected in zip(tails, reference['ts_tails']):
        assert math.isfinite(actual) and abs(actual-expected) < 2e-12+2e-5*abs(expected), 'TS tail formula regression'
    if reference['expected'] == 'ts_underestimate':
        assert any(error > 1.2*tail for error, tail in zip(reference['ts_true_relative_errors'], tails))
    if reference['expected'] in ['low_ts', 'ts_underestimate']:
        assert 'under-resolved' in log, 'missing SCF order warning'
    intervals = re.findall(r'New Emax Ry(\S+) ; new Emin (\S+) Ry', log)
    assert len(intervals) == len(reference['scf_intervals_Ry']), 'missing SCF endpoint records'
    for (upper, lower), (true_lower, true_upper) in zip(intervals, reference['scf_intervals_Ry']):
        upper = float(upper)
        lower = float(lower)
        # SCF's legacy endpoint log has six significant digits. Certification
        # exports use full precision and a separate strict 1e-7 Ry tolerance.
        lower_rounding = 0.5*10**(math.floor(math.log10(max(abs(lower), 1e-30)))-5)
        upper_rounding = 0.5*10**(math.floor(math.log10(max(abs(upper), 1e-30)))-5)
        assert lower <= true_lower+lower_rounding+1e-7, 'SCF lower endpoint regression'
        assert upper >= true_upper-upper_rounding-1e-7, 'SCF upper endpoint regression'
    if not reference['dos_spectra']:
        print(case.name+': SCF interval, energy and TS checks passed')
        return
    ks = reference.get('ks', False)
    layout = re.search(r'^\s*out_app_flag\s+(\d+)', (case/'INPUT').read_text(), re.MULTILINE)
    per_step = layout is not None and int(layout.group(1)) == 2
    directory = case / ('OUT.autotest/DOS' if per_step else 'OUT.autotest')
    stem = 'doss1' if ks else 'dos_sdft'
    dosfile = directory / (stem + ('g1' if per_step else '') + '.txt')
    data = numerical_rows(dosfile, 5 if ks else 4)
    # Independently reconstructed last-term differences, expressed in eV^-1.
    # These catch a missing Ry-to-eV conversion without assuming a total-error bound.
    for expected in reference.get('dos_tail_reference', []):
        row = min(data, key=lambda point: abs(point[0]-expected['energy_eV']))
        assert abs(row[0]-expected['energy_eV']) < 0.02, 'DOS tail reference grid mismatch'
        assert abs(row[3]-expected['error_eV_inv']) < 1e-7, 'DOS tail units regression'
    difference = 0.0
    norm = 0.0
    for row in data:
        exact = 0.0
        for spectrum in reference['dos_spectra']:
            sigma = spectrum['sigma_eV']
            for energy, weight in zip(spectrum['energies_eV'], spectrum['weights']):
                exact += weight*math.exp(-0.5*((row[0]-energy)/sigma)**2)/(math.sqrt(2*math.pi)*sigma)
        difference += abs(row[3 if ks else 1]-exact)
        norm += abs(exact)
    error = difference/norm
    if reference['expected'] == 'low_dos':
        assert error > 5e-4, 'negative control no longer under-resolved'
        assert 'NOT TRUSTWORTHY' in dosfile.read_text(), 'missing DOS warning'
    else:
        assert error < 5e-4, 'DOS relative L1 error: {}'.format(error)
    if not ks:
        ranges = re.findall(r'DOS: refreshed spectral interval \[([^,]+), ([^\]]+)\] Ry', log)
        assert ranges, 'missing current-H endpoint refresh'
        lower, upper = map(float, ranges[-1])
        true_lower, true_upper = reference['true_dos_interval_Ry']
        assert lower <= true_lower+1e-7 and upper >= true_upper-1e-7, 'DOS interval misses dense-H spectrum'
    print('{}: DOS L1={:.3g}; energy, TS and interval checks passed'.format(case.name, error))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', required=True, type=Path)
    parser.add_argument('--fixture', required=True, type=Path)
    parser.add_argument('--ranks', required=True, type=int)
    parser.add_argument('--timeout', type=int, default=120)
    args = parser.parse_args()
    fixture = args.fixture.resolve()
    tools = Path(__file__).resolve().parent
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    with tempfile.TemporaryDirectory(prefix='abacus-sdft-fast-') as tmp:
        root = Path(tmp)
        suite = root/'18_SDFT_FAST'
        suite.mkdir()
        case = suite/fixture.name
        shutil.copytree(fixture, case)
        shutil.copytree(fixture.parent/'pseudo', suite/'pseudo')
        shutil.copytree(tools.parent, root/'integrate', ignore=shutil.ignore_patterns('general_info.local', '__pycache__'))
        (suite/'CASES_CPU.txt').write_text(fixture.name+'\n')
        command = ['bash', '../integrate/Autotest.sh', '-a', str(args.binary.resolve()), '-n', str(args.ranks), '-o', '1']
        result = subprocess.run(command, cwd=suite, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, universal_newlines=True, timeout=args.timeout)
        print(result.stdout)
        assert result.returncode == 0, 'Autotest failed'
        validate(case, json.loads((fixture/'reference.json').read_text()))


if __name__ == '__main__':
    main()
