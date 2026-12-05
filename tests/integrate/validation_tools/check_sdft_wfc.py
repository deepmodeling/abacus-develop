#!/usr/bin/env python3
"""Validate PW file records/coefficients and empty MPI groups (not scalar Autotest outputs)."""
import argparse
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import struct
import subprocess
import tempfile


def read_wavefunction(path):
    if path.suffix == '.txt':
        text = path.read_text()
        fields = text.splitlines()[1].split()
        ng, nb = int(fields[6]), int(fields[7])
        records = re.findall(r'< Band (\d+) >\s*\n(.*?)\n< Band \1 >', text, re.S)
        assert len(records) == nb, (path, nb, len(records))
        coefficients = []
        for band, record in records:
            values = [float(x) for x in record.split()]
            assert len(values) == 2 * ng, (path, band, len(values), ng)
            coefficients.append([complex(*values[i:i+2]) for i in range(0, len(values), 2)])
        return nb, ng, coefficients
    records = []
    with path.open('rb') as stream:
        while True:
            marker = stream.read(4)
            if not marker:
                break
            size, = struct.unpack('=i', marker)
            assert size >= 0, (path, size)
            record = stream.read(size)
            assert len(record) == size
            assert stream.read(4) == marker, (path, size)
            records.append(record)
    header = struct.unpack('=ii4dii3d', records[0])
    ng, nb = header[6:8]
    assert len(records[1]) == 72
    assert len(records[2]) == 12 * ng
    assert len(records) == 3 + nb, (path, nb, len(records))
    coefficients = []
    for record in records[3:]:
        assert len(record) == ng * 16
        coefficients.append([complex(real, imag) for real, imag in struct.iter_unpack('=dd', record)])
    return nb, ng, coefficients


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--ranks', type=int, required=True)
    parser.add_argument('--expect-io-failure', action='store_true')
    args = parser.parse_args()
    fixture = args.fixture.resolve()
    with tempfile.TemporaryDirectory(prefix='abacus-sto-wfc-') as scratch:
        run = Path(scratch) / 'wfc_output' / fixture.name
        shutil.copytree(fixture, run)
        shutil.copytree(fixture.parent.parent / 'pseudo', Path(scratch) / 'pseudo')
        if args.expect_io_failure:
            (run / 'OUT.autotest/wf_bg0_ksk1_pw.txt').mkdir(parents=True)
        command = shlex.split(os.environ.get('ABACUS_MPIEXEC', 'mpirun'))
        command += [os.environ.get('ABACUS_MPIEXEC_NUMPROC_FLAG', '-np'), str(args.ranks)]
        command += shlex.split(os.environ.get('ABACUS_MPIEXEC_PREFLAGS', ''))
        command += [str(args.binary.resolve())]
        command += shlex.split(os.environ.get('ABACUS_MPIEXEC_POSTFLAGS', ''))
        result = subprocess.run(command, cwd=run, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=120,
                                env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'))
        if args.expect_io_failure:
            assert result.returncode != 0, result.stdout
            assert 'Cannot open ' in result.stdout and 'wf_bg0_ksk1_pw.txt' in result.stdout, result.stdout
            print('MPI text-write failure reported without deadlock: PASS')
            return
        assert result.returncode == 0, result.stdout[-8000:]
        output = run / 'OUT.autotest'
        files = sorted(output.rglob('wf*_pw.*'))
        assert len(files) == 4 * args.ranks, (files, result.stdout[-4000:])
        count = {'ks': [], 'sto': [], 'shchi': [], 'chiortho': []}
        for path in files:
            kind = next(k for k in count if '_' + k + 'k' in path.name)
            nb, ng, coefficients = read_wavefunction(path)
            assert ng > 0
            count[kind].append(nb)
            assert all(math.isfinite(z.real) and math.isfinite(z.imag) for row in coefficients for z in row)
            if kind == 'sto':
                # seed_sto > 0 gives complex unit phases / sqrt(nbands_sto).
                assert all(abs(abs(z) - 1.0) < 2e-6 for row in coefficients for z in row)
        assert count['ks'] == [4] * args.ranks, count
        for kind in ['sto', 'shchi', 'chiortho']:
            assert sorted(count[kind]) == [0] * (args.ranks - 1) + [1], count
        print(fixture.name + ': text/binary records, finite coefficients, selected rows and empty groups PASS ' + str(count))


if __name__ == '__main__':
    main()
