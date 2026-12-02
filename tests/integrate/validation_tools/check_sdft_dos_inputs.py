#!/usr/bin/env python3
"""Check expected DOS INPUT failures; these cannot be scalar Autotest cases."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', required=True, type=Path)
    parser.add_argument('--fixtures', required=True, type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve()
    for fixture in sorted(args.fixtures.iterdir()):
        if not fixture.is_dir():
            continue
        with tempfile.TemporaryDirectory(prefix='abacus-dos-input-') as directory:
            shutil.copytree(fixture, directory, dirs_exist_ok=True)
            result = subprocess.run(
                [str(binary), '--check-input'], cwd=directory,
                env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'),
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, timeout=20)
            accepted = 'INPUT parameters have been successfully checked!' in result.stdout
            if fixture.name == 'valid':
                assert result.returncode == 0 and accepted, result.stdout
            else:
                assert not accepted, result.stdout
                assert "Invalid INPUT parameter '{}'".format(fixture.name.split("__")[0]) in result.stdout, result.stdout
            print(fixture.name + ': expected INPUT behavior confirmed')


if __name__ == '__main__':
    main()
