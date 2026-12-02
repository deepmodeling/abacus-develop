"""Check command-line input handling with the zero-step relaxation fixture."""

import subprocess
import sys
import tempfile
from pathlib import Path


def check_cli_parameter_error(binary, work):
    for options in (["-p", "scan", "80"], ["--check-input", "--parameter", "scan", "80"]):
        result = subprocess.run([binary, *options], cwd=work, capture_output=True, text=True)
        if result.returncode != 1 or "-p/--parameter is not supported" not in result.stderr:
            raise AssertionError(f"{options} returned {result.returncode}: {result.stderr}")

if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        check_cli_parameter_error(Path(sys.argv[1]).resolve(), Path(directory))
