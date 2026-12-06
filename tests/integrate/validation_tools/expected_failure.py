"""Generic expected-failure driver: run one case directory with the real
executable and assert the exit/status contract.

Autotest treats any nonzero exit as a regression, so expected failures
cannot be expressed there. This driver checks the contract instead of
log text: the exact process exit code, the standard ground-state
convergence marker when required, the session status state when the case
produces one, and the absence (or presence) of the formal products. A
case directory contains the ordinary input files plus an expected.json
schema; feature-specific diagnostics stay human-readable output and are
never asserted here.
"""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


def validate(returncode, running, status, products, expected):
    """Assert the exit/status contract of one expected-failure case."""
    exit_code = expected["exit_code"]
    if returncode != exit_code:
        raise AssertionError("Expected exit {}, got {}".format(exit_code, returncode))
    scf_converged = expected.get("scf_converged", True)
    marker = "#SCF IS CONVERGED#"
    if scf_converged and marker not in running:
        raise AssertionError("Ground-state SCF did not converge")
    if not scf_converged and marker in running:
        raise AssertionError("Ground-state SCF converged unexpectedly")
    status_state = expected.get("status_state")
    if status_state is not None:
        if status is None:
            raise AssertionError("No status file was written")
        wanted = "state " + status_state
        if wanted not in status:
            raise AssertionError("Status file lacks '{}': {}".format(wanted, status))
    if exit_code != 0:
        if products:
            raise AssertionError("Products were written: " + str(products))
    else:
        missing = [name for name in expected.get("products", []) if name not in products]
        if missing:
            raise AssertionError("Expected products are missing: " + str(missing))


def run_case(executable, case_dir, pseudo_dir, timeout):
    expected = json.loads((case_dir / "expected.json").read_text())
    with tempfile.TemporaryDirectory(prefix="abacus-expected-failure-") as scratch:
        work = Path(scratch)
        for name in ("INPUT", "STRU", "KPT", "QFILE"):
            shutil.copy2(case_dir / name, work / name)
        (work / "PP_ORB").mkdir()
        for name in expected["pseudopotentials"]:
            if Path(name).name != name:
                raise ValueError("Pseudopotential must be a basename")
            shutil.copy2(pseudo_dir / name, work / "PP_ORB" / name)
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        result = subprocess.run(
            [str(executable)], cwd=str(work), env=env, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, universal_newlines=True, timeout=timeout,
            check=False,
        )
        out = work / "OUT.autotest"
        warning = (out / "warning.log").read_text()
        running = (out / "running_scf.log").read_text()
        status_path = out / "dfpt.status"
        status = status_path.read_text() if status_path.exists() else None
        products = sorted(path.name for path in out.glob("dyn.q*"))
        try:
            validate(result.returncode, running, status, products, expected)
        except AssertionError as error:
            raise AssertionError(str(error) + "\n" + result.stdout + "\n" + warning)
    print("Verified expected exit {}: {}".format(expected["exit_code"], case_dir.name))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--abacus", required=True, type=Path)
    parser.add_argument("--case-dir", required=True, type=Path)
    parser.add_argument("--pseudo-dir", required=True, type=Path)
    parser.add_argument("--timeout", type=float, default=120)
    args = parser.parse_args()
    run_case(args.abacus.resolve(), args.case_dir.resolve(), args.pseudo_dir.resolve(), args.timeout)


if __name__ == "__main__":
    main()
