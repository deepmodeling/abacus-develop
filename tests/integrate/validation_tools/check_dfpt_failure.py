"""Verify expected DFPT outer failures using the real executable.

Autotest treats any nonzero exit as a regression. This driver instead checks
the expected exit, converged GS, precise response diagnostic and fresh output.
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


FAILURE = re.compile(
    r"DFPT response failure: stage=(\w+) q_index=(\d+)"
    r"(?: atom=(\d+))? direction=([xyz]) iterations=(\d+) limit=(\d+)"
    r" residual=(\S+) threshold=(\S+) q_direct=\(([^)]+)\)"
)


INNER_FAILURE = re.compile(
    r"DFPT response failure: stage=(\w+) q_index=(\d+) q_direct=\(([^)]+)\)"
    r" direction=([xyz]) k_index=(\d+) band_index=(\d+)(?: atom=(\d+))?"
    r" reason=(\w+) iterations=(\d+) limit=(\d+) residual=(\S+) threshold=(\S+)\. Stopping"
)


def validate_inner_text(stdout, warning, expected):
    for label, text in (("stdout", stdout), ("warning.log", warning)):
        matches = INNER_FAILURE.findall(text)
        if len(matches) != 1:
            raise AssertionError("Expected exactly one inner failure in " + label)
        stage, qi, q, direction, ik, ib, atom, reason, iterations, limit, residual, threshold = matches[0]
        if stage != expected["stage"] or int(qi) != expected["q_index"]:
            raise AssertionError("Wrong inner response task")
        if [float(component) for component in q.split(",")] != expected["q_direct"]:
            raise AssertionError("Wrong physical q in inner failure")
        if direction != "x" or ik != "0" or ib != "0":
            raise AssertionError("Did not stop at the first failed inner task")
        if reason != "IterationLimit" or int(iterations) != 1 or int(limit) != 1:
            raise AssertionError("Wrong inner failure reason or budget")
        value, tolerance = float(residual), float(threshold)
        if not math.isfinite(value) or not math.isfinite(tolerance) or tolerance <= 0 or value < tolerance:
            raise AssertionError("Invalid inner residual evidence")
    if "DFPT mix iter=" in stdout:
        raise AssertionError("Outer iteration continued after inner failure")


def validate_failure(returncode, stdout, warning, running, products, expected):
    """Reject unrelated exits, successful results and ambiguous diagnostics."""
    if returncode != 1:
        raise AssertionError("Expected exit 1, got {}".format(returncode))
    if "#SCF IS CONVERGED#" not in running:
        raise AssertionError("Ground-state SCF did not converge")
    if expected.get("kind") == "linear":
        validate_inner_text(stdout, warning, expected)
    else:
        for label, text in (("stdout", stdout), ("warning.log", warning)):
            matches = FAILURE.findall(text)
            if len(matches) != 1:
                raise AssertionError("Expected exactly one response failure in " + label)
            stage, qi, atom, direction, iterations, limit, residual, threshold, q = matches[0]
            if stage != expected["stage"] or int(qi) != expected["q_index"]:
                raise AssertionError("Failure occurred in the wrong response task")
            if direction != "x" or (stage == "displacement" and atom != "1"):
                raise AssertionError("The first failed response was not stopped")
            if int(iterations) != expected["iterations"] or int(limit) != expected["limit"]:
                raise AssertionError("Unexpected iteration budget")
            value, tolerance = float(residual), float(threshold)
            if not math.isfinite(value) or not math.isfinite(tolerance):
                raise AssertionError("Expected a finite iteration-limit residual")
            if tolerance <= 0 or value < tolerance:
                raise AssertionError("The reported response already met its threshold")
            if [float(component) for component in q.split(",")] != expected["q_direct"]:
                raise AssertionError("Wrong physical q in failure diagnostic")
        trace = r"DFPT mix iter=" if expected["stage"] == "displacement" else None
        if trace and len(re.findall(trace, stdout)) != expected["iterations"]:
            raise AssertionError("Response solves were repeated after exhausting the budget")
    for marker in ("DFPT phonon frequencies at q #", "DFPT dielectric tensor (epsilon_inf):",
                   "DFPT Born effective charge atom", "DFPT LO-TO corrected frequencies"):
        if marker in stdout:
            raise AssertionError("Formal results were printed after response failure")
    if products:
        raise AssertionError("Dynamical matrices were written: " + str(products))


def run_case(executable, fixture, pseudo_dir, timeout):
    expected = json.loads((fixture / "expected.json").read_text())
    with tempfile.TemporaryDirectory(prefix="abacus-dfpt-failure-") as scratch:
        work = Path(scratch)
        for name in ("INPUT", "STRU", "KPT", "QFILE"):
            shutil.copy2(fixture / name, work / name)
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
        try:
            validate_failure(result.returncode, result.stdout, warning, running,
                             sorted(path.name for path in out.glob("dyn.q*")), expected)
        except AssertionError as error:
            raise AssertionError(str(error) + "\n" + result.stdout + "\n" + warning)
    print("Verified expected DFPT failure: " + fixture.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--abacus", required=True, type=Path)
    parser.add_argument("--fixture", required=True, type=Path)
    parser.add_argument("--pseudo-dir", required=True, type=Path)
    parser.add_argument("--timeout", type=float, default=120)
    args = parser.parse_args()
    run_case(args.abacus.resolve(), args.fixture.resolve(), args.pseudo_dir.resolve(), args.timeout)


if __name__ == "__main__":
    main()
