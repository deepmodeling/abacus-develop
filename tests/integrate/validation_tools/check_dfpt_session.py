"""Audit a successful DFPT run followed by failure in the same output suffix."""

import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from check_dfpt_failure import validate_failure


def parse_status(text):
    lines = text.splitlines()
    if len(lines) < 4 or lines[0] != "ABACUS DFPT session 1":
        raise AssertionError("Missing or unsupported DFPT status header")
    fields = [line.split() for line in lines[1:]]
    if (fields[0][:1] != ["run_id"] or len(fields[0]) != 2 or
            not re.fullmatch(r"\.dfpt-run-[A-Za-z0-9]+", fields[0][1])):
        raise AssertionError("Invalid run identity")
    if fields[1] not in [["state", state] for state in ("Running", "Verified", "Failed", "Complete")]:
        raise AssertionError("Invalid run state")
    if fields[2][:1] != ["product_count"] or len(fields[2]) != 2:
        raise AssertionError("Missing product count")
    count = int(fields[2][1])
    products = fields[3:]
    if count < 0 or len(products) != count:
        raise AssertionError("Incomplete product list")
    names = []
    for row in products:
        if len(row) != 2 or row[0] != "product" or not re.fullmatch(r"dyn\.q[0-9]+", row[1]):
            raise AssertionError("Invalid product path")
        names.append(row[1])
    if len(set(names)) != len(names) or (fields[1][1] != "Complete" and names):
        raise AssertionError("Invalid product ownership")
    return dict(run_id=fields[0][1], state=fields[1][1], products=names)


def require_complete(text, current_run_id, actual_products):
    status = parse_status(text)
    if status["state"] != "Complete" or status["run_id"] != current_run_id:
        raise AssertionError("No completion for the current invocation")
    if sorted(status["products"]) != sorted(actual_products):
        raise AssertionError("Current product set differs from completion manifest")
    return status


def run_case(executable, fixtures, pseudo_dir, mode):
    import json
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="abacus-dfpt-session-") as scratch:
        work = Path(scratch)
        (work / "PP_ORB").mkdir()
        expected = json.loads((fixtures / "session_success/expected.json").read_text())
        for name in expected["pseudopotentials"]:
            if Path(name).name != name:
                raise AssertionError("Unsafe pseudopotential name")
            shutil.copy2(pseudo_dir / name, work / "PP_ORB" / name)

        def calculate(name):
            for filename in ("INPUT", "KPT", "STRU", "QFILE"):
                shutil.copy2(fixtures / name / filename, work / filename)
            return subprocess.run([str(executable)], cwd=str(work), env=env, text=True,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)

        out = work / "OUT.autotest"
        if mode == "foreign":
            out.mkdir()
            foreign = out / "dyn.q0"
            foreign.write_text("user-owned data\n")
            result = calculate("session_success")
            assert result.returncode == 1, result.stdout
            assert "ownership" in result.stdout, result.stdout
            assert foreign.read_text() == "user-owned data\n"
            assert parse_status((out / "dfpt.status").read_text())["state"] == "Failed"
            print("Verified foreign-file protection")
            return

        success = calculate("session_success")
        assert success.returncode == 0, success.stdout
        match = re.search(r"DFPT run_id=(\S+) state=Running", success.stdout)
        assert match, success.stdout
        old_id = match[1]
        old = require_complete((out / "dfpt.status").read_text(), old_id,
                               [p.name for p in out.glob("dyn.q*")])
        assert old["products"] == ["dyn.q0"]
        saved = {name: hashlib.sha256((out / name).read_bytes()).hexdigest() for name in old["products"]}
        (out / "keep-user.txt").write_text("preserve this unrelated file\n")
        failed_name = {"outer": "displacement", "inner": "inner_position", "ground_state": "ground_state"}[mode]
        failed = calculate(failed_name)
        assert failed.returncode == 1, failed.stdout
        status = parse_status((out / "dfpt.status").read_text())
        assert status["state"] == "Failed" and status["run_id"] != old_id, status
        assert not list(out.glob("dyn.q*")), failed.stdout
        assert (out / "keep-user.txt").read_text() == "preserve this unrelated file\n"
        history = out / status["run_id"] / "previous"
        for name, digest in saved.items():
            assert hashlib.sha256((history / name).read_bytes()).hexdigest() == digest
        assert (out / status["run_id"] / "previous.status").read_text().find("run_id " + old_id) >= 0
        if mode == "ground_state":
            assert "requires a converged ground state" in failed.stdout, failed.stdout
            assert "DFPT phonon frequencies" not in failed.stdout
        else:
            expected = json.loads((fixtures / failed_name / "expected.json").read_text())
            validate_failure(failed.returncode, failed.stdout, (out / "warning.log").read_text(),
                             (out / "running_scf.log").read_text(), [], expected)
        print("Verified success then " + mode + " failure: old products preserved; current session Failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--abacus", type=Path, required=True)
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--pseudo-dir", type=Path, required=True)
    parser.add_argument("--mode", choices=("outer", "inner", "ground_state", "foreign"), required=True)
    args = parser.parse_args()
    run_case(args.abacus.resolve(), args.fixtures.resolve(), args.pseudo_dir.resolve(), args.mode)


if __name__ == "__main__":
    main()
