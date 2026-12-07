"""Numerical audits must reject partial, mismatched and unconverged data."""

from copy import deepcopy
import json
import subprocess
import sys
from pathlib import Path
import tempfile
import unittest

from compare_dfpt_dyn import compare, compare_tensors, read_dyn, read_tensors, validate_log
from audit_dfpt_pair import audit


HEADER = """Dynamical matrix file
ABACUS DFPT output
1 1 0 2.0 0 0 0 0 0
Basis vectors
1 0 0
0 1 0
0 0 1
1 'Si' 25598.0
1 1 0 0 0

Dynamical  Matrix in cartesian axes

q = ( 0.2 0.3 0.4 )

"""
BLOCK = "1 1\n1 0 2 -3 4 5\n2 3 6 0 7 -8\n4 -5 7 8 9 0\n"


class DFPTMatrixAuditTest(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.path = Path(self.scratch.name) / "dyn.q0"
        self.warning = self.path.parent / "warning.log"
        self.warning.write_text("", encoding="utf-8")

    def read(self, text):
        self.path.write_text(text, encoding="utf-8")
        return read_dyn(self.path)

    def test_complex_entries_and_appended_tensors(self):
        result = self.read(HEADER + BLOCK + "\nDielectric Tensor:\n1 2 3\n4 5 6\n7 8 9\n")
        self.assertEqual(result["matrix"][0][1], 2 - 3j)
        self.assertEqual(result["matrix"][1][0], 2 + 3j)
        self.assertEqual(result["cell"][0], 2)

    def test_missing_duplicate_truncated_or_nonfinite_blocks_fail(self):
        for text in (HEADER, HEADER + BLOCK + BLOCK,
                     HEADER + BLOCK.rsplit("\n", 2)[0],
                     HEADER + BLOCK.replace("2 -3", "nan -3"),
                     HEADER.replace("1 1 0 2.0", "1 2 0 2.0") + BLOCK):
            with self.subTest(text=text), self.assertRaises((ValueError, IndexError)):
                self.read(text)

    def test_fortran_exponents_are_accepted(self):
        result = self.read(HEADER + BLOCK.replace("2 -3", "2D0 -3d0"))
        self.assertEqual(result["matrix"][0][1], 2 - 3j)

    def test_imaginary_error_fails_even_with_equal_eigenvalues(self):
        left = self.read(HEADER + BLOCK)
        right = deepcopy(left)
        right["matrix"] = [[value.conjugate() for value in row] for row in left["matrix"]]
        self.assertFalse(compare(left, right, 1e-9, 1e-9)["passed"])

    def test_q_cell_or_atom_order_mismatch_fails(self):
        left = self.read(HEADER + BLOCK)
        for label in ("cell", "q_cart_bohr_inverse"):
            right = deepcopy(left)
            right[label][0] += 0.1
            with self.subTest(label=label), self.assertRaises(ValueError):
                compare(left, right, 1e-8, 1e-8)
        right = deepcopy(left)
        right["atoms"][0][1][0] += 0.5
        with self.assertRaises(ValueError):
            compare(left, right, 1e-8, 1e-8)

    def test_zero_and_small_entries_use_absolute_tolerance(self):
        left = self.read(HEADER + BLOCK)
        right = deepcopy(left)
        right["matrix"][0][0] += 1e-9j
        self.assertTrue(compare(left, right, 1e-8, 0)["passed"])
        self.assertFalse(compare(left, right, 1e-10, 0)["passed"])
        with self.assertRaises(ValueError):
            compare(left, right, -1, 0)

    def test_unconverged_logs_are_rejected_despite_printed_frequencies(self):
        completed = "DFPT phonon frequencies at q #0\n"
        for text in ("", completed + "GS NOT converged\n",
                     completed + "DFPT displacement NOT converged\n",
                     completed + "the joint response did not converge\n"):
            self.path.write_text(text, encoding="utf-8")
            with self.subTest(text=text), self.assertRaises(ValueError):
                validate_log(self.path, self.warning)
        self.path.write_text(completed, encoding="utf-8")
        validate_log(self.path, self.warning)

    def test_warning_stream_failure_rejects_an_otherwise_complete_stdout(self):
        # The ordinary E-field solver reports max_iter exhaustion only here.
        self.path.write_text("DFPT phonon frequencies at q #0\n", encoding="utf-8")
        self.warning.write_text("the efield response did not converge within dfpt_max_iter=1\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "warning.log"):
            validate_log(self.path, self.warning)
        self.warning.unlink()
        with self.assertRaises(OSError):
            validate_log(self.path, self.warning)

    def test_cli_checks_warning_beside_each_dyn_by_default(self):
        self.path.write_text(HEADER + BLOCK, encoding="utf-8")
        log = self.path.parent / "log.txt"
        log.write_text("DFPT phonon frequencies at q #0\n", encoding="utf-8")
        command = [sys.executable, str(Path(__file__).with_name("compare_dfpt_dyn.py")),
                   str(self.path), str(self.path), "--left-log", str(log), "--right-log", str(log),
                   "--atol", "1e-8", "--rtol", "1e-8"]
        good = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertEqual(good.returncode, 0, good.stderr)
        self.warning.write_text("the efield response did not converge within dfpt_max_iter=1\n", encoding="utf-8")
        bad = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertEqual(bad.returncode, 2)
        self.assertIn("warning.log", bad.stderr)

    def test_raw_polar_tensors_are_required_and_compared(self):
        polar = "\n     Dielectric Tensor:\n1 0 0\n0 2 0\n0 0 3\n\n     Effective Charges E-U: Z_{alpha}{s,beta}\n     atom #  1\n4 0.1 0\n0.2 5 0\n0 0 6\n"
        self.path.write_text(HEADER + BLOCK + polar, encoding="utf-8")
        tensors = read_tensors(self.path)
        self.assertTrue(compare_tensors(tensors, tensors, 1e-8, 0)["passed"])
        for label in ("epsilon", "born"):
            other = deepcopy(tensors)
            if label == "born":
                other[label][0][0][1] += 0.01
            else:
                other[label][0][1] += 0.01
            with self.subTest(label=label):
                self.assertFalse(compare_tensors(other, tensors, 1e-8, 0)["passed"])
        self.path.write_text(HEADER + BLOCK + polar.rsplit("\n", 3)[0], encoding="utf-8")
        with self.assertRaises((ValueError, IndexError)):
            read_tensors(self.path)

    def test_autotest_pair_rejects_isospectral_raw_matrix_change(self):
        root = self.path.parent
        for name in ("symm", "full"):
            case = root / name
            out = case / "OUT.autotest"
            out.mkdir(parents=True)
            (out / "dyn.q0").write_text(HEADER + BLOCK, encoding="utf-8")
            (out / "warning.log").write_text("", encoding="utf-8")
            (case / "log.txt").write_text(
                "DFPT phonon frequencies at q #0\n DFPT_Write_Dyn: wrote OUT.autotest//dyn.q0\n",
                encoding="utf-8")
        manifest = root / "symm/dfpt_pair.json"
        manifest.write_text(json.dumps({"partner": "full", "dyn": "OUT.autotest/dyn.q0",
                                        "atol": 1e-9, "rtol": 1e-9}), encoding="utf-8")
        self.assertTrue(audit(manifest, ["symm", "full"])["passed"])
        self.assertTrue(audit(manifest, ["symm"])["skipped"])
        # Complex conjugation preserves a Hermitian matrix's eigenvalues.
        rows = [BLOCK.splitlines()[0]]
        for line in BLOCK.splitlines()[1:]:
            values = [float(token) for token in line.split()]
            for column in (1, 3, 5):
                values[column] *= -1
            rows.append(" ".join(str(value) for value in values))
        changed = "\n".join(rows) + "\n"
        (root / "symm/OUT.autotest/dyn.q0").write_text(HEADER + changed, encoding="utf-8")
        self.assertFalse(audit(manifest, ["symm", "full"])["passed"])
        (root / "full/OUT.autotest/warning.log").write_text("the efield response did not converge\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "warning.log"):
            audit(manifest, ["symm", "full"])

    def test_retained_output_from_a_previous_invocation_is_rejected(self):
        root = self.path.parent
        for name in ("keep", "keep_full"):
            case = root / name
            out = case / "OUT.autotest"
            out.mkdir(parents=True)
            (out / "dyn.q0").write_text(HEADER + BLOCK, encoding="utf-8")
            (out / "warning.log").write_text("", encoding="utf-8")
            # A previous invocation's log: frequencies were printed but the
            # write record for this output is absent (the writer failed to
            # replace the retained file or never reached the write).
            (case / "log.txt").write_text("DFPT phonon frequencies at q #0\n", encoding="utf-8")
        manifest = root / "keep/dfpt_pair.json"
        manifest.write_text(json.dumps({"partner": "keep_full", "dyn": "OUT.autotest/dyn.q0",
                                        "atol": 1e-9, "rtol": 1e-9}), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "no successful write record"):
            audit(manifest, ["keep", "keep_full"])
        # A rerun that does write the output records the exact path; the
        # audit then compares this invocation's matrices.
        for name in ("keep", "keep_full"):
            (root / name / "log.txt").write_text(
                "DFPT phonon frequencies at q #0\n DFPT_Write_Dyn: wrote OUT.autotest//dyn.q0\n",
                encoding="utf-8")
        self.assertTrue(audit(manifest, ["keep", "keep_full"])["passed"])
        # A writer that could not replace the retained file warns; the
        # warning stream rejects the run before any comparison.
        (root / "keep/log.txt").write_text(
            "DFPT phonon frequencies at q #0\n DFPT_Write_Dyn: wrote OUT.autotest//dyn.q0\n",
            encoding="utf-8")
        (root / "keep_full/OUT.autotest/warning.log").write_text(
            "DFPT_Write_Dyn  warning : DFPT_Write_Dyn: write error on OUT.autotest/dyn.q0\n",
            encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "warning.log"):
            audit(manifest, ["keep", "keep_full"])


if __name__ == "__main__":
    unittest.main()
