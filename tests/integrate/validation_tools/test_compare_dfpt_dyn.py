"""Numerical audits must reject partial, mismatched and unconverged data."""

from copy import deepcopy
from pathlib import Path
import tempfile
import unittest

from compare_dfpt_dyn import compare, read_dyn, validate_log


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
                validate_log(self.path)
        self.path.write_text(completed, encoding="utf-8")
        validate_log(self.path)


if __name__ == "__main__":
    unittest.main()
