"""Guard against false positives in the expected-response-failure driver."""

import unittest

from check_dfpt_failure import validate_failure


class FailureAuditTest(unittest.TestCase):
    def setUp(self):
        self.expected = {"stage": "displacement", "q_index": 0, "iterations": 1,
                         "limit": 1, "q_direct": [0, 0, 0]}
        self.message = ("DFPT response failure: stage=displacement q_index=0 atom=1 "
                        "direction=x iterations=1 limit=1 residual=1.000000e+00 "
                        "threshold=1.000000e-08 q_direct=(0,0,0)")
        self.stdout = "DFPT mix iter= 1/1\n" + self.message
        self.running = "#SCF IS CONVERGED#"

    def check(self, **changes):
        args = dict(returncode=1, stdout=self.stdout, warning=self.message,
                    running=self.running, products=[], expected=self.expected)
        args.update(changes)
        validate_failure(**args)

    def test_expected_failure(self):
        self.check()

    def test_success_and_crashes_are_not_expected_failure(self):
        for code in (0, -11, 2):
            with self.subTest(code=code), self.assertRaises(AssertionError):
                self.check(returncode=code)

    def test_unconverged_ground_state_is_rejected(self):
        with self.assertRaises(AssertionError):
            self.check(running="SCF NOT CONVERGED")

    def test_wrong_stage_and_physical_q_are_rejected(self):
        for text in (self.message.replace("stage=displacement", "stage=efield"),
                     self.message.replace("q_direct=(0,0,0)", "q_direct=(0.5,0,0)")):
            with self.subTest(text=text), self.assertRaises(AssertionError):
                self.check(warning=text)

    def test_stale_matrix_and_formal_output_are_rejected(self):
        with self.assertRaises(AssertionError):
            self.check(products=["dyn.q0"])
        with self.assertRaises(AssertionError):
            self.check(stdout=self.stdout + "\nDFPT phonon frequencies at q #0")

    def test_repeated_solves_and_diagnostics_are_rejected(self):
        with self.assertRaises(AssertionError):
            self.check(stdout=self.stdout + "\nDFPT mix iter= 1/1")
        with self.assertRaises(AssertionError):
            self.check(warning=self.message + "\n" + self.message)

    def test_acceptable_and_nonfinite_residuals_are_rejected(self):
        for residual in ("1e-12", "nan", "inf"):
            with self.subTest(residual=residual), self.assertRaises(AssertionError):
                self.check(warning=self.message.replace("1.000000e+00", residual))


if __name__ == "__main__":
    unittest.main()
