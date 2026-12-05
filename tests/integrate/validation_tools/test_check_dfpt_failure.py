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


class InnerFailureAuditTest(unittest.TestCase):
    def setUp(self):
        self.expected = dict(kind="linear", stage="displacement_inner", q_index=0, q_direct=[0, 0, 0])
        self.message = ("DFPT response failure: stage=displacement_inner q_index=0 q_direct=(0,0,0) "
                        "direction=x k_index=0 band_index=0 atom=1 reason=IterationLimit "
                        "iterations=1 limit=1 residual=6.000000e-01 threshold=1.000000e-10. Stopping")

    def check(self, **changes):
        args = dict(returncode=1, stdout=self.message, warning=self.message,
                    running="#SCF IS CONVERGED#", products=[], expected=self.expected)
        args.update(changes)
        validate_failure(**args)

    def test_expected_inner_failure(self):
        self.check()

    def test_unrelated_failure_cannot_pass(self):
        for old, new in (("reason=IterationLimit", "reason=Breakdown"),
                         ("stage=displacement_inner", "stage=position"),
                         ("k_index=0", "k_index=1"),
                         ("q_direct=(0,0,0)", "q_direct=(0.5,0,0)"),
                         ("6.000000e-01", "nan")):
            with self.subTest(new=new), self.assertRaises(AssertionError):
                self.check(warning=self.message.replace(old, new))

    def test_outer_continuation_cannot_pass(self):
        with self.assertRaises(AssertionError):
            self.check(stdout=self.message + "\nDFPT mix iter=1")


if __name__ == "__main__":
    unittest.main()
