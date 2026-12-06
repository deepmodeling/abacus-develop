"""Unit tests of the generic expected-failure driver's contract checks."""
import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from expected_failure import validate


class ValidateContractTest(unittest.TestCase):
    def test_exact_exit_code(self):
        expected = {"exit_code": 4, "pseudopotentials": []}
        with self.assertRaises(AssertionError):
            validate(1, "#SCF IS CONVERGED#", "state Failed", [], expected)
        validate(4, "#SCF IS CONVERGED#", "state Failed", [], expected)

    def test_scf_marker_required_by_default(self):
        expected = {"exit_code": 4, "pseudopotentials": []}
        with self.assertRaises(AssertionError):
            validate(4, "no marker here", "state Failed", [], expected)

    def test_scf_marker_may_be_expected_absent(self):
        expected = {"exit_code": 2, "scf_converged": False, "pseudopotentials": []}
        validate(2, "SCF did not converge", "state Failed", [], expected)
        with self.assertRaises(AssertionError):
            validate(2, "#SCF IS CONVERGED#", "state Failed", [], expected)

    def test_status_state_assertion(self):
        expected = {"exit_code": 4, "status_state": "Failed", "pseudopotentials": []}
        validate(4, "#SCF IS CONVERGED#", "run_id x\nstate Failed\n", [], expected)
        with self.assertRaises(AssertionError):
            validate(4, "#SCF IS CONVERGED#", "state Complete", [], expected)
        with self.assertRaises(AssertionError):
            validate(4, "#SCF IS CONVERGED#", None, [], expected)

    def test_failure_cases_must_not_write_products(self):
        expected = {"exit_code": 4, "pseudopotentials": []}
        with self.assertRaises(AssertionError):
            validate(4, "#SCF IS CONVERGED#", "state Failed", ["dyn.q0"], expected)

    def test_success_case_requires_products(self):
        expected = {"exit_code": 0, "products": ["dyn.q0"], "pseudopotentials": []}
        validate(0, "#SCF IS CONVERGED#", "state Complete", ["dyn.q0"], expected)
        with self.assertRaises(AssertionError):
            validate(0, "#SCF IS CONVERGED#", "state Complete", [], expected)

    def test_schema_is_json_round_trippable(self):
        document = {
            "exit_code": 3,
            "scf_converged": True,
            "status_state": "Failed",
            "pseudopotentials": ["Si_ONCV_PBE-1.0.upf"],
        }
        parsed = json.loads(json.dumps(document))
        validate(3, "#SCF IS CONVERGED#", "state Failed", [], parsed)


if __name__ == "__main__":
    unittest.main()
