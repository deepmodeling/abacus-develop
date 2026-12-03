"""A completion marker must belong to the current invocation and product set."""
import unittest

from check_dfpt_session import parse_status, require_complete


class SessionAuditTest(unittest.TestCase):
    def setUp(self):
        self.text = ("ABACUS DFPT session 1\nrun_id .dfpt-run-ABC123\n"
                     "state Complete\nproduct_count 1\nproduct dyn.q0\n")

    def test_complete_for_current_run(self):
        require_complete(self.text, ".dfpt-run-ABC123", ["dyn.q0"])

    def test_stale_or_incomplete_status_cannot_pass(self):
        with self.assertRaises(AssertionError):
            require_complete(self.text, ".dfpt-run-NEW123", ["dyn.q0"])
        for state in ("Failed", "Running", "Verified"):
            text = self.text.replace("state Complete", "state " + state).replace(
                "product_count 1\nproduct dyn.q0", "product_count 0")
            with self.subTest(state=state), self.assertRaises(AssertionError):
                require_complete(text, ".dfpt-run-ABC123", [])

    def test_partial_or_foreign_products_cannot_pass(self):
        for names in ([], ["dyn.q0", "dyn.q1"]):
            with self.subTest(names=names), self.assertRaises(AssertionError):
                require_complete(self.text, ".dfpt-run-ABC123", names)
        for text in (self.text.replace("dyn.q0", "../dyn.q0"),
                     self.text.replace("product_count 1", "product_count 2"),
                     self.text + "product dyn.q0\n"):
            with self.subTest(text=text), self.assertRaises(AssertionError):
                parse_status(text)


if __name__ == "__main__":
    unittest.main()
