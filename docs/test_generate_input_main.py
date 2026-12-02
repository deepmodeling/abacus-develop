"""Checks for legal-value metadata in the generated INPUT reference."""

import unittest

from generate_input_main import generate_parameter_markdown


class InputDomainDocumentationTest(unittest.TestCase):
    def test_integer_choices_include_zero(self):
        rendered = generate_parameter_markdown(
            {"name": "gga_grad", "type": "Integer", "allowed_values": [0, 1, 2]}, {}
        )
        self.assertIn("- **Allowed values**: 0, 1, 2", rendered)

    def test_ranges_and_requirements_share_reference_links(self):
        rendered = generate_parameter_markdown(
            {"name": "mixing_beta", "type": "Real", "value_rule": "value>=0",
             "requirements": "When noncolin==true: require nspin==4"},
            {"noncolin": "#noncolin", "nspin": "#nspin"},
        )
        self.assertIn("**Legal range**", rendered)
        self.assertIn("**Requirements**", rendered)
        self.assertIn("[`nspin`](#nspin)", rendered)

    def test_undeclared_domain_is_not_an_empty_restriction(self):
        rendered = generate_parameter_markdown({"name": "legacy", "type": "Real"}, {})
        self.assertNotIn("Allowed values", rendered)

    def test_overlapping_option_groups_collect_complete_requirements(self):
        rendered = generate_parameter_markdown(
            {"name": "mode", "requirements":
             "When mode in [fast, precise]: require forces==true; "
             "When mode in [precise, extended]: require stress==true"}, {},
        )
        rows = [line for line in rendered.splitlines() if line.startswith("|")][2:]
        self.assertEqual(rows, [
            "| `fast` | forces==true |",
            "| `precise` | forces==true and stress==true |",
            "| `extended` | stress==true |",
        ])

    def test_equivalent_complete_sets_merge_despite_rule_order_and_duplicates(self):
        rendered = generate_parameter_markdown(
            {"name": "mode", "requirements":
             "When mode==alpha: require forces==true; "
             "When mode==beta: require stress==true; "
             "When mode==alpha: require stress==true; "
             "When mode==beta: require forces==true; "
             "When mode==alpha: require forces==true"}, {},
        )
        rows = [line for line in rendered.splitlines() if line.startswith("|")][2:]
        self.assertEqual(rows, ["| `alpha`, `beta` | forces==true and stress==true |"])

    def test_compound_conditions_keep_context_and_render_linked_table_cells(self):
        rendered = generate_parameter_markdown(
            {"name": "calculation", "default_value": "scf", "requirements":
             "When calculation==md and (ensemble in [npt, msst] or solver==lj): "
             "require stress==true and (pressure<0 or automatic==true); "
             "When calculation==md: require forces==true; "
             "When calculation==md: require limit<10 or unlimited==true"},
            {name: "#" + name for name in
             ("calculation", "ensemble", "solver", "stress", "pressure",
              "automatic", "forces", "limit", "unlimited", "md")},
        )
        self.assertIn("**Requirements**\n\n| Option / condition | Requirements |", rendered)
        rows = [line for line in rendered.splitlines() if line.startswith("|")][2:]
        self.assertEqual(rows, [
            "| `md` | [`forces`](#forces)==true and "
            "([`limit`](#limit)&lt;10 or [`unlimited`](#unlimited)==true) |",
            "| [`calculation`](#calculation)==md and "
            "([`ensemble`](#ensemble) in [npt, msst] or [`solver`](#solver)==lj) | "
            "[`stress`](#stress)==true and "
            "([`pressure`](#pressure)&lt;0 or [`automatic`](#automatic)==true) |",
        ])
        self.assertNotIn("[`md`](#md)", rendered)
        self.assertIn(rows[-1] + "\n\n- **Default**: scf", rendered)


if __name__ == "__main__":
    unittest.main()
