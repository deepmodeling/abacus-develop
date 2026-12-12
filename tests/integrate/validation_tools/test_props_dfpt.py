"""Regression checks for DFPT frequencies, force constants and polar tensors."""

import os
from pathlib import Path
import shlex
import subprocess
import tempfile
import unittest


TOOLS = Path(__file__).resolve().parent

# synthetic ELEMENT NATOM table header prepended to every collector log









LOG_HEADER = (
    "                                ELEMENT NATOM\n"
    "                                Si      2\n"
    " ----------------------------------------------------------------\n"
)

GOOD_FREQ_BLOCK = (
    " DFPT phonon frequencies at q #0 = (0.000000 0.000000 0.000000) (direct) in cm^-1:\n"
    "   mode   0 : -0.000001 cm^-1\n"
    "   mode   1 : 0.000002 cm^-1\n"
    "   mode   2 : 0.000003 cm^-1\n"
    "   mode   3 : 100.000000 cm^-1\n"
    "   mode   4 : 101.000000 cm^-1\n"
    "   mode   5 : 102.000000 cm^-1\n"
)


class DFPTFrequencyCollectorTest(unittest.TestCase):
    def run_collector(self, log_text, header=LOG_HEADER):
        with tempfile.TemporaryDirectory(prefix="abacus-dfpt-collector-") as scratch:
            case = Path(scratch)
            full_log = header + log_text if header else log_text
            (case / "log.txt").write_text(full_log, encoding="utf-8")
            command = (
                'source "$1"; esolver_type=dfpt; '
                'props_result_file=result.out; '
                '> $props_result_file; run_dfpt_props log.txt'
            )
            result = subprocess.run(
                ["bash", "-c", command, "dfpt-collector-test",
                 str(TOOLS / "props_dfpt.sh")],
                cwd=case, capture_output=True, text=True, check=False,
            )
            output = (case / "result.out").read_text(encoding="utf-8") if (case / "result.out").exists() else ""
            return result, output

    # --- successful scenarios ---

    def test_complete_block_passes(self):
        result, output = self.run_collector(GOOD_FREQ_BLOCK)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(output.strip().splitlines()), 6)
        self.assertIn("dfpt_freq_q0_m3 100.000000", output)
        self.assertIn("dfpt_freq_q0_m5 102.000000", output)

    def test_freq_and_loto_blocks_pass(self):
        loto = GOOD_FREQ_BLOCK.replace(
            "phonon frequencies", "LO-TO corrected frequencies")
        result, output = self.run_collector(GOOD_FREQ_BLOCK + loto)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(output.strip().splitlines()), 12)
        self.assertIn("dfpt_loto_q0_m0 -0.000001", output)

    # --- missing mode 0 ---

    def test_missing_mode_zero_fails(self):
        log = GOOD_FREQ_BLOCK.replace("   mode   0 :", "   mode  99 :", 1)
        result, output = self.run_collector(log)
        self.assertNotEqual(result.returncode, 0)

    def test_block_starting_at_mode_one_fails(self):
        lines = GOOD_FREQ_BLOCK.strip().splitlines()
        lines = [ln for ln in lines if "mode   0" not in ln]
        log = "\n".join(lines) + "\n"
        result, output = self.run_collector(log)
        self.assertNotEqual(result.returncode, 0)

    # --- empty blocks ---

    def test_empty_freq_block_fails(self):
        # freq header with no mode rows followed by another block
        log = (" DFPT phonon frequencies at q #0 = test\n"
               + GOOD_FREQ_BLOCK)
        result, output = self.run_collector(log)
        self.assertNotEqual(result.returncode, 0)

    def test_empty_loto_block_fails(self):
        loto_header = (" DFPT LO-TO corrected frequencies at q #0 = test\n")
        result, output = self.run_collector(GOOD_FREQ_BLOCK + loto_header)
        self.assertNotEqual(result.returncode, 0)

    # --- truncated blocks ---

    def test_truncated_freq_block_fails(self):
        # only 3 of 6 modes (log atom table says 2 atoms → 6 modes)
        lines = GOOD_FREQ_BLOCK.strip().splitlines()
        log = "\n".join(lines[:4]) + "\n"  # header + modes 0,1,2
        result, output = self.run_collector(log)
        self.assertNotEqual(result.returncode, 0)

    def test_truncated_loto_block_fails(self):
        loto = GOOD_FREQ_BLOCK.replace(
            "phonon frequencies", "LO-TO corrected frequencies")
        lines = loto.strip().splitlines()
        loto_short = "\n".join(lines[:4]) + "\n"  # header + modes 0,1,2
        result, output = self.run_collector(GOOD_FREQ_BLOCK + loto_short)
        self.assertNotEqual(result.returncode, 0)

    # --- nonnumeric token ---

    def test_nonnumeric_token_fails(self):
        log = GOOD_FREQ_BLOCK.replace("100.000000", "abc")
        result, output = self.run_collector(log)
        self.assertNotEqual(result.returncode, 0)

    # --- empty log ---

    def test_empty_log_fails(self):
        result, output = self.run_collector("")
        self.assertNotEqual(result.returncode, 0)

    # --- log-derived atom count ---

    def test_multi_species_log_header_passes(self):
        """Si/Ge element table (two species, 3 atoms total)."""
        header = (
            "                                ELEMENT NATOM\n"
            "                                Si      1\n"
            "                                Ge      2\n"
            " ----------------------------------------------------------------\n"
        )
        # 3 atoms → 9 modes; the 6-mode GOOD_FREQ_BLOCK should fail
        result, output = self.run_collector(GOOD_FREQ_BLOCK, header=header)
        self.assertNotEqual(result.returncode, 0)

    def test_no_atom_table_falls_back_to_first_block(self):
        """Log without ELEMENT NATOM table → expected_total=0 → first-block count."""
        result, output = self.run_collector(GOOD_FREQ_BLOCK, header=None)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(output.strip().splitlines()), 6)

    def test_garbage_atom_table_falls_back(self):
        """Garbage after ELEMENT NATOM (no valid numbers) → fallback."""
        header = "                                ELEMENT NATOM\n                                Garbage\n"
        result, output = self.run_collector(GOOD_FREQ_BLOCK, header=header)
        self.assertEqual(result.returncode, 0, result.stderr)


class DFPTComponentCollectorTest(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory(prefix="abacus-dfpt-components-")
        self.addCleanup(self.scratch.cleanup)
        self.case = Path(self.scratch.name)
        self.out = self.case / "OUT.autotest"
        self.out.mkdir()
        (self.case / "INPUT").write_text("esolver_type dfpt\ndfpt_compute_q0 true\n")
        (self.out / "warning.log").write_text("")
        (self.out / "running_scf.log").write_text("#SCF IS CONVERGED#\n")
        self.log = LOG_HEADER + GOOD_FREQ_BLOCK + " DFPT_Write_Dyn: wrote OUT.autotest//dyn.q0\n"
        self.dyn = self.make_dyn()
        (self.out / "dyn.q0").write_text(self.dyn)
        geometry = (
            "ntype 1\nnat 2\nalat_bohr 1.0000000000000000e+00\n"
            "lattice 1 1.0000000000000000e+00 0.0000000000000000e+00 0.0000000000000000e+00\n"
            "lattice 2 0.0000000000000000e+00 1.0000000000000000e+00 0.0000000000000000e+00\n"
            "lattice 3 0.0000000000000000e+00 0.0000000000000000e+00 1.0000000000000000e+00\n"
            "species 1 Si 2.0000000000000000e+01\n"
            "atom 1 1 0.0000000000000000e+00 0.0000000000000000e+00 0.0000000000000000e+00\n"
            "atom 2 1 2.5000000000000000e-01 2.5000000000000000e-01 2.5000000000000000e-01\n"
            "q_2pi_over_alat 0.0000000000000000e+00 0.0000000000000000e+00 0.0000000000000000e+00\n"
        )
        matrix = ""
        for atom in (1, 2):
            for partner in (1, 2):
                for i in (1, 2, 3):
                    for j in (1, 2, 3):
                        real, imag = self.element(atom, i, partner, j)
                        matrix += f"{atom} {i} {partner} {j} {real:.16e} {imag:.16e}\n"
        dielectric = "".join(f"{i} {j} {float(2 if i == j else 0):.16e}\n"
                             for i in (1, 2, 3) for j in (1, 2, 3))
        born = "".join(f"{atom} {i} {j} {float((1 if atom == 1 else -1) if i == j else 0):.16e}\n"
                       for atom in (1, 2) for i in (1, 2, 3) for j in (1, 2, 3))
        for kind, text in (("geometry", geometry), ("force_constants", matrix),
                           ("dielectric", dielectric), ("born", born)):
            (self.case / ("dfpt_" + kind + ".q0.ref")).write_text(text)
        (self.case / "result.ref").write_text(
            "CompareDFPTGeometry_q0_pass 0\nCompareDFPTMatrix_q0_pass 0\n"
            "CompareDFPTDielectric_q0_pass 0\nCompareDFPTBorn_q0_pass 0\n")

    @staticmethod
    def element(atom, i, partner, j):
        index = 3 * (atom - 1) + i
        other = 3 * (partner - 1) + j
        return (float(index) if index == other else 0.1,
                0.0 if index == other else (0.2 if index < other else -0.2))

    def make_dyn(self):
        text = ("Dynamical matrix file\nABACUS DFPT output\n"
                "1 2 0 1 0 0 0 0 0\nBasis vectors\n1 0 0\n0 1 0\n0 0 1\n"
                "1 'Si' 20\n1 1 0 0 0\n2 1 0.25 0.25 0.25\n"
                "Dynamical  Matrix in cartesian axes\nq = ( 0 0 0 )\n")
        for atom in (1, 2):
            for partner in (1, 2):
                text += f"{atom} {partner}\n"
                for i in (1, 2, 3):
                    text += " ".join(f"{value:.16e}" for j in (1, 2, 3)
                                     for value in self.element(atom, i, partner, j)) + "\n"
        text += "Dielectric Tensor:\n2 0 0\n0 2 0\n0 0 2\nEffective Charges E-U: Z_{alpha}{s,beta}\n"
        text += "atom # 1\n1 0 0\n0 1 0\n0 0 1\natom # 2\n-1 0 0\n0 -1 0\n0 0 -1\n"
        return text

    def collect(self, destination="result.out"):
        (self.case / "log.txt").write_text(self.log)
        command = ('source "$1"; source "$2"; esolver_type=dfpt; '
                   'props_result_file="$3"; > "$props_result_file"; run_dfpt_props log.txt')
        result = subprocess.run(
            ["bash", "-c", command, "component-test", str(TOOLS / "props_common.sh"),
             str(TOOLS / "props_dfpt.sh"), destination],
            cwd=self.case, capture_output=True, text=True, check=False)
        path = self.case / destination
        return result, path.read_text() if path.exists() else ""

    def assert_rejected(self):
        result, text = self.collect()
        self.assertTrue(result.returncode != 0 or "_pass 1" in text,
                        result.stdout + result.stderr + text)

    def test_complete_matrix_and_tensors_pass(self):
        result, text = self.collect()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(text.count("_pass 0"), 4)

    def test_isospectral_conjugation_is_rejected(self):
        # Conjugating a Hermitian matrix keeps its spectrum and changes
        # its off-diagonal imaginary components. Signs must be checked.
        path = self.out / "dyn.q0"
        text = path.read_text().replace("2.0000000000000001e-01", "-2.0000000000000001e-01")
        text = text.replace("--2.0000000000000001e-01", "2.0000000000000001e-01")
        path.write_text(text)
        self.assert_rejected()

    def test_missing_matrix_row_is_rejected(self):
        (self.out / "dyn.q0").write_text(self.dyn.replace("1 1\n", "", 1))
        self.assert_rejected()

    def test_duplicate_atom_block_is_rejected(self):
        (self.out / "dyn.q0").write_text(self.dyn.replace("1 2\n", "1 1\n", 1))
        self.assert_rejected()

    def test_changed_geometry_is_rejected(self):
        (self.out / "dyn.q0").write_text(self.dyn.replace("2 1 0.25 0.25 0.25", "2 1 0.5 0.25 0.25"))
        self.assert_rejected()

    def test_nonfinite_matrix_is_rejected(self):
        (self.out / "dyn.q0").write_text(self.dyn.replace("1.0000000000000000e+00", "nan", 1))
        self.assert_rejected()

    def test_missing_born_tensor_is_rejected(self):
        (self.out / "dyn.q0").write_text(self.dyn.split("Effective Charges")[0])
        self.assert_rejected()

    def test_deleted_reference_does_not_disable_the_check(self):
        for ref in self.case.glob("dfpt_*.ref"):
            ref.unlink()
        self.assert_rejected()

    def test_retained_dyn_without_current_write_record_is_rejected(self):
        self.log = LOG_HEADER + GOOD_FREQ_BLOCK
        self.assert_rejected()

    def test_write_record_for_another_path_is_rejected(self):
        self.log = self.log.replace("OUT.autotest//dyn.q0", "old/dyn.q0")
        self.assert_rejected()

    def test_missing_ground_state_convergence_is_rejected(self):
        (self.out / "running_scf.log").write_text("")
        self.assert_rejected()

    def test_nonconverged_output_is_rejected(self):
        self.log += "DFPT disp NOT converged (max_iter reached)\n"
        self.assert_rejected()

    def test_wrong_q_and_trailing_data_are_rejected(self):
        for invalid in (self.dyn.replace("q = ( 0 0 0 )", "q = ( 0 0 0.5 )"),
                        self.dyn + "1 1 0\n"):
            (self.out / "dyn.q0").write_text(invalid)
            self.assert_rejected()

    def test_changed_polar_components_are_rejected(self):
        for invalid in (self.dyn.replace("2 0 0\n0 2 0", "2 0 0.1\n0 2 0"),
                        self.dyn.replace("-1 0 0\n0 -1 0", "-1 0 0\n0 1 0")):
            (self.out / "dyn.q0").write_text(invalid)
            self.assert_rejected()

    def test_missing_requested_loto_fails_reference_generation(self):
        (self.case / "INPUT").write_text("dfpt_loto true\n")
        result, _ = self.collect("result.ref.new")
        self.assertNotEqual(result.returncode, 0)

    def test_missing_or_ineffective_k_reduction_is_rejected(self):
        with (self.case / "result.ref").open("a") as ref:
            ref.write("nksibzref 1\n")
        running = self.out / "running_scf.log"
        running.write_text("#SCF IS CONVERGED#\nnkstot = 2\nNumber of irreducible k-points = 1\n")
        self.assert_rejected()
        self.log += "DFPT displacement orbit iter=1\nDFPT efield orbit iter=1\n"
        result, text = self.collect()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(text.count("_pass 0"), 4)
        running.write_text("#SCF IS CONVERGED#\nnkstot = 1\nNumber of irreducible k-points = 1\n")
        self.assert_rejected()

    def test_failed_reference_generation_removes_partial_result(self):
        (self.out / "dyn.q0").write_text(self.dyn.replace("2 1 0.25 0.25 0.25", "2 1 0.5 0.25 0.25"))
        result, text = self.collect("result.ref.new")
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse((self.case / "result.ref.new").exists())


if __name__ == "__main__":
    unittest.main()
