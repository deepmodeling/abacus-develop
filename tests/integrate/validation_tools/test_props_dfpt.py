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
    # Conjugating this Hermitian matrix changes its entries but preserves its spectrum.
    dyn = ("Dynamical matrix file\nABACUS DFPT output\n1 1 0 1 0 0 0 0 0\nBasis vectors\n"
           "1 0 0\n0 1 0\n0 0 1\n1 'Si' 20\n1 1 0 0 0\nDynamical  Matrix in cartesian axes\n"
           "q = ( 0 0 0 )\n1 1\n1 0 0 0.2 0 0\n0 -0.2 2 0 0 0\n0 0 0 0 3 0\n"
           "Dielectric Tensor:\n2 0 0\n0 2 0\n0 0 2\nEffective Charges E-U: Z_{alpha}{s,beta}\n"
           "atom # 1\n1 0 0\n0 1 0\n0 0 1\n")

    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.case = Path(scratch.name)
        self.out = self.case / "OUT.autotest"
        self.out.mkdir()
        (self.case / "INPUT").write_text("esolver_type dfpt\nsymmetry 1\ndfpt_compute_q0 true\n")
        (self.case / "result.ref").write_text("CompareDFPTMatrix_q0_pass 0\n")
        (self.case / "log.txt").write_text(
            LOG_HEADER.replace("Si      2", "Si      1") + "".join(GOOD_FREQ_BLOCK.splitlines(True)[:4])
            + "DFPT_Write_Dyn: wrote OUT.autotest//dyn.q0\nDFPT displacement orbit iter=1\nDFPT efield orbit iter=1\n")
        (self.out / "running_scf.log").write_text("#SCF IS CONVERGED#\nnkstot = 2\nNumber of irreducible k-points = 1\n")
        (self.out / "warning.log").touch()
        (self.out / "dyn.q0").write_text(self.dyn)
        geometry = ("ntype 1\nnat 1\nalat_bohr 1\nlattice 1 1 0 0\nlattice 2 0 1 0\n"
                    "lattice 3 0 0 1\nspecies 1 Si 20\natom 1 1 0 0 0\nq_2pi_over_alat 0 0 0\n")
        tables = dict(geometry=geometry, force_constants="", dielectric="", born="")
        for i in range(1, 4):
            for j in range(1, 4):
                imag = {(1, 2): 0.2, (2, 1): -0.2}.get((i, j), 0)
                tables["force_constants"] += f"1 {i} 1 {j} {i if i == j else 0} {imag}\n"
                tables["dielectric"] += f"{i} {j} {2 if i == j else 0}\n"
                tables["born"] += f"1 {i} {j} {int(i == j)}\n"
        for name, rows in tables.items():
            (self.case / f"dfpt_{name}.q0.ref").write_text(f"# {name}\n# columns\n" + rows)

    def collect(self, dest="result.out"):
        command = ('source "$1"; source "$2"; esolver_type=dfpt; '
                   'props_result_file="$3"; > "$3"; run_dfpt_props log.txt')
        return subprocess.run(
            ["bash", "-c", command, "test", TOOLS / "props_common.sh", TOOLS / "props_dfpt.sh", dest],
            cwd=self.case, capture_output=True, text=True)

    def test_complete_polar_output(self):
        result = self.collect()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.case / "result.out").read_text().count("_pass 0"), 4)

    def test_component_changes(self):
        for key, old, new in (
            ("Matrix", "0.2 0 0\n0 -0.2", "-0.2 0 0\n0 0.2"), ("Matrix", "0 -0.2", "0 nan"),
            ("Geometry", "'Si' 20", "'Si' 21"), ("Geometry", "q = ( 0 0 0 )", "q = ( 0 0 1 )"),
            ("Dielectric", "0 2 0\n", "0 2 0.1\n"), ("Born", "atom # 1\n1", "atom # 1\n-1"),
        ):
            with self.subTest(old=old):
                (self.out / "dyn.q0").write_text(self.dyn.replace(old, new, 1))
                result = self.collect()
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn(f"CompareDFPT{key}_q0_pass 1", (self.case / "result.out").read_text())

    def test_incomplete_run_or_invalid_layout(self):
        dyn, log, scf = self.out / "dyn.q0", self.case / "log.txt", self.out / "running_scf.log"
        for path, old, new in (
            (dyn, "0 0 0 0 3 0\n", ""), (dyn, "\n1 1\n", "\n1 1\n1 1\n"),
            (dyn, "Effective Charges", "Missing"), (dyn, self.dyn, self.dyn + "extra\n"),
            (log, "DFPT_Write_Dyn", ""), (log, "OUT.autotest", "old"),
            (log, "DFPT efield", ""), (log, "DFPT displacement", ""),
            (scf, "#SCF IS CONVERGED#", ""), (scf, "nkstot = 2", "nkstot = 1"),
            (self.out / "warning.log", "", "DFPT disp NOT converged"),
            (self.case / "INPUT", "symmetry", "dfpt_loto true\nsymmetry"),
        ):
            with self.subTest(path=path.name, old=old):
                text = path.read_text()
                self.assertIn(old, text)
                path.write_text(text.replace(old, new, 1))
                result = self.collect("result.ref.new")
                path.write_text(text)
                self.assertNotEqual(result.returncode, 0)

    def test_missing_tables_cannot_disable_comparison(self):
        for path in self.case.glob("dfpt_*.ref"):
            path.unlink()
        self.assertNotEqual(self.collect().returncode, 0)

    def test_failed_comparison_cannot_become_a_reference(self):
        (self.out / "dyn.q0").write_text(self.dyn.replace("0 -0.2", "0 0.2"))
        self.assertNotEqual(self.collect("result.ref.new").returncode, 0)
        self.assertFalse((self.case / "result.ref.new").exists())


if __name__ == "__main__":
    unittest.main()
