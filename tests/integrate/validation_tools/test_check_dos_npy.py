"""Ensure unsampled corrupt values fail shared DOS/PDOS validation."""

from pathlib import Path
import tempfile
import unittest

try:
    import numpy as np
except ImportError:
    raise unittest.SkipTest("NumPy is required for NumPy output validation")

from check_dos_npy import check_pdos, collect_dos


class DosNpyValidationTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.ref = dict(nspin=2, records=2, npoints=3, energy_min_eV=0.,
                        energy_step_eV=.5, samples=[])
        dtype = [("nspin", "i4"), ("atom_index", "i4"), ("l", "i4"), ("m", "i4"),
                 ("energy_min_eV", "f8"), ("energy_step_eV", "f8"), ("species", "S8"),
                 ("pdos", "f8", (2, 3))]
        self.rows = np.zeros(2, dtype=dtype)
        self.rows["nspin"] = 2
        self.rows["atom_index"] = [1, 2]
        self.rows["energy_step_eV"] = .5
        self.rows["species"] = b"Si"
        self.rows["pdos"] = -0.1  # negative LCAO Mulliken values remain valid

    def test_all_values_and_labels_are_checked(self):
        path = self.root / "pdos.npy"
        np.save(path, self.rows)
        check_pdos(path, self.ref)
        for value in (np.nan, np.inf):
            rows = self.rows.copy()
            rows["pdos"][1, 1, 2] = value
            np.save(path, rows)
            with self.assertRaisesRegex(ValueError, "Nonfinite"):
                check_pdos(path, self.ref)
        for field, value in (("atom_index", 1), ("m", 1), ("species", b"")):
            rows = self.rows.copy()
            rows[field][1] = value
            np.save(path, rows)
            with self.assertRaises(ValueError):
                check_pdos(path, self.ref)

    def test_unsampled_total_dos_values_are_checked(self):
        fields = ("dos", "dos_int", "dos_smear", "dos_smear_int")
        dtype = [("energy_eV", "f8")] + [(name, "f8", (2,)) for name in fields]
        rows = np.zeros(3, dtype=dtype)
        rows["energy_eV"] = [0, .5, 1]
        rows["dos_int"][-1] = [2., 3.]
        path = self.root / "dos.npy"
        np.save(path, rows)
        self.assertEqual(collect_dos(self.root, 2, self.root / "missing.ref"), 3.)
        rows["dos_smear"][0, 0] = np.nan
        np.save(path, rows)
        with self.assertRaisesRegex(ValueError, "Nonfinite"):
            collect_dos(self.root, 2, self.root / "missing.ref")


if __name__ == "__main__":
    unittest.main()
