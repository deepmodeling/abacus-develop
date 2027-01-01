"""Read, select and plot the native PW Direct layout with the common tools."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from abacus_plot.dos import PDOS
from abacus_plot.main import main
from abacus_plot.utils import parse_projected_data


class PWDirectPDOSTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.addCleanup(plt.close, "all")
        self.root = Path(self.temp.name)
        repo = Path(__file__).resolve().parents[4]
        reference = repo / "tests/tests_pw_ksdft/pw_pdos_direct/pdoss1.txt.ref"
        if not reference.is_file():
            self.skipTest("PW Autotest reference is available in a repository checkout")
        self.lines = [line.split() for line in reference.read_text().splitlines()
                      if line.strip() and not line.startswith("#")]
        self.energy = np.array([float(row[0]) for row in self.lines if row[1] == "1"])
        self.values = {atom: np.array([[float(v) for v in row[3:]]
                                      for row in self.lines if int(row[1]) == atom])
                       for atom in (1, 2)}

    def write_formats(self, spins):
        for spin in range(spins):
            scale = 1. if spin == 0 else .4
            text = "\n".join(" ".join(row[:3]) + " " + " ".join(
                "{:.12g}".format(scale * float(value)) for value in row[3:]) for row in self.lines)
            (self.root / "pdoss{}.txt".format(spin + 1)).write_text(text + "\n")
        channels = [(l, m) for l in range(3)
                    for m in [0] + [v for i in range(1, l + 1) for v in (i, -i)]]
        dtype = [("nspin", "i4"), ("atom_index", "i4"), ("l", "i4"), ("m", "i4"),
                 ("energy_min_eV", "f8"), ("energy_step_eV", "f8"), ("species", "S8"),
                 ("pdos", "f8", (spins, len(self.energy)))]
        rows = np.zeros(18, dtype=dtype)
        for atom in (1, 2):
            for col, (l, m) in enumerate(channels):
                row = rows[(atom - 1) * 9 + col]
                row["nspin"] = spins
                row["atom_index"] = atom
                row["l"], row["m"] = l, m
                row["energy_min_eV"] = self.energy[0]
                row["energy_step_eV"] = self.energy[1] - self.energy[0]
                row["species"] = b"Si"
                for spin in range(spins):
                    row["pdos"][spin] = self.values[atom][:, col] * (1. if spin == 0 else .4)
        np.save(self.root / "pdos.npy", rows)

    def test_text_numpy_channels_and_selectors(self):
        for spins in (1, 2):
            self.write_formats(spins)
            text = PDOS(self.root / "pdoss1.txt")
            binary = PDOS(self.root / "pdos.npy")
            np.testing.assert_array_equal(text.energy[:, 0], self.energy)
            np.testing.assert_array_equal(binary.energy, text.energy)
            for left, right in zip(text.orbitals, binary.orbitals):
                self.assertEqual((left["atom_index"], left["l"], left["m"]),
                                 (right["atom_index"], right["l"], right["m"]))
                np.testing.assert_allclose(left["data"], right["data"], atol=1e-12, rtol=0)
            for reader in (text, binary):
                selected, _ = parse_projected_data(reader.orbitals, {1: [1]}, "atom_index")
                expected = self.values[1][:, 1:4].sum(axis=1)
                np.testing.assert_allclose(selected[1][1][:, 0], expected)
                selected, _ = parse_projected_data(reader.orbitals, {"Si": {2: [-2]}}, "species")
                expected = self.values[1][:, 8] + self.values[2][:, 8]
                np.testing.assert_allclose(selected["Si"][2][-2][:, 0], expected)

    def test_signed_mulliken_channels_survive_both_readers(self):
        for row in self.lines:
            row[3] = str(-float(row[3]))
        for atom in (1, 2):
            self.values[atom][:, 0] *= -1
        self.write_formats(2)
        for source in ("pdoss1.txt", "pdos.npy"):
            reader = PDOS(self.root / source)
            selected, _ = parse_projected_data(reader.orbitals, {"Si": [0]}, "species")
            expected = self.values[1][:, 0] + self.values[2][:, 0]
            np.testing.assert_allclose(selected["Si"][0][:, 0], expected)
            self.assertLess(expected.min(), 0)

    def test_cli_text_numpy_spin_plot_and_projected_sum_label(self):
        self.write_formats(2)
        for source in ("pdoss1.txt", "pdos.npy"):
            for selector in ({"species": ["Si"]}, {"atom_index": {"1": [2]}}):
                plt.close("all")
                output = self.root / "pdos.png"
                config = dict(pdosfile=str(self.root / source), pdosfig=str(output),
                              figsize=[4, 3], dpi=60, efermi=.25, **selector)
                path = self.root / "config.json"
                path.write_text(json.dumps(config))
                with mock.patch("sys.argv", ["abacus-plot", "-d", "-p", "-f", str(path)]):
                    main()
                ax = plt.gcf().axes[0]
                np.testing.assert_allclose(ax.lines[0].get_xdata(), self.energy - .25)
                if "species" in selector:
                    labels = ax.get_legend_handles_labels()[1]
                    self.assertTrue(any("Sum of PDOS" in label for label in labels))
                    self.assertFalse(any(label.startswith("TDOS") for label in labels))
                    expected = sum(self.values[atom].sum(axis=1) for atom in (1, 2))
                else:
                    expected = self.values[1][:, 4:9].sum(axis=1)
                np.testing.assert_allclose(ax.lines[0].get_ydata(), expected)
                np.testing.assert_allclose(ax.lines[1].get_ydata(), -.4 * expected)
                self.assertGreater(output.stat().st_size, 0)


if __name__ == "__main__":
    unittest.main()
