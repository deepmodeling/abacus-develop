"""Regression tests for the projected-band XML reader."""
import gzip
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from abacus_plot.band import PBand


def projected_bands(nk, nb, rows):
    energy = (' 0.5' * nb + '\n') * nk
    return BytesIO((
        f'<pband><nspin>1</nspin><norbitals>1</norbitals>\n'
        f'<band_structure nkpoints="{nk}" nbands="{nb}" units="eV">\n{energy}</band_structure>\n'
        '<orbital index=" 1" atom_index=" 1" species=" Si" l="0" m="0" z="1">\n'
        f'<data>\n{rows}</data></orbital></pband>'
    ).encode())


class ProjectedBandsTest(unittest.TestCase):
    def test_example(self):
        path = Path(__file__).resolve().parents[1] / 'examples' / 'Si' / 'PBANDS_1'
        bands = PBand(path)
        self.assertEqual(bands.weights.shape, (26, 101, 8))
        self.assertEqual(bands.orbitals[0]['species'], 'Si')
        np.testing.assert_allclose(bands.energy[0, :2], [-1.25202, -1.25202])
        self.assertLess(bands.weights.min(), 0)

    def test_large_orbital(self):
        # The writer uses 13 columns per weight. One data node exceeds 10 MB.
        row = f'{1.0:13.6g}' * 20000 + '\n'
        bands = PBand(projected_bands(41, 20000, row * 41))
        self.assertEqual(bands.energy.shape, (41, 20000))
        self.assertEqual(bands.orbitals[0]['data'][-1, -1], 1.0)

    def test_gzip_path(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / 'bands.xml.gz'
            path.write_bytes(gzip.compress(projected_bands(1, 1, ' 1\n').getvalue()))
            self.assertEqual(PBand(path).weights.item(), 1.0)

    def test_single_band(self):
        bands = PBand(projected_bands(1, 1, ' 1\n'))
        self.assertEqual(bands.weights.shape, (1, 1, 1))

    def test_reject_invalid_rows(self):
        for rows in ('', ' 1 1 1 1\n', ' 1 1\n 1 nan\n'):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                PBand.read(projected_bands(2, 2, rows))
