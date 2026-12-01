"""Atom order and lattice-image conventions shared by the real-space integral bindings."""
from pathlib import Path

import numpy as np
import pytest

from pyabacus.ModuleGint import GridIntegrator
from pyabacus.ModuleNAO import RadialCollection


DATA = Path(__file__).resolve().parents[3] / "tests/PP_ORB"
ORBITALS = [str(DATA / name) for name in
            ("H_gga_6au_60Ry_1s.orb", "H_gga_6au_60Ry_1s.orb", "H_gga_8au_60Ry_2s1p.orb")]
LATTICE = np.array([[21., 1., -2.], [3., 20., 1.5], [-1., 2., 22.]])
POSITIONS = np.array([[.04, .07, .03], [.15, .10, .05], [.08, .16, .11]]) @ LATTICE
SPECIES = [2, 0, 2]  # File 1 is unused. Atoms 0 and 2 have five AOs, atom 1 has one.
SHIFTS = np.array([[2, -1, 1], [-1, 2, 0], [0, -2, 3]])


def check_translated_blocks(reference, translated):
    expected = {(i, j, tuple(r + SHIFTS[i] - SHIFTS[j])): block
                for (i, j, r), block in reference.items()}
    assert expected.keys() == translated.keys()
    for key, block in expected.items():
        np.testing.assert_allclose(translated[key], block, atol=2e-10, rtol=2e-9, err_msg=str(key))


def test_grid_blocks_use_input_atom_order_and_images():
    orbitals = RadialCollection()
    orbitals.build(len(ORBITALS), ORBITALS, "o")
    mesh = (16, 16, 16)
    field = np.random.default_rng(17).normal(size=mesh)
    first = GridIntegrator(LATTICE, POSITIONS, SPECIES, orbitals, mesh)
    moved = GridIntegrator(LATTICE, POSITIONS + SHIFTS @ LATTICE, SPECIES, orbitals, mesh)
    blocks = first.local_blocks(field)
    assert blocks[0, 1, (0, 0, 0)].shape == (5, 1)
    check_translated_blocks(blocks, moved.local_blocks(field))
    np.testing.assert_allclose(first.local_matrix(field), moved.local_matrix(field), atol=2e-12)


def test_ri_blocks_use_input_atom_order_and_images():
    try:
        from pyabacus.ModuleRI import generate_ri_integrals
    except ModuleNotFoundError as error:
        if error.name not in ("pyabacus.ModuleRI", "pyabacus.ModuleRI._ri"):
            raise
        pytest.skip("wheel built without PYABACUS_RI")

    def integrals(sites):
        return generate_ri_integrals(
            LATTICE, sites, SPECIES, ORBITALS, kernel="hse", lcao_ecut=10.,
            lcao_dk=.03, kmesh_times=2., rmesh_times=1., derivatives=True,
        )

    cs, vs, dc, dv = integrals(POSITIONS)
    moved_cs, moved_vs, moved_dc, moved_dv = integrals(POSITIONS + SHIFTS @ LATTICE)
    assert cs[0, 1, (0, 0, 0)].shape[1:] == (5, 1)
    for first, second in zip((cs, vs, *dc, *dv), (moved_cs, moved_vs, *moved_dc, *moved_dv)):
        check_translated_blocks(first, second)
