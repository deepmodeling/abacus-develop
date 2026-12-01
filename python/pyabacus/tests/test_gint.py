from pathlib import Path

import numpy as np
import pytest

from pyabacus.ModuleGint import GridIntegrator
from pyabacus.ModuleNAO import RadialCollection


@pytest.fixture(scope="module")
def orbitals():
    basis = RadialCollection()
    source = Path(__file__).resolve().parents[3] / "tests/PP_ORB/H_gga_6au_60Ry_1s.orb"
    basis.build(1, [str(source)], "o")
    return basis


def test_grid_samples_use_gint_orbitals(orbitals):
    lattice = np.eye(3) * 16
    mesh = (16, 2, 2)
    grid = GridIntegrator(lattice, [[0, 0, 0]], [0], orbitals, mesh)
    values = np.zeros(np.prod(mesh))
    slopes = values.copy()
    images = set()
    for indices, blocks in grid.tiles(7, gradients=True):
        for block in blocks:
            values[indices] += block.values[:, 0]
            slopes[indices] += block.gradients[0, :, 0]
            images.add(block.translation)
    radial = orbitals(0, 0, 0)
    radius = np.asarray(radial.rgrid)
    psi = np.asarray(radial.rvalue)
    expected = np.interp(1.0, radius, psi) / np.sqrt(4 * np.pi)
    np.testing.assert_allclose(values.reshape(mesh)[[1, 15], 0, 0], expected, atol=1e-9)
    assert (1, 0, 0) in images
    np.testing.assert_allclose(slopes.reshape(mesh)[1, 0, 0], -slopes.reshape(mesh)[15, 0, 0])
    h = radius[1] - radius[0]
    deriv = (np.interp(1.0 + h, radius, psi) - np.interp(1.0 - h, radius, psi)) / (2 * h)
    np.testing.assert_allclose(slopes.reshape(mesh)[1, 0, 0], deriv / np.sqrt(4 * np.pi), rtol=1e-3)


def test_density_projection_and_cell_images(orbitals):
    lattice = np.array([[5.0, 0, 0], [1.2, 4.5, 0], [0.3, 0.4, 6.0]])
    sites = np.array([[0.2, 0.1, 0.3], [2.1, 1.8, 2.3]])
    mesh = (6, 5, 7)
    grid = GridIntegrator(lattice, sites, [0, 0], orbitals, mesh)
    field = np.cos(np.arange(np.prod(mesh))).reshape(mesh)
    dm = np.array([[0.2, 0.5], [0.5, 1.0]])
    matrix = grid.local_matrix(field, block_size=19)
    density = grid.density(dm, block_size=43)
    blocks = grid.local_blocks(field, block_size=29)
    folded = np.zeros_like(matrix)
    for (i, j, translation), block in blocks.items():
        folded[i, j] += block[0, 0]
    assert abs(blocks[0, 1, (-1, 0, 0)][0, 0]) > 1e-8
    np.testing.assert_allclose(folded, matrix, atol=1e-12)
    np.testing.assert_allclose(blocks[0, 1, (-1, 0, 0)], blocks[1, 0, (1, 0, 0)].T, atol=1e-13)
    oriented = {(0, 1, (-1, 0, 0)): np.array([[1.7]])}
    rho_oriented = grid.density_from_blocks(oriented)
    expected = 1.7 * blocks[0, 1, (-1, 0, 0)][0, 0]
    np.testing.assert_allclose(grid.grid_weight * np.sum(rho_oriented * field), expected, atol=1e-13)
    repeated_dm = {key: dm[key[0]:key[0]+1, key[1]:key[1]+1] for key in blocks}
    np.testing.assert_allclose(grid.density_from_blocks(repeated_dm), density, atol=1e-13)
    np.testing.assert_allclose(matrix, matrix.T, atol=1e-14)
    np.testing.assert_allclose(np.trace(matrix @ dm), grid.grid_weight * np.sum(field * density))
    sites[0] += lattice[1]
    moved = GridIntegrator(lattice, sites, [0, 0], orbitals, mesh)
    np.testing.assert_allclose(moved.local_matrix(field), matrix, atol=1e-12)
    with pytest.raises(ValueError, match="shape"):
        grid.local_matrix(field.ravel())
    with pytest.raises(ValueError, match="real"):
        grid.density(dm.astype(complex))
    with pytest.raises(ValueError, match="species"):
        GridIntegrator(lattice, sites, [0, -1], orbitals, mesh)


def test_disjoint_supports_in_same_tile(orbitals):
    lattice = np.eye(3) * 50.0
    mesh = (25, 3, 3)
    grid = GridIntegrator(lattice, [[2, 0, 0], [20, 0, 0]], [0, 0], orbitals, mesh)
    field = np.zeros(mesh)
    expected = {(0, 0, (0, 0, 0)), (1, 1, (0, 0, 0))}
    assert grid.local_blocks(field, block_size=7).keys() == expected
    assert grid.local_blocks(field, block_size=1000).keys() == expected
