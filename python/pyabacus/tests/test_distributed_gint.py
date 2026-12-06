"""Run under mpiexec -n 4 for a two-dimensional AO process grid."""
import os
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest

from pyabacus.ModuleGint import DistributedGridIntegrator, GridIntegrator
from pyabacus.ModuleNAO import RadialCollection


def test_distributed_ao_matrices():
    MPI = pytest.importorskip("mpi4py.MPI")
    world = MPI.COMM_WORLD
    if world.size < 2:
        pytest.skip("requires multiple MPI ranks")
    comm = world.Split(0, -world.rank)
    try:
        _compare_layouts(comm, MPI.Compute_dims(world.size, 2))
    finally:
        comm.Free()


def _compare_layouts(comm, process_grid):
    paths = Path(__file__).resolve().parents[3] / "tests/PP_ORB"
    ao = RadialCollection()
    ao.build(1, [str(paths / "Si_dojo_6au_sz.orb")], "o")
    mesh = (23, 12, 16)
    args = (12*np.eye(3), [[0., 0., 0.], [3., 1., 0.]], [0, 0], ao, mesh)
    device = os.environ.get("PYABACUS_TEST_GRID_DEVICE", "cpu")
    grid = DistributedGridIntegrator(*args, comm=comm, process_grid=process_grid, block_size=3, device=device)
    full = GridIntegrator(*args)
    rng = np.random.default_rng(44)
    field = rng.normal(size=mesh)
    density = rng.normal(size=(full.nao, full.nao))
    local_ix = np.ix_(grid.rows, grid.cols)
    np.testing.assert_allclose(grid.density(density[local_ix]), full.density(density)[grid.grid_slice], atol=2e-12)
    full_rho, full_tau = full.density_and_kinetic_density(density)
    with patch.object(grid, "_exchange", wraps=grid._exchange) as exchange:
        rho, tau = grid.density_and_kinetic_density(density[local_ix])
        assert exchange.call_count == 1
    np.testing.assert_allclose(rho, full_rho[grid.grid_slice], atol=2e-12)
    np.testing.assert_allclose(tau, full_tau[grid.grid_slice], atol=2e-12)
    np.testing.assert_allclose(grid.kinetic_density(density[local_ix]), full.kinetic_density(density)[grid.grid_slice],
                               atol=2e-12)
    np.testing.assert_allclose(grid.local_matrix(field[grid.grid_slice]), full.local_matrix(field)[local_ix], atol=2e-12)

    v = full.cal_gint_vl(field)
    dm = rng.normal(size=v.shape)
    local_h = grid.local_blocks(field[grid.grid_slice])
    local_dm = {}
    offsets = full._offsets
    for i, j, r, start, nr, nc in full.block_layout:
        key = (i, j, r)
        if key in local_h:
            row = grid.rows[(grid.rows >= offsets[i]) & (grid.rows < offsets[i+1])] - offsets[i]
            col = grid.cols[(grid.cols >= offsets[j]) & (grid.cols < offsets[j+1])] - offsets[j]
            ix = np.ix_(row, col)
            span = slice(start, start+nr*nc)
            np.testing.assert_allclose(local_h[key], v[span].reshape(nr,nc)[ix], atol=2e-12)
            local_dm[key] = dm[span].reshape(nr,nc)[ix]
    np.testing.assert_allclose(grid.density_from_blocks(local_dm),
                               full.cal_gint_rho(dm)[grid.grid_slice], atol=2e-12)

    # A global symmetric DM generally gives rectangular, nonsymmetric rank-local pieces.
    symmetric = density + density.T
    reference = full.density(symmetric)
    np.testing.assert_allclose(full.density(symmetric, symmetric=True), reference, atol=2e-12)
    np.testing.assert_allclose(grid.density(symmetric[local_ix], symmetric=True), reference[grid.grid_slice], atol=2e-12)

    # Blocks of a real potential obey H(i,j,R) = H(j,i,-R).T with image-dependent entries.
    reference = full.cal_gint_rho(v)
    np.testing.assert_allclose(full.density_from_blocks(full.local_blocks(field), symmetric=True), reference, atol=2e-12)
    np.testing.assert_allclose(grid.density_from_blocks(local_h, symmetric=True), reference[grid.grid_slice], atol=2e-12)

    blocks = full.local_blocks(field)
    ref_tau = full.cal_gint_tau(v)
    rho, tau = full.density_and_kinetic_density_from_blocks(blocks, symmetric=True)
    np.testing.assert_allclose(rho, reference, atol=2e-12)
    np.testing.assert_allclose(tau, ref_tau, atol=2e-12)
    np.testing.assert_allclose(full.kinetic_density_from_blocks(blocks), ref_tau, atol=2e-12)
    with patch.object(grid, "_exchange", wraps=grid._exchange) as exchange:
        rho, tau = grid.density_and_kinetic_density_from_blocks(local_h, symmetric=True)
        assert exchange.call_count == 1
    np.testing.assert_allclose(rho, reference[grid.grid_slice], atol=2e-12)
    np.testing.assert_allclose(tau, ref_tau[grid.grid_slice], atol=2e-12)
    np.testing.assert_allclose(grid.kinetic_density_from_blocks(local_h), ref_tau[grid.grid_slice], atol=2e-12)
