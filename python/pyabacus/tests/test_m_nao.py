from __future__ import annotations

import pytest
from pyabacus import ModuleNAO as nao
from pyabacus import ModuleBase as base
import numpy as np

def test_nr():
    l = 1
    dr = 0.01
    sz = 5000
    itype = 3
    pr = -1
    izeta = 5
    symbol = "Au"
    grid = np.empty(sz, dtype=np.float64)
    f = np.empty(sz, dtype=np.float64)
    for i in range(sz):
        r = i * dr
        grid[i] = r
        f[i] = np.exp(-r)
    chi = nao.NumericalRadial()
    chi.build(l, True, sz, grid, f, pr, izeta, symbol, itype)
    assert chi.symbol == symbol
    assert chi.izeta == izeta
    assert chi.itype == itype
    assert chi.l == l
    assert chi.nr == sz
    assert chi.nk == 0
    assert chi.rmax == grid[sz-1]
    # Each property returns a copy of the entire radial array.
    rgrid = chi.rgrid
    rvalue = chi.rvalue
    for i in range(sz):
        assert(rgrid[i] == grid[i])
        assert(rvalue[i] == f[i])
    assert chi.pr == pr
    assert chi.pk == 0
    assert chi.is_fft_compliant == False 

def test_rc():
    orb_dir = '../../../tests/PP_ORB/'
    file_list = ["C_gga_8au_100Ry_2s2p1d.orb", "H_gga_8au_60Ry_2s1p.orb", "O_gga_10au_100Ry_2s2p1d.orb", "Fe_gga_9au_100Ry_4s2p2d1f.orb"]
    file_list = [orb_dir + orbfile for orbfile in file_list]
    nfile = len(file_list)

    orb = nao.RadialCollection()
    orb.build(nfile, file_list, 'o')

    assert orb.symbol(0) == 'C'
    assert orb.symbol(1) == 'H'
    assert orb.symbol(2) == 'O'
    assert orb.symbol(3) == 'Fe'

    assert orb.ntype == 4
    assert orb.lmax() == 3
    assert orb.rcut_max() == 10.0

    assert orb.nzeta(0,0) == 2
    assert orb.nzeta(1,0) == 2
    assert orb.nzeta(2,0) == 2
    assert orb.nzeta(3,0) == 4


    assert orb.nzeta_max(0) == 2
    assert orb.nzeta_max(3) == 4

    assert orb.nchi(0) == 5
    assert orb.nchi(3) == 9
    assert orb.nchi() == 22

    # not support index RadialSet now
    # support index NumericalRadial test
    assert orb(0,0,0).l == 0
    assert orb(0,1,0).l == 1
    assert orb(0,1,1).l == 1
    assert orb(0,2,0).l == 2

def test_twocenterintegrator():
    orb_dir = '../../../tests/PP_ORB/'
    file_list = ["C_gga_8au_100Ry_2s2p1d.orb", "O_gga_10au_100Ry_2s2p1d.orb"]
    file_list = [orb_dir + orbfile for orbfile in file_list]

    orb = nao.RadialCollection()
    orb.build(2, file_list, 'o')

    alpha = nao.RadialCollection()
    alpha.build(1, [file_list[0]])

    dr = 0.01  # R spacing
    rmax = max(orb.rcut_max(), alpha.rcut_max())
    cutoff = 2.0 * rmax
    nr = int(rmax / dr) + 1

    orb.set_uniform_grid(True, nr, cutoff, 'i', True)
    alpha.set_uniform_grid(True, nr, cutoff, 'i', True)

    sbt = base.SphericalBesselTransformer()
    orb.set_transformer(sbt)
    alpha.set_transformer(sbt)

    integrator = nao.TwoCenterIntegrator()
    integrator.tabulate(orb, alpha, 'S', nr, cutoff)

    overlap = integrator.snap(0, 0, 0, 0, 0, np.array([0.0, 0.0, 0.0]), False)
    assert 1 - overlap[0][0] < 1e-10
    overlap = integrator.snap(1, 0, 0, 0, 0, np.array([3.0, 3.0, 3.0]), False)
    assert abs(overlap[0][0] - 0.031136758774787342) < 1e-10

    bra = orb.orbital_indices(1)[::3]
    ket = alpha.orbital_indices(0)
    distances = np.array([[0., 0., 0.], [.6, -.2, .1], [2*cutoff, 0., 0.]])
    block, grad = integrator.calculate_batch(bra, ket, distances, cal_grad=True)
    for i, displacement in enumerate(distances):
        for j, label in enumerate(bra):
            snap = np.asarray(integrator.snap(*label, 0, displacement, True))
            np.testing.assert_array_equal(block[i, j], snap[0])
            np.testing.assert_array_equal(grad[i, j], snap[1:].T)
    picks = [2, 0, 1]
    values, grads = integrator.calculate_batch(bra[picks].astype(np.int64), ket[picks], distances,
                                              cal_grad=True, pairwise=True)
    np.testing.assert_array_equal(values, block[np.arange(3), picks, picks])
    np.testing.assert_array_equal(grads, grad[np.arange(3), picks, picks])
    empty, off = integrator.calculate_batch(bra, ket[:0], distances)
    assert empty.shape == (3, len(bra), 0) and off is None
    empty, grads = integrator.calculate_batch(bra[:0], ket[:0], distances[:0], cal_grad=True, pairwise=True)
    assert empty.shape == (0,) and grads.shape == (0, 3)
    with pytest.raises(ValueError, match="same number"):
        integrator.calculate_batch(bra[:1], ket[:1], distances, pairwise=True)
    for invalid in ([[1, 0, 999, 0]], [[0, -1, 0, 0]], [[0, 0, 0, -1]], [[42, 0, 0, 0]],
                    [[2**34, 0, 0, 0]], [[0.1, 0, 0, 0]]):
        with pytest.raises(ValueError, match="orbital label"):
            integrator.calculate_batch(invalid, ket, distances)
    with pytest.raises(ValueError, match="finite"):
        integrator.calculate_batch(bra, ket, [[np.nan, 0, 0]])
