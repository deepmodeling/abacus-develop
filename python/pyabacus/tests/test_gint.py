from itertools import product
from pathlib import Path
import weakref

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


@pytest.fixture(scope="module")
def mixed_orbitals():
    files = Path(__file__).resolve().parents[3] / "tests/PP_ORB"
    basis = RadialCollection()
    basis.build(2, [str(files / "H_gga_6au_60Ry_1s.orb"), str(files / "Si_dojo_6au_sz.orb")], "o")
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


def test_tile_image_catalog_respects_unwrapped_centres(mixed_orbitals):
    lattice = np.array([[12., 0., 0.], [2., 11., 0.], [-1., .7, 12.]])
    sites = np.array([[2.1, -.15, .07], [-1.2, .23, .31]]) @ lattice
    mesh = (7, 5, 6)
    grid = GridIntegrator(lattice, sites, [1, 0], mixed_orbitals, mesh)
    points = np.indices(mesh).reshape(3, -1).T / mesh @ lattice
    # Enumerate translations independently of Gint's wrapped, species-grouped atom list.
    expected = {}
    for atom, species in enumerate((1, 0)):
        for delta in product(range(-1, 2), repeat=3):
            translation = np.asarray(delta) - np.floor(sites[atom] @ np.linalg.inv(lattice)).astype(int)
            relative = points - (sites[atom] + translation @ lattice)
            inside = np.linalg.norm(relative, axis=1) <= mixed_orbitals.rcut_max(species)
            if inside.any():
                expected[atom, tuple(translation)] = inside
    for tile in grid.tiles(11, gradients=False):
        reference = {key: mask[tile.points] for key, mask in expected.items() if mask[tile.points].any()}
        assert [(image.atom, image.translation) for image in tile.images] == sorted(reference)
        for image in tile.images:
            np.testing.assert_array_equal(image.support, reference[image.atom, image.translation])
            assert image.gradients is None
            assert image.values.shape == (len(image.support), image.orbitals.stop-image.orbitals.start)


def test_native_image_keeps_its_evaluator_alive(orbitals):
    grid = GridIntegrator(16*np.eye(3), [[0, 0, 0]], [0], orbitals, (8, 8, 8))
    # The binding returns references to GintAtoms owned by the native grid.
    owner = weakref.ref(grid._native)
    image = grid._native.sampling_images()[0][2]
    delta = np.array([[1., 0., 0.]])
    expected, _ = image.evaluate(delta, False)
    del grid
    assert owner() is not None
    values, _ = image.evaluate(delta, False)
    assert expected[0, 0] != 0.
    np.testing.assert_array_equal(values, expected)
    del image
    assert owner() is None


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


def test_empty_grid_matrix(orbitals):
    mesh = (2, 2, 2)
    grid = GridIntegrator(100 * np.eye(3), [[24., 24., 24.]], [0], orbitals, mesh)
    field = np.ones(mesh)
    assert grid.block_layout == ()
    np.testing.assert_array_equal(grid.cal_gint_vl(field), np.empty(0))
    np.testing.assert_array_equal(grid.cal_gint_rho(np.empty(0)), np.zeros(mesh))
    np.testing.assert_array_equal(grid.cal_gint_tau(np.empty(0)), np.zeros(mesh))
    rho, kinetic = grid.cal_gint_rho_tau(np.empty((2, 0)))
    np.testing.assert_array_equal(rho, np.zeros((2, *mesh)))
    np.testing.assert_array_equal(kinetic, rho)
    np.testing.assert_array_equal(grid.local_matrix(field), [[0.]])
    np.testing.assert_array_equal(grid.density([[1.]]), np.zeros(mesh))


def test_disjoint_supports_in_same_tile(orbitals):
    lattice = np.eye(3) * 50.0
    mesh = (25, 3, 3)
    grid = GridIntegrator(lattice, [[2, 0, 0], [20, 0, 0]], [0, 0], orbitals, mesh)
    field = np.zeros(mesh)
    expected = {(0, 0, (0, 0, 0)), (1, 1, (0, 0, 0))}
    assert grid.local_blocks(field, block_size=7).keys() == expected
    assert grid.local_blocks(field, block_size=1000).keys() == expected


def reference_blocks(grid, field):
    """Independent sum over physical AO images, including the sign of the ket translation."""
    values = field.ravel()
    result = {}
    for tile in grid.tiles(block_size=28):
        weight = grid.grid_weight * values[tile.points, None]
        for bra in tile.images:
            for ket in tile.images:
                if np.any(bra.support & ket.support):
                    translation = tuple(b - a for a, b in zip(bra.translation, ket.translation))
                    key = (bra.atom, ket.atom, translation)
                    block = bra.values.T @ (weight * ket.values)
                    result[key] = result.get(key, 0.0) + block
    return result


def test_distinct_ao_centres_at_same_position(orbitals):
    mesh = (8, 8, 8)
    grid = GridIntegrator(16 * np.eye(3), np.zeros((2, 3)), [0, 0], orbitals, mesh)
    matrix = grid.local_matrix(np.ones(mesh))
    assert matrix[0, 0] > 0.5
    np.testing.assert_allclose(matrix, np.full((2, 2), matrix[0, 0]), atol=1e-13)


def test_roundoff_at_periodic_boundary(orbitals):
    lattice = np.diag([8., 9., 10.])
    sites = np.array([[0., 0., 0.], [3.1, 2.7, 3.]])
    mesh = (12, 12, 12)
    exact = GridIntegrator(lattice, sites, [0, 0], orbitals, mesh)
    # Reconstructing Cartesian sites in a nonorthogonal cell can give this
    # tiny negative fraction, for which adding one rounds to exactly one.
    sites[0, 0] = -1e-17
    close = GridIntegrator(lattice, sites, [0, 0], orbitals, mesh)
    field = np.cos(np.arange(np.prod(mesh)) * 0.13).reshape(mesh)
    vl = exact.cal_gint_vl(field)
    assert close.block_layout == exact.block_layout
    np.testing.assert_allclose(close.cal_gint_vl(field), vl, atol=1e-13)
    dm = np.random.default_rng(17).normal(size=vl.size)
    np.testing.assert_allclose(close.cal_gint_rho(dm), exact.cal_gint_rho(dm), atol=1e-13)


@pytest.fixture(scope="module", params=["cpu", "cuda"])
def meta_gga_fields(mixed_orbitals, request):
    """Two occupied Bloch orbitals and their independent real-space densities."""
    from pyabacus.ModuleGint import cuda_available

    if request.param == "cuda" and not cuda_available():
        pytest.skip("requires the CUDA Gint backend and a CUDA device")
    lattice = np.array([[8., 0., 0.], [1., 9., 0.], [-1., .5, 7.]])
    mesh = (9, 8, 7)
    sites = np.array([[.91, .20, .41], [.18, .34, .46]]) @ lattice
    grid = GridIntegrator(lattice, sites, [1, 0], mixed_orbitals, mesh, device=request.param)
    k = 2 * np.pi * np.array([.23, -.17, .12])
    occupations = np.array([[.9, .35], [.25, .6]])
    rng = np.random.default_rng(28)
    coeff = rng.normal(size=(grid.nao, 2)) + 1j * rng.normal(size=(grid.nao, 2))
    # The first site has a Si s,p basis and the second has one H s orbital.
    ao = (slice(0, 4), slice(4, 5))
    dm = np.empty((2, sum(nr*nc for *_, nr, nc in grid.block_layout)))
    for i, j, r, start, nr, nc in grid.block_layout:
        block = (coeff[ao[i]].conj() * occupations[:, None, :]) @ coeff[ao[j]].T
        dm[:, start:start+nr*nc] = (np.exp(1j * (k @ r)) * block).real.reshape(2, -1)
    dm.setflags(write=False)
    psi = np.zeros((np.prod(mesh), 2), dtype=complex)
    grad = np.zeros((3, *psi.shape), dtype=complex)
    for points, images in grid.tiles(53, gradients=True):
        for image in images:
            c = np.exp(1j * (k @ image.translation)) * coeff[image.orbitals]
            psi[points] += image.values @ c
            grad[:, points] += image.gradients @ c
    rho = (occupations @ (abs(psi)**2).T).reshape(2, *mesh)
    kinetic = (occupations @ (abs(grad)**2).sum(axis=0).T).reshape(2, *mesh)
    drho = 2 * np.einsum("sn,pn,apn->sap", occupations, psi.conj(), grad).real
    sigma = np.stack([np.sum(drho[a] * drho[b], axis=0) for a, b in [(0, 0), (0, 1), (1, 1)]], axis=1)
    return grid, dm, rho, kinetic, sigma


def test_meta_gga_fields_from_bloch_orbitals(meta_gga_fields):
    grid, dm, rho, kinetic, _ = meta_gga_fields
    for symmetric in (False, True):
        actual_rho, actual_kinetic = grid.cal_gint_rho_tau(dm, symmetric=symmetric)
        np.testing.assert_allclose(actual_rho, rho, atol=3e-12)
        np.testing.assert_allclose(actual_kinetic, kinetic, atol=3e-12)
        np.testing.assert_allclose(grid.cal_gint_rho(dm, symmetric=symmetric), rho, atol=3e-12)
        np.testing.assert_allclose(grid.cal_gint_tau(dm, symmetric=symmetric), kinetic, atol=3e-12)
    # Move the reversed inter-atom blocks into the forward orientation.
    # The full contraction is identical, while the symmetric shortcut would double-count or omit them.
    directed = dm[0].copy()
    for i, j, _, start, nr, nc in grid.block_layout:
        if i != j:
            directed[start:start+nr*nc] *= 2 if i < j else 0
    r, t = grid.cal_gint_rho_tau(directed)
    np.testing.assert_allclose(r, rho[0], atol=3e-12)
    np.testing.assert_allclose(t, kinetic[0], atol=3e-12)
    np.testing.assert_allclose(grid.cal_gint_tau(dm[0]), kinetic[0], atol=3e-12)
    np.testing.assert_allclose(grid.cal_gint_rho_tau(dm[:1])[1], kinetic[:1], atol=3e-12)
    with pytest.raises(ValueError, match="shape"):
        grid.cal_gint_tau(dm[:, :-1])
    with pytest.raises(ValueError, match="spin"):
        grid.cal_gint_rho_tau(np.repeat(dm[:1], 3, axis=0))
    with pytest.raises(ValueError, match="real"):
        grid.cal_gint_tau(dm.astype(complex))


@pytest.mark.parametrize("device", ["cpu", "cuda"])
def test_kinetic_density_at_orbital_cutoff(mixed_orbitals, device):
    from pyabacus.ModuleGint import cuda_available

    if device == "cuda" and not cuda_available():
        pytest.skip("requires the CUDA Gint backend and a CUDA device")
    mesh = (8, 2, 2)
    grid = GridIntegrator(16*np.eye(3), [[0, 0, 0], [5, 0, 0]], [1, 0], mixed_orbitals, mesh, device=device)
    # At x=6 Bohr the Si p gradient is at its tabulated endpoint and overlaps the H s gradient.
    point = (3, 0, 0)
    idx = np.ravel_multi_index(point, mesh)
    tile = next(grid.tiles(np.prod(mesh), gradients=True))
    si, h = [img for img in tile.images if img.translation == (0, 0, 0)]
    expected = si.gradients[:, idx].sum(axis=1) @ h.gradients[:, idx, 0]
    dm = np.zeros((grid.nao, grid.nao))
    dm[:4, 4] = dm[4, :4] = 0.5
    assert abs(expected) > 1e-9
    assert grid.kinetic_density(dm)[point] == pytest.approx(expected, abs=1e-14)
    rho, kinetic = grid.density_and_kinetic_density(dm)
    assert rho[point] == pytest.approx(si.values[idx].sum() * h.values[idx, 0], abs=1e-14)
    assert kinetic[point] == pytest.approx(expected, abs=1e-14)


def test_external_meta_gga_libxc(meta_gga_fields):
    """Pass both public grid fields to the spin-polarized r2SCAN exchange functional."""
    import ctypes
    from ctypes.util import find_library

    path = find_library("xc")
    if path is None:
        pytest.skip("requires LibXC for the external meta-GGA call")
    xc = ctypes.CDLL(path)
    xc.xc_functional_get_number.argtypes = [ctypes.c_char_p]
    number = xc.xc_functional_get_number(b"MGGA_X_R2SCAN")
    if number <= 0:
        pytest.skip("installed LibXC does not include r2SCAN")
    xc.xc_func_alloc.restype = ctypes.c_void_p
    xc.xc_func_init.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int]
    xc.xc_func_end.argtypes = xc.xc_func_free.argtypes = [ctypes.c_void_p]
    xc.xc_func_end.restype = xc.xc_func_free.restype = None
    array = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    xc.xc_mgga_exc_vxc.argtypes = [ctypes.c_void_p, ctypes.c_size_t] + [array] * 9
    xc.xc_mgga_exc_vxc.restype = None

    grid, dm, ref_rho, ref_kinetic, sigma = meta_gga_fields
    def evaluate(func, rho, tau):
        # LibXC takes interleaved spin components at each grid point.
        rho = np.ascontiguousarray(rho.reshape(2, -1).T)
        tau = np.ascontiguousarray(tau.reshape(2, -1).T)
        lapl = np.zeros_like(rho)
        exc = np.empty(len(rho))
        v_tau = np.empty_like(tau)
        xc.xc_mgga_exc_vxc(func, len(rho), rho, sigma, lapl, tau, exc,
                           np.empty_like(rho), np.empty_like(sigma), np.empty_like(lapl), v_tau)
        return grid.grid_weight * (rho.sum(axis=1) @ exc), v_tau

    func = xc.xc_func_alloc()
    assert func
    if xc.xc_func_init(func, number, 2) != 0:
        xc.xc_func_free(func)
        pytest.fail("could not initialize spin-polarized r2SCAN exchange")
    try:
        expected_energy, expected_v_tau = evaluate(func, ref_rho, 0.5 * ref_kinetic)
        rho, kinetic = grid.cal_gint_rho_tau(dm, symmetric=True)
        energy, v_tau = evaluate(func, rho, 0.5 * kinetic)
        assert energy == pytest.approx(expected_energy, rel=1e-11)
        np.testing.assert_allclose(v_tau, expected_v_tau, rtol=1e-8, atol=2e-10)
        wrong_energy, _ = evaluate(func, rho, kinetic)
        assert abs(wrong_energy - energy) > 1e-5
    finally:
        xc.xc_func_end(func)
        xc.xc_func_free(func)


@pytest.mark.parametrize("device", ["cpu", "cuda"])
def test_native_packed_integrals_and_context_lifetime(orbitals, mixed_orbitals, device, monkeypatch):
    from pyabacus.ModuleGint import cuda_available

    if device == "cuda" and not cuda_available():
        pytest.skip("requires the CUDA Gint backend and a CUDA device")
    lattice = np.array([[10., 0., 0.], [-1., 11., 0.], [1.3, -2., 12.]])
    sites = np.array([[1.12, .19, .28], [.43, -.27, .37], [.76, .65, .63]]) @ lattice
    mesh = (8, 9, 10)
    a = GridIntegrator(lattice, sites, [1, 0, 1], mixed_orbitals, mesh, device=device)
    field = np.cos(0.31 * np.arange(np.prod(mesh))).reshape(mesh)
    ref = reference_blocks(a, field)
    # A different cell/mesh with a shorter AO basis must not replace A's geometry.
    b = GridIntegrator(14 * np.eye(3), [[0., 0., 0.]], [0], orbitals, (10, 8, 6), device=device)
    # The integral entry points must remain independent of Python tile iteration.
    def no_python_tiles(*args, **kwargs):
        pytest.fail("the native integral called the Python reference evaluator")

    monkeypatch.setattr(GridIntegrator, "tiles", no_python_tiles)
    # A nonsymmetric DM detects a backend that silently takes the Hermitian shortcut.
    dm = np.random.default_rng(7).standard_normal(sum(rows * cols for *_, rows, cols in a.block_layout))
    snapshot = dm.copy()
    dm.setflags(write=False)
    rho = a.cal_gint_rho(dm)
    force = a.cal_gint_fvl(field, dm)
    vl = a.cal_gint_vl(field)
    seen = set()
    for i, j, translation, offset, rows, cols in a.block_layout:
        key = (i, j, tuple(translation))
        block = vl[offset:offset + rows * cols].reshape(rows, cols)
        np.testing.assert_allclose(block, ref.get(key, 0.0), atol=2e-12)
        seen.add(key)
    assert ref.keys() <= seen
    np.testing.assert_allclose(a.cal_gint_fvl(field, dm), force, atol=3e-12)
    np.testing.assert_allclose(a.grid_weight * np.sum(rho * field), dm @ vl, atol=3e-12)
    rho_symmetric = a.cal_gint_rho(vl, symmetric=True)
    np.testing.assert_allclose(rho_symmetric, a.cal_gint_rho(vl), atol=3e-12)
    # Compare dense Gamma and packed calls on the same workspace in input
    # Si/H/Si order (4/1/4 AOs). Each directed DM block applies to all images.
    starts = (0, 4, 5)
    dense_dm = np.random.default_rng(8).standard_normal((a.nao, a.nao))
    folded = np.zeros_like(dense_dm)
    repeated = np.empty_like(vl)
    for i, j, _, offset, rows, cols in a.block_layout:
        dense = np.s_[starts[i]:starts[i]+rows, starts[j]:starts[j]+cols]
        packed = slice(offset, offset + rows * cols)
        folded[dense] += vl[packed].reshape(rows, cols)
        repeated[packed] = dense_dm[dense].ravel()
    np.testing.assert_allclose(a.local_matrix(field), folded, atol=2e-12)
    np.testing.assert_allclose(a.density(dense_dm), a.cal_gint_rho(repeated), atol=3e-12)
    dense_spins = np.stack([dense_dm, dense_dm.T])
    rho_spins, tau_spins = a.density_and_kinetic_density(dense_spins)
    np.testing.assert_allclose(rho_spins[0], a.cal_gint_rho(repeated), atol=3e-12)
    np.testing.assert_allclose(tau_spins[0], a.cal_gint_tau(repeated), atol=3e-12)
    np.testing.assert_allclose(tau_spins, a.kinetic_density(dense_spins), atol=3e-12)
    unit_potential = np.ones((10, 8, 6))
    vb = b.cal_gint_vl(unit_potential)
    assert b.grid_weight * b.cal_gint_rho(vb).sum() == pytest.approx(vb @ vb)
    del b
    np.testing.assert_allclose(a.cal_gint_vl(2 * field), 2 * vl, atol=2e-12)
    np.testing.assert_allclose(a.cal_gint_rho(-dm), -rho, atol=3e-12)
    np.testing.assert_equal(a.cal_gint_rho(np.zeros_like(dm)), np.zeros(mesh))
    np.testing.assert_array_equal(dm, snapshot)


@pytest.mark.parametrize("device", ["cpu", "cuda"])
def test_local_gradient_blocks_and_force(mixed_orbitals, device):
    from pyabacus.ModuleGint import cuda_available

    if device == "cuda" and not cuda_available():
        pytest.skip("requires the CUDA Gint backend and a CUDA device")
    lattice = np.array([[10., 0., 0.], [-1., 11., 0.], [1.3, -2., 12.]])
    sites = np.array([[1.12, .19, .28], [.43, -.27, .37], [.76, .65, .63]]) @ lattice
    mesh = (8, 9, 10)
    grid = GridIntegrator(lattice, sites, [1, 0, 1], mixed_orbitals, mesh, device=device)
    field = np.cos(0.17 * np.arange(np.prod(mesh))).reshape(mesh)
    grad = grid.cal_gint_dvlocal(field)
    # Build the one-sided reference on physical images before collecting translations.
    blocks = {(i, j, r): (offset, rows, cols)
              for i, j, r, offset, rows, cols in grid.block_layout}
    assert grad.shape == (3, sum(rows * cols for _, rows, cols in blocks.values()))
    reference = np.zeros_like(grad)
    for tile in grid.tiles(64, gradients=True):
        weight = grid.grid_weight * field.ravel()[tile.points]
        for bra in tile.images:
            for ket in tile.images:
                if np.any(bra.support & ket.support):
                    r = tuple(b - a for a, b in zip(bra.translation, ket.translation))
                    offset, rows, cols = blocks[bra.atom, ket.atom, r]
                    block = (bra.values.T * weight) @ ket.gradients
                    reference[:, offset:offset + rows * cols] += block.reshape(3, -1)
    # tiles() uses the VL radial-value interpolant. DVLOCAL uses the value
    # interpolated by the derivative kernel, which agrees to interpolation accuracy.
    np.testing.assert_allclose(grad, reference, atol=2e-8, rtol=2e-5)

    # A signed, directed DM tests both the native doubling and the destination
    # atom. Internal species order differs from the input order for this cell.
    dm = np.random.default_rng(19).standard_normal(grad.shape[1])
    dm.setflags(write=False)
    expected = np.zeros((len(sites), 3))
    for (_, ket, _), (offset, rows, cols) in blocks.items():
        sl = slice(offset, offset + rows * cols)
        expected[ket] += 2 * (grad[:, sl] @ dm[sl])
    force = grid.cal_gint_fvl(field, dm)
    np.testing.assert_allclose(force, expected, atol=3e-11)
    np.testing.assert_allclose(grid.cal_gint_dvlocal(-field), -grad, atol=2e-12)
    np.testing.assert_allclose(grad, reference, atol=2e-8, rtol=2e-5)
    field2 = np.sin(field)
    dm2 = np.roll(dm, 7)
    summed = grid.cal_gint_fvl(np.stack([field, field2]), np.stack([dm, dm2]))
    np.testing.assert_allclose(summed, force + grid.cal_gint_fvl(field2, dm2), atol=3e-11)
    np.testing.assert_equal(grid.cal_gint_fvl(field, np.zeros_like(dm)), np.zeros_like(force))
    np.testing.assert_allclose(grid.cal_gint_dvlocal(-field), -grad, atol=2e-12)

    with pytest.raises(ValueError, match="shape"):
        grid.cal_gint_dvlocal(field.ravel())
    with pytest.raises(ValueError, match="shape"):
        grid.cal_gint_fvl(np.stack([field, field]), dm[None])
    with pytest.raises(ValueError, match="spin"):
        grid.cal_gint_fvl(np.stack([field] * 3), np.stack([dm] * 3))
    with pytest.raises(ValueError, match="real"):
        grid.cal_gint_fvl(field, dm.astype(complex))


def test_local_ao_force_and_ket_gradient_against_displacement(orbitals):
    # Move just the ket of an intercell pair, keeping the mesh potential fixed.
    lattice = np.diag([10., 9., 11.])
    sites = np.array([[1.2, 2.25, 2.55], [8.85, 2.68, 3.13]])
    mesh = (12, 11, 10)
    field = np.sin(0.19 * np.arange(np.prod(mesh))).reshape(mesh)
    direction = np.array([-.64, .8, .37])
    step = 1e-4  # Bohr
    delta = np.zeros_like(sites)
    delta[1] = step * direction
    forward = (0, 1, (-1, 0, 0))
    reverse = (1, 0, (1, 0, 0))

    def matrix_pair(positions):
        grid = GridIntegrator(lattice, positions, [0, 0], orbitals, mesh)
        blocks = grid.local_blocks(field)
        return np.array([blocks[forward][0, 0], blocks[reverse][0, 0]])

    derivative = (matrix_pair(sites + delta) - matrix_pair(sites - delta)) / (2 * step)
    grid = GridIntegrator(lattice, sites, [0, 0], orbitals, mesh)
    offsets = {(i, j, r): offset for i, j, r, offset, _, _ in grid.block_layout}
    grad = grid.cal_gint_dvlocal(field)
    np.testing.assert_allclose(direction @ grad[:, offsets[forward]], -derivative[0], atol=1e-8)
    # Symmetric signed DM gives minus the centre derivative of its V matrix contraction.
    dm = np.zeros(grad.shape[1])
    weight = -1.4
    dm[[offsets[forward], offsets[reverse]]] = weight
    projected_force = grid.cal_gint_fvl(field, dm)[1] @ direction
    np.testing.assert_allclose(projected_force, -weight * derivative.sum(), atol=1e-8)


def test_rectangular_subgrid(orbitals):
    mesh = (13, 12, 10)
    args = (np.eye(3)*16, [[0, 0, 0]], [0], orbitals, mesh)
    full = GridIntegrator(*args)
    dm = np.eye(full.nao)
    field = np.random.default_rng(9).random(mesh)
    dense = np.zeros_like(dm)
    for box in product((slice(0, 5), slice(5, 13)), (slice(0, 7), slice(7, 12)),
                       (slice(0, 3), slice(3, 10))):
        grid = GridIntegrator(*args, grid_slice=box)
        np.testing.assert_allclose(grid.density(dm), full.density(dm)[box], atol=1e-13)
        dense += grid.local_matrix(field[box])
    np.testing.assert_allclose(dense, full.local_matrix(field), atol=1e-13)
