from importlib.util import find_spec
from pathlib import Path

import numpy as np
import pytest

# The base wheel deliberately has no LibRI dependency. An enabled but broken
# extension must fail to import during collection.
if find_spec("pyabacus.ModuleRI") is None:
    pytest.skip("RI module was not installed", allow_module_level=True)
try:
    from pyabacus.ModuleRI import RIIntegrator, generate_ri_integrals
except ModuleNotFoundError as error:
    if error.name != "pyabacus.ModuleRI._ri":
        raise
    pytest.skip("wheel built without PYABACUS_RI", allow_module_level=True)

ORBITAL = Path(__file__).resolve().parents[3] / "tests/PP_ORB/H_gga_6au_60Ry_1s.orb"


def hydrogen_pair(positions, kernel, derivatives):
    return generate_ri_integrals(
        20 * np.eye(3), positions, [0, 0], [ORBITAL], kernel=kernel, lcao_ecut=10,
        lcao_dk=0.03, kmesh_times=2, rmesh_times=1, derivatives=derivatives,
    )


@pytest.mark.parametrize("kernel", ["hf", "hse"])
def test_relative_cartesian_derivative(kernel):
    positions = np.array([[0.0, 0.0, 0.0], [2.0, 0.3, 0.0]])
    key = (0, 1, (0, 0, 0))
    c, v, dc, dv = hydrogen_pair(positions, kernel, True)
    assert c[key].shape == (1, 1, 1) and v[key].shape == (1, 1)
    step = 0.0005
    delta = np.array([[0., 0., 0.], [step, 0., 0.]])
    plus = hydrogen_pair(positions + delta, kernel, False)
    minus = hydrogen_pair(positions - delta, kernel, False)
    assert plus[2] == plus[3] == ({}, {}, {})
    for i, (value, derivative) in enumerate(((c, dc), (v, dv))):
        assert not value[key].flags.writeable
        assert np.max(np.abs(derivative[0][key])) > 0.01
        diff = (plus[i][key] - minus[i][key]) / (2 * step)
        np.testing.assert_allclose(derivative[0][key], diff, rtol=1e-5, atol=2e-7)

    translated = positions.copy()
    translated[1, 0] += 20.0
    shifted = hydrogen_pair(translated, kernel, False)
    for original, moved in zip((c, v), shifted[:2]):
        np.testing.assert_allclose(original[key], moved[0, 1, (-1, 0, 0)], atol=1e-11)


def test_shared_storage_capsule_survives_fit():
    import ctypes

    # A downstream extension identifies this payload with PyCapsule_IsValid.
    # The suffix is specific to the producer's C++/pybind11 ABI.
    get_name = ctypes.pythonapi.PyCapsule_GetName
    get_name.argtypes = [ctypes.py_object]
    get_name.restype = ctypes.c_char_p
    positions = np.array([[0., 0., 0.], [2., .3, 0.]])
    c, v, dc, dv = hydrogen_pair(positions, "hf", True)
    key = (0, 1, (0, 0, 0))
    arrays = [groups[key] for groups in (c, v, *dc, *dv)]
    del c, v, dc, dv
    for array in arrays:
        assert get_name(array.base).startswith(b"pyabacus.ri.valarray.f64.v1.")
        assert not array.flags.writeable
        assert np.isfinite(array).all()


def test_missing_species_rejected_before_native_code():
    with pytest.raises(ValueError, match="species"):
        generate_ri_integrals(np.eye(3), [[0., 0., 0.]], [1], [ORBITAL],
                              kernel="hf", lcao_ecut=10)


def test_tabulation_spacing_matches_native_interpolator():
    with pytest.raises(ValueError, match="lcao_dr=0.01"):
        generate_ri_integrals(np.eye(3), [[0., 0., 0.]], [0], [ORBITAL],
                              kernel="hf", lcao_ecut=10, lcao_dr=0.005)


def test_disjoint_partitions():
    positions = [[0., 0., 0.], [2., .3, 0.]]
    settings = dict(kernel="hse", lcao_ecut=10, lcao_dk=.03, kmesh_times=2, rmesh_times=1)

    fit = RIIntegrator(20*np.eye(3), [0, 0], [ORBITAL], **settings)

    def blocks(partition):
        cs, vs, dc, dv = fit.compute(positions, partition=partition)
        return (cs, vs, *dc, *dv)

    full = blocks((0, 1))
    pieces = [blocks((rank, 3)) for rank in range(3)]
    for ref, *shards in zip(full, *pieces):
        assert not shards[2]
        assert set(shards[0]).isdisjoint(shards[1])
        assert ref.keys() == shards[0].keys() | shards[1].keys()
        for shard in shards:
            for key, value in shard.items():
                np.testing.assert_allclose(value, ref[key], atol=1e-11)


def test_reuse_across_ionic_steps():
    lattice = 20*np.eye(3)
    sites = np.array([[0., 0., 0.], [2., .3, 0.]])
    moved = sites.copy()
    moved[1] += [10., .5, -.7]  # Changes both block membership and the input image.
    fit = RIIntegrator(lattice, [0, 0], [ORBITAL], kernel="hf", lcao_ecut=10,
                       lcao_dk=.03, kmesh_times=2, rmesh_times=1)
    lattice[:] = 0.  # The integrator owns its fixed lattice.

    def blocks(result):
        c, v, dc, dv = result
        return (c, v, *dc, *dv)

    def compare(result, reference):
        for actual, expected in zip(result, reference):
            assert actual.keys() == expected.keys()
            for key in expected:
                np.testing.assert_allclose(actual[key], expected[key], atol=1e-11, rtol=1e-11)

    original = blocks(fit.compute(sites))
    snapshot = [{k: v.copy() for k, v in group.items()} for group in original]
    # Other instances may rebuild the shared Bessel workspace with different meshes.
    other = RIIntegrator(20*np.eye(3), [0, 0], [ORBITAL], kernel="hse", lcao_ecut=12,
                         lcao_dk=.04, kmesh_times=2, rmesh_times=1)
    alternate = other.compute(sites)
    assert not np.allclose(alternate[1][0, 1, (0, 0, 0)], original[1][0, 1, (0, 0, 0)])
    for derivatives in (False, True):
        expected = blocks(hydrogen_pair(moved, "hf", derivatives))
        assert expected[0].keys() != original[0].keys()
        compare(blocks(fit.compute(moved, derivatives=derivatives)), expected)
    with pytest.raises(ValueError, match="positions"):
        fit.compute(sites[:1])
    with pytest.raises(ValueError, match="partition"):
        fit.compute(moved, partition=(2, 2))
    with pytest.raises(ValueError, match="translation"):
        fit.compute([[1., 2., 3.], [1e14, 0., 0.]])
    compare(blocks(fit.compute(sites)), snapshot)
    del fit
    compare(original, snapshot)
