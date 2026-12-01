from math import erf
from pathlib import Path

import numpy as np
import pytest

from pyabacus.ModuleGint import LocalIonicPotential


PP = Path(__file__).resolve().parents[3] / "tests/PP_ORB"
FILES = [PP / "O_ONCV_PBE-1.0.upf", PP / "H_ONCV_PBE-1.0.upf"]
LATTICE = np.array([[12., 0., 0.], [1.2, 10., 0.], [0.3, 1.3, 11.]])
SITES = np.array([[2., 1., -1.], [4., 4., 2.]])
MESH = (14, 15, 16)


def test_fixed_density_derivative_and_lattice_shift():
    def ions(sites):
        return LocalIonicPotential(LATTICE, sites, [1, 0], MESH, FILES, 9.)

    field = ions(SITES)
    rho = np.random.default_rng(555).normal(size=MESH)
    force = field.force(rho)
    np.testing.assert_allclose(field.force(np.ones(MESH)), 0., atol=1e-13)
    direction = np.array([[.8, -.7, .3], [.1, .3, -.4]])
    h = 0.0001
    dfield = (ions(SITES + h*direction).field - ions(SITES - h*direction).field) / (2*h)
    analytic = sum(direction[i, a]*field.derivative_field(i, a)
                   for i in range(len(SITES)) for a in range(3))
    np.testing.assert_allclose(analytic, dfield, rtol=2e-7, atol=2e-8)
    denergy = np.linalg.det(LATTICE)*np.mean(rho*dfield)
    assert abs(denergy) > 0.01
    np.testing.assert_allclose(-np.sum(direction*force), denergy, rtol=3e-8)
    shifted = ions(SITES + np.array([LATTICE[1], -LATTICE[0]]))
    np.testing.assert_allclose(shifted.field, field.field, atol=2e-13)
    np.testing.assert_allclose(shifted.force(rho), force, atol=2e-12)


def test_zero_shell_and_radial_cutoff(tmp_path):
    # ABACUS cuts an even UPF mesh down to an odd Simpson mesh. The first
    # point beyond pseudo_rcut participates when its zero-based index is even.
    path = tmp_path / "X.upf"
    path.write_text("""<UPF version="2.0.1"><PP_HEADER pseudo_type="NC" mesh_size="6" z_valence="2"/>
      <PP_MESH><PP_R>0 1 2 3 4 5</PP_R><PP_RAB>1 1 1 1 1 1</PP_RAB></PP_MESH>
      <PP_LOCAL>-7 -1 -1 -1 -1 -1</PP_LOCAL></UPF>""")
    volume = np.linalg.det(LATTICE)
    for cutoff, expected in [(1.8, 16/3), (10., 32/3)]:
        pp = LocalIonicPotential(LATTICE, SITES[:1], [0], MESH, [path], 9., pseudo_rcut=cutoff)
        # G=0: integral r*(r*V + 2Z), here integral (4r-r^2) from 0 to R.
        assert np.mean(pp.field) == pytest.approx(4*np.pi*expected/volume, abs=1e-14)
        # Check one complex coefficient against the UPF transform plus the
        # analytic Fourier transform of its screened Coulomb tail.
        gvec = 2*np.pi*np.linalg.inv(LATTICE).T[0]
        g = np.linalg.norm(gvec)
        r = np.arange(3 if cutoff < 2 else 5)
        integrand = np.sin(g*r)/g * (-r + 4*np.array([erf(x) for x in r]))
        weights = np.array([1, 4, 1] if len(r) == 3 else [1, 4, 2, 4, 1])/3
        radial = weights @ integrand - 4*np.exp(-g*g/4)/(g*g)
        atom = 4*np.pi/volume*radial*np.exp(-1j*np.dot(gvec, SITES[0]))
        actual = np.fft.fftn(pp.field)[1, 0, 0]/np.prod(MESH)
        assert actual == pytest.approx(atom, abs=1e-13)


@pytest.mark.parametrize("mesh", [(4, 4, 4), (5, 5, 5)])
def test_undersampled_mesh(mesh):
    with pytest.raises(ValueError, match="cutoff"):
        LocalIonicPotential(LATTICE, SITES, [0, 1], mesh, FILES, 20.)
