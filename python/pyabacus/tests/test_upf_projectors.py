"""Native AO–beta two-center tables for scalar norm-conserving projectors."""

from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import pytest

from pyabacus import ModuleNAO as nao

DATA = Path(__file__).resolve().parents[3] / "tests" / "PP_ORB"


def test_upf_projectors_and_two_center_gradients():
    path = DATA / "Si_ONCV_PBE-1.0.upf"
    beta = nao.RadialCollection()
    si, = beta.build_projectors([path])
    assert si.symbol == beta.symbol(0) == "Si"
    assert si.channels == ((0, 0), (0, 1), (1, 0), (1, 1))
    assert si.snap_channels == ((0, 0), (1, 0), (2, 0), (2, 1), (2, -1), (3, 0), (3, 1), (3, -1))
    assert si.dij[0, 0] == pytest.approx(13.407893002)
    assert beta(0, 0, 0).pr == 1
    data = np.fromstring(ET.parse(path).findtext("PP_NONLOCAL/PP_BETA.1"), sep=" ")
    last = np.flatnonzero(abs(data) > 1e-10)[-1]
    nr = last if last % 2 else last + 1
    np.testing.assert_allclose(beta(0, 0, 0).rvalue, data[:nr], atol=1e-29)

    orb = nao.RadialCollection()
    orb.build(1, [str(DATA / "Si_gga_6au_100Ry_2s2p1d.orb")], "o")
    for radials in (orb, beta):
        radials.set_uniform_grid(True, 601, 12.0, "i", True)
    integrator = nao.TwoCenterIntegrator()
    r = np.array([0.67, -0.51, 0.32])
    for op, ket in (("S", beta), ("S", orb), ("T", orb)):
        integrator.tabulate(orb, ket, op, 601, 12.0)
        val, grad = integrator.calculate(0, 0, 0, 0, 0, 1, 0, 1, r, True)
        assert abs(val[0]) > 1e-7
        assert np.linalg.norm(grad) > 1e-6
        h = 1e-5
        for axis, step in enumerate(h * np.eye(3)):
            plus, _ = integrator.calculate(0, 0, 0, 0, 0, 1, 0, 1, r + step)
            minus, _ = integrator.calculate(0, 0, 0, 0, 0, 1, 0, 1, r - step)
            assert grad[axis] == pytest.approx((plus[0] - minus[0]) / (2 * h), abs=2e-5)
        if ket is beta:
            batch = np.asarray(integrator.snap(0, 0, 0, 0, 0, r, True))
            index = si.snap_channels.index((2, 1))
            np.testing.assert_allclose(batch[:, index], np.r_[val, grad])
            interleaved = np.repeat(r, 2)[::2]
            reversed_view = r[::-1].copy()[::-1]
            for view in (interleaved, reversed_view):
                assert not view.flags.c_contiguous
                v, d = integrator.calculate(0, 0, 0, 0, 0, 1, 0, 1, view, True)
                np.testing.assert_allclose(v, val)
                np.testing.assert_allclose(d, grad)
                np.testing.assert_allclose(integrator.snap(0, 0, 0, 0, 0, view, True), batch)


def test_reordered_projectors_and_non_diagonal_coupling(tmp_path):
    doc = ET.parse(DATA / "Si_ONCV_PBE-1.0.upf")
    nl = doc.find("PP_NONLOCAL")
    # (p, s, s, p) in the file. snap orders by (l, zeta, 0,+1,-1,...).
    order = [2, 0, 1, 3]
    nodes = [nl.find(f"PP_BETA.{i + 1}") for i in order]
    for i, node in enumerate(nodes, 1):
        node.tag = f"PP_BETA.{i}"
        node.set("index", str(i))
    dij = np.diag([1., 2., 3., 4.])
    dij[0, 3] = dij[3, 0] = 0.125
    nl.find("PP_DIJ").text = " ".join(map(str, dij.ravel()))
    path = tmp_path / "mixed.upf"
    doc.write(path)
    radials = nao.RadialCollection()
    md, ref = radials.build_projectors([path, DATA / "Si_ONCV_PBE-1.0.upf"])
    assert md.channels == ((1, 0), (0, 0), (0, 1), (1, 1))
    assert md.snap_channels[0] == (1, 0)
    assert md.coupling[2, 5] == pytest.approx(0.125)
    assert md.coupling[2, 6] == 0
    assert ref.dij[0, 0] != md.dij[0, 0]
    for l, zeta in md.channels:
        np.testing.assert_array_equal(radials(0, l, zeta).rvalue, radials(1, l, zeta).rvalue)


def test_input_errors(tmp_path):
    beta = nao.RadialCollection()
    path = DATA / "Si_ONCV_PBE-1.0.upf"
    beta.build_projectors([path])
    with pytest.raises(ValueError, match="spinor|has_so"):
        beta.build_projectors([DATA / "Si_ONCV_PBE_FR-1.1.upf"])
    doc = ET.parse(path)
    doc.find("PP_NONLOCAL/PP_BETA.2").text = "0 not-a-number"
    broken = tmp_path / "bad.upf"
    doc.write(broken)
    with pytest.raises(ValueError, match="PP_BETA.2"):
        beta.build_projectors([broken])
    assert beta.symbol(0) == "Si"


def test_zero_projector_species(tmp_path):
    doc = ET.parse(DATA / "Si_ONCV_PBE-1.0.upf")
    doc.find("PP_HEADER").set("number_of_proj", "0")
    doc.find("PP_NONLOCAL").clear()
    path = tmp_path / "local.upf"
    doc.write(path)
    beta = nao.RadialCollection()
    info, = beta.build_projectors([path])
    assert beta.nchi() == 0
    assert info.channels == info.snap_channels == ()
    assert info.dij.shape == info.coupling.shape == (0, 0)
    orb = nao.RadialCollection()
    orb.build(1, [str(DATA / "Si_gga_6au_100Ry_2s2p1d.orb")], "o")
    for radials in (orb, beta):
        radials.set_uniform_grid(True, 601, 12.0, "i", True)
    integrator = nao.TwoCenterIntegrator()
    integrator.tabulate(orb, beta, "S", 601, 12.0)
    assert integrator.snap(0, 0, 0, 0, 0, np.zeros(3), True) == [[], [], [], []]


def test_upf_with_raw_input_namelist(tmp_path):
    path = DATA / "Si.pz-n-nc.UPF"
    beta = nao.RadialCollection()
    info, = beta.build_projectors([path])
    assert info.channels == ((0, 0), (1, 0))
    np.testing.assert_allclose(np.diag(info.dij), [0.694138744316, 0.2740260217113])
    assert beta(0, 1, 0).pr == 1
    assert np.linalg.norm(beta(0, 1, 0).rvalue) > 0
    orb = nao.RadialCollection()
    orb.build(1, [str(DATA / "Si_gga_6au_100Ry_2s2p1d.orb")], "o")
    for radials in (orb, beta):
        radials.set_uniform_grid(True, 601, 12.0, "i", True)
    integrator = nao.TwoCenterIntegrator()
    integrator.tabulate(orb, beta, "S", 601, 12.0)
    block = np.asarray(integrator.snap(0, 0, 0, 0, 0, np.array([0.7, 0.2, -0.4]), True))
    assert block.shape == (4, 4)
    assert np.isfinite(block).all()
    assert np.linalg.norm(block[0]) > 0

    malformed = tmp_path / "bad_numeric.upf"
    malformed.write_bytes(path.read_bytes().replace(b"</PP_DIJ>", b"&input </PP_DIJ>", 1))
    with pytest.raises(ValueError, match="bad_numeric.upf"):
        beta.build_projectors([malformed])
