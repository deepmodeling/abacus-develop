"""Scalar norm-conserving UPF 2 projectors for ABACUS two-center tables."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import re
from xml.etree import ElementTree

import numpy as np


@dataclass(frozen=True)
class ProjectorInfo:
    """One species. DIJ is in Ry, and all Python indices start at zero.

    channels[p] is (l, izeta) for radial projector p in the original UPF.
    snap_channels[i] is (p, m) for column i of TwoCenterIntegrator.snap.
    coupling[i, j] is the scalar nonlocal coefficient in that column order.
    """

    symbol: str
    channels: tuple
    dij: np.ndarray
    snap_channels: tuple

    @property
    def coupling(self):
        if not self.snap_channels:
            return np.empty((0, 0))
        p, m = np.asarray(self.snap_channels).T
        l = np.asarray(self.channels)[p, 0]
        matching = (l[:, None] == l) & (m[:, None] == m)
        return self.dij[np.ix_(p, p)] * matching


def _numbers(node, count, name):
    if node is None:
        raise ValueError(f"missing {name}")
    declared = int(node.get("size", count))
    values = (node.text or "").split()
    if len(values) != count or declared != count:
        raise ValueError(f"{name} must contain {count} numbers")
    array = np.asarray([v.replace("D", "E").replace("d", "e") for v in values], dtype=float)
    if not np.isfinite(array).all():
        raise ValueError(f"{name} contains a non-finite value")
    return array


def _decode(root):
    if root.tag != "UPF" or root.get("version", "").split(".")[0] != "2":
        raise ValueError("expected an XML UPF version 2 file")
    header = root.find("PP_HEADER")
    if header is None:
        raise ValueError("missing PP_HEADER")
    if header.get("pseudo_type", "").strip().upper() != "NC":
        raise ValueError("expected a norm-conserving (NC) pseudopotential")
    for key in ("is_ultrasoft", "is_paw", "has_so"):
        if header.get(key, "F").strip().lower() not in ("f", ".false.", "false", "0"):
            raise ValueError(f"only scalar norm-conserving projectors are supported ({key})")
    if header.get("relativistic", "").strip().lower() == "full" or root.find("PP_SPIN_ORB") is not None:
        raise ValueError("fully relativistic projectors require spinor coefficients")
    symbol = header.attrib["element"].strip()
    mesh = int(header.attrib["mesh_size"])
    nproj = int(header.attrib["number_of_proj"])
    if not symbol or mesh < 3 or nproj < 0:
        raise ValueError("invalid element, mesh size or number of projectors")
    r = _numbers(root.find("PP_MESH/PP_R"), mesh, "PP_R")
    rab = _numbers(root.find("PP_MESH/PP_RAB"), mesh, "PP_RAB")
    if r[0] < 0 or np.any(np.diff(r) <= 0) or np.any(rab <= 0):
        raise ValueError("expected an increasing radial grid and positive PP_RAB")
    nonlocal_node = root.find("PP_NONLOCAL")
    nodes = [] if nonlocal_node is None else [
        node for node in nonlocal_node if node.tag.startswith("PP_BETA.")
    ]
    if len(nodes) != nproj:
        raise ValueError("PP_BETA count differs from number_of_proj")
    # UPF tags identify file ordering, even if an XML producer reorders its nodes.
    nodes.sort(key=lambda node: int(node.tag.split(".")[1]))
    native_channels = []
    channels = []
    counts = {}
    # read_pseudo_upf201 uses the largest odd mesh contained in the file.
    n = mesh if mesh % 2 else mesh - 1
    for p, node in enumerate(nodes):
        if node.tag != f"PP_BETA.{p + 1}" or int(node.get("index", p + 1)) != p + 1:
            raise ValueError("inconsistent PP_BETA index")
        l = int(node.attrib["angular_momentum"])
        if not 0 <= l <= 20:
            raise ValueError(f"{node.tag} has unsupported angular momentum {l}")
        beta = _numbers(node, mesh, node.tag)[:n]
        # Match pseudo::check_betar and InfoNonlocal::build_beta_r. UPF stores r*beta.
        beta[np.abs(beta) < 2.0**-99] = 0
        nz = np.flatnonzero(np.abs(beta) > 1e-10)
        cut = int(nz[-1]) if nz.size else n
        if cut % 2 == 0:
            cut += 1
        if not 3 <= cut < 10000:
            raise ValueError(f"{node.tag} has an unsupported projector mesh of {cut} points")
        zeta = counts.get(l, 0)
        counts[l] = zeta + 1
        channels.append((l, zeta))
        native_channels.append((l, beta[:cut]))
    dij_node = None if nonlocal_node is None else nonlocal_node.find("PP_DIJ")
    if nproj or dij_node is not None:
        dij = _numbers(dij_node, nproj**2, "PP_DIJ").reshape(nproj, nproj)
    else:
        dij = np.empty((0, 0))
    if not np.allclose(dij, dij.T, rtol=1e-12, atol=1e-14):
        raise ValueError("PP_DIJ must be symmetric for scalar NC projectors")
    order = sorted(range(nproj), key=channels.__getitem__)
    snap = []
    for p in order:
        l, _ = channels[p]
        snap.append((p, 0))
        for m in range(1, l + 1):
            snap.extend(((p, m), (p, -m)))
    native = (symbol, r[:n], rab[:n], [native_channels[p] for p in order])
    return native, ProjectorInfo(symbol, tuple(channels), dij, tuple(snap))


def read_projectors(path):
    path = Path(path).resolve()
    try:
        # QE generators sometimes put an unescaped Fortran namelist in the
        # descriptive PP_INFO section. Discard that prefix element only;
        # the complete numerical section still goes through the XML parser.
        data = path.read_bytes()
        prefix, header, fields = data.partition(b"<PP_HEADER")
        if header:
            prefix = re.sub(rb"<PP_INFO\s*>.*?</PP_INFO\s*>", b"", prefix, count=1, flags=re.DOTALL)
        result = _decode(ElementTree.fromstring(prefix + header + fields))
    except (ElementTree.ParseError, ValueError, KeyError) as exc:
        raise ValueError(f"{path}: {exc}") from exc
    print(f"Read UPF projectors from {path}")
    return result
