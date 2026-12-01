"""Numerical fields from UPF version 2 XML."""
from xml.etree import ElementTree
import re

import numpy as np


def read_nc_upf(path):
    """Read the shared NC UPF2 header and full radial mesh, including an even last point."""
    # QE generators sometimes put an unescaped Fortran namelist in the
    # descriptive PP_INFO section. Discard that prefix element only;
    # the complete numerical section still goes through the XML parser.
    data = path.read_bytes()
    prefix, header, fields = data.partition(b"<PP_HEADER")
    if header:
        prefix = re.sub(rb"<PP_INFO\s*>.*?</PP_INFO\s*>", b"", prefix, count=1, flags=re.DOTALL)
    root = ElementTree.fromstring(prefix + header + fields)
    if root.tag != "UPF" or root.get("version", "").split(".")[0] != "2":
        raise ValueError("expected an XML UPF version 2 file")
    header = root.find("PP_HEADER")
    if header is None or header.get("pseudo_type", "").strip().upper() != "NC":
        raise ValueError("expected a norm-conserving (NC) pseudopotential")
    mesh = int(header.attrib["mesh_size"])
    if mesh < 3:
        raise ValueError("expected at least three UPF radial points")
    r = numbers(root.find("PP_MESH/PP_R"), mesh, "PP_R")
    rab = numbers(root.find("PP_MESH/PP_RAB"), mesh, "PP_RAB")
    if r[0] < 0 or np.any(np.diff(r) <= 0) or np.any(rab <= 0):
        raise ValueError("expected increasing nonnegative radii and positive PP_RAB")
    return root, header, r, rab


def numbers(node, count, name):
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
