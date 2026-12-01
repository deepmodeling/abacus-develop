"""Numerical fields from UPF version 2 XML."""
from xml.etree import ElementTree
import re

import numpy as np


def read_upf_xml(path):
    # QE generators sometimes put an unescaped Fortran namelist in the
    # descriptive PP_INFO section. Discard that prefix element only;
    # the complete numerical section still goes through the XML parser.
    data = path.read_bytes()
    prefix, header, fields = data.partition(b"<PP_HEADER")
    if header:
        prefix = re.sub(rb"<PP_INFO\s*>.*?</PP_INFO\s*>", b"", prefix, count=1, flags=re.DOTALL)
    return ElementTree.fromstring(prefix + header + fields)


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
