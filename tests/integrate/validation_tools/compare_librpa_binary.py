#!/usr/bin/env python3
"""Compare a LibRPA reader-v1 binary file with its reference file.

The integer headers and tables must be identical and every stored double
must agree within the absolute tolerance. A byte-wise comparison (cmp, diff)
is not sufficient here: the last bits of the floating point payload differ
between compilers and machines although the values agree.

Usage: compare_librpa_binary.py REFERENCE OUTPUT [--abs-tol TOL]
The exit status is 0 when both files agree and 1 otherwise.
"""

import argparse
import math
import struct
import sys

KS_MARKER = -12345679
COULOMB_MARKER = -20129433
LRICOEF_MARKER = -10267453
SHRINK_SINVS_MARKER = -30241621


def fail(message):
    print(message, file=sys.stderr)
    raise SystemExit(1)


def read(path):
    try:
        with open(path, "rb") as handle:
            return handle.read()
    except OSError as error:
        fail(str(error))


def coulomb(data, path):
    """Return (header, floats, table, payload_start) of a Coulomb v1 file."""
    if len(data) < 24:
        fail("{} is shorter than a Coulomb header".format(path))
    header = struct.unpack_from("<6i", data, 0)
    marker, _, _, _, natom, nblocks = header
    if marker != COULOMB_MARKER or natom <= 0 or nblocks < 0:
        fail("{} is not a Coulomb v1 file".format(path))
    table_start = 24 + 4 * natom
    payload_start = table_start + 12 * nblocks
    if len(data) < payload_start:
        fail("{} has a truncated table".format(path))
    table = data[24:payload_start]
    return header, (), table, payload_start


def lri_coefficient(data, path):
    """Return (header, floats, table, payload_start) of an LRI coefficient file."""
    if len(data) < 28:
        fail("{} is shorter than an LRI coefficient header".format(path))
    header = struct.unpack_from("<3i2q", data, 0)
    marker, _, _, nrecords, nrecords_max = header
    if marker != LRICOEF_MARKER or not 0 <= nrecords <= nrecords_max:
        fail("{} is not an LRI coefficient v1 file".format(path))
    table_start = 28
    payload_start = table_start + 36 * nrecords_max
    if len(data) < payload_start:
        fail("{} has a truncated table".format(path))
    # Only the stored largest magnitude is a double; the record keys and
    # payload offsets are integers and must match exactly.
    table = [struct.unpack_from("<5idq", data, table_start + 36 * index)
             for index in range(nrecords_max)]
    return header[:3], (), table, payload_start


def shrink_sinv_s(data, path):
    """Return (header, floats, table, payload_start) of a shrink sinvS file."""
    if len(data) < 8:
        fail("{} is shorter than a shrink sinvS header".format(path))
    marker, nrecords = struct.unpack_from("<2i", data, 0)
    if marker != SHRINK_SINVS_MARKER or nrecords < 0:
        fail("{} is not a shrink sinvS v1 file".format(path))
    payload_start = 8 + 44 * nrecords
    if len(data) < payload_start:
        fail("{} has a truncated table".format(path))
    # Each record holds seven integers, the k-point weight (a double) and
    # the payload offset (an integer).
    table = [struct.unpack_from("<7idq", data, 8 + 44 * index) for index in range(nrecords)]
    return (marker, nrecords), (), table, payload_start


def ks_wavefunction(data, path):
    """Return (header, floats, table, payload_start) of a KS wavefunction file."""
    if len(data) < 24:
        fail("{} is shorter than a KS wavefunction header".format(path))
    header = struct.unpack_from("<6i", data, 0)
    marker, _, nk, nspin, nbands, nbasis = header
    if marker != KS_MARKER or header[1] != 28 or min(nk, nspin, nbands, nbasis) <= 0:
        fail("{} is not a KS wavefunction v1 file".format(path))
    payload_start = 24 + 12 * nk
    if len(data) != payload_start + 16 * nk * nspin * nbands * nbasis:
        fail("{} has an inconsistent size".format(path))
    return header, (), data[24:payload_start], payload_start


LAYOUTS = {
    KS_MARKER: ks_wavefunction,
    COULOMB_MARKER: coulomb,
    LRICOEF_MARKER: lri_coefficient,
    SHRINK_SINVS_MARKER: shrink_sinv_s,
}


def compare(reference, output, tolerance):
    marker = struct.unpack_from("<i", reference, 0)[0]
    if marker not in LAYOUTS:
        fail("unknown LibRPA binary format (marker {}); a reference file must start with "
             "a LibRPA reader-v1 marker".format(marker))
    ref_header, ref_floats, ref_table, ref_start = LAYOUTS[marker](reference, "reference")
    out_header, out_floats, out_table, out_start = LAYOUTS[marker](output, "output")
    if ref_header != out_header or len(reference) != len(output) or ref_start != out_start:
        fail("header or size differs from the reference")
    if isinstance(ref_table, bytes):
        if ref_table != out_table:
            fail("table differs from the reference")
    else:
        if len(ref_table) != len(out_table):
            fail("table length differs from the reference")
        for index, (ref_record, out_record) in enumerate(zip(ref_table, out_table)):
            for value, other in zip(ref_record, out_record):
                # Integers (keys, offsets) must be equal; doubles within tolerance.
                if isinstance(value, float):
                    same = math.isfinite(other) and abs(value - other) <= tolerance
                else:
                    same = value == other
                if not same:
                    fail("table record {} differs from the reference".format(index))
    for value, other in zip(ref_floats, out_floats):
        if not math.isfinite(other) or abs(value - other) > tolerance:
            fail("header value differs from the reference")
    if (len(reference) - ref_start) % 8:
        fail("payload is not a sequence of doubles")
    for index in range(ref_start, len(reference), 8):
        value = struct.unpack_from("<d", reference, index)[0]
        other = struct.unpack_from("<d", output, index)[0]
        if not math.isfinite(other) or abs(value - other) > tolerance:
            fail("payload differs from the reference at byte {} (tolerance {})".format(index, tolerance))
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reference")
    parser.add_argument("output")
    parser.add_argument("--abs-tol", type=float, default=1.0e-7,
                        help="allowed absolute difference of each stored double")
    args = parser.parse_args()
    reference = read(args.reference)
    if len(reference) < 4:
        fail("the reference file is too short")
    return compare(reference, read(args.output), args.abs_tol)


if __name__ == "__main__":
    raise SystemExit(main())
