#!/usr/bin/env python3
"""Assemble reader-v1 Coulomb shards and compare with dense-matrix references.

Usage: check_librpa_coulomb.py RPA_OUTDIR REFERENCE...

A reference is a text file whose first line is ``iq <one-based q index>`` and
whose remaining lines are ``<row> <column> <real> <imag>`` entries of the
dense Coulomb matrix of that q point. The ``V_full_<iq>_r<rank>.dat`` files of
RPA_OUTDIR are assembled into one dense matrix per q point. Every
upper-triangular atom-pair block has to appear exactly once across the shards,
and the assembled matrix has to match every reference within an absolute
tolerance. The result does not depend on the number of MPI ranks.
"""

import glob
import math
import os
import struct
import sys

COULOMB_MARKER = -20129433
COMPLEX_FLAG = 1
TOLERANCE = 1.0e-7


def fail(message):
    print(message, file=sys.stderr)
    raise SystemExit(1)


def read_reference(path):
    try:
        with open(path, "r", encoding="ascii") as handle:
            lines = [line.strip() for line in handle if line.strip() and not line.startswith("#")]
    except OSError as error:
        fail(str(error))
    if not lines or not lines[0].startswith("iq "):
        fail("{} does not start with an iq line".format(path))
    iq = int(lines[0].split()[1])
    entries = {}
    for line in lines[1:]:
        fields = line.split()
        if len(fields) != 4:
            fail("{} has a malformed matrix entry".format(path))
        row, column = int(fields[0]), int(fields[1])
        entries[(row, column)] = complex(float(fields[2]), float(fields[3]))
    return iq, entries


def atom_pair(pair_index, natoms):
    """Inverse of RpaLriDetail::coulomb_atom_pair_index."""
    for iatom in range(natoms):
        row_start = iatom * natoms - iatom * (iatom - 1) // 2
        row_length = natoms - iatom
        if row_start <= pair_index < row_start + row_length:
            return iatom, iatom + (pair_index - row_start)
    fail("atom pair index {} is out of range for {} atoms".format(pair_index, natoms))


def read_shard(path):
    with open(path, "rb") as handle:
        data = handle.read()
    if len(data) < 24:
        fail("{} is shorter than a Coulomb header".format(path))
    marker, iq, naux, flag, natom, nblocks = struct.unpack_from("<6i", data, 0)
    if marker != COULOMB_MARKER or flag != COMPLEX_FLAG:
        fail("{} is not a complex Coulomb v1 file".format(path))
    table_start = 24 + 4 * natom
    payload_start = table_start + 12 * nblocks
    if len(data) < payload_start:
        fail("{} has a truncated table".format(path))
    atom_naux = list(struct.unpack_from("<{}i".format(natom), data, 24))
    if sum(atom_naux) != naux:
        fail("{} has an inconsistent auxiliary basis size".format(path))
    blocks = [struct.unpack_from("<iq", data, table_start + 12 * index)
              for index in range(nblocks)]
    offset = payload_start
    payload = []
    for pair_index, block_offset in blocks:
        if block_offset != offset:
            fail("{} has an unexpected block offset".format(path))
        iatom, jatom = atom_pair(pair_index, natom)
        count = atom_naux[iatom] * atom_naux[jatom]
        end = offset + 16 * count
        if end > len(data):
            fail("{} has a truncated payload".format(path))
        values = [complex(*struct.unpack_from("<dd", data, offset + 16 * index))
                  for index in range(count)]
        payload.append((pair_index, iatom, jatom, values))
        offset = end
    if offset != len(data):
        fail("{} has trailing bytes".format(path))
    return iq, naux, atom_naux, payload


def assemble(outdir, iq):
    pattern = os.path.join(outdir, "V_full_{}_r*.dat".format(iq))
    paths = sorted(glob.glob(pattern))
    if not paths:
        fail("no reader-v1 Coulomb shards for iq={}".format(iq))
    naux = None
    atom_naux = None
    owners = set()
    payload = []
    for path in paths:
        shard_iq, shard_naux, shard_atom_naux, blocks = read_shard(path)
        if shard_iq != iq:
            fail("{} reports iq={} instead of {}".format(path, shard_iq, iq))
        if naux is None:
            naux, atom_naux = shard_naux, shard_atom_naux
        elif shard_naux != naux or shard_atom_naux != atom_naux:
            fail("{} has an inconsistent header".format(path))
        for pair_index, iatom, jatom, values in blocks:
            if pair_index in owners:
                fail("atom pair {} appears in more than one shard of iq={}".format(pair_index, iq))
            owners.add(pair_index)
            payload.append((iatom, jatom, values))
    natom = len(atom_naux)
    expected_pairs = natom * (natom + 1) // 2
    if owners != set(range(expected_pairs)):
        fail("iq={} covers {} of {} atom pairs".format(iq, len(owners), expected_pairs))
    begins = [0]
    for count in atom_naux[:-1]:
        begins.append(begins[-1] + count)
    matrix = {}
    for iatom, jatom, values in payload:
        nrows, ncolumns = atom_naux[iatom], atom_naux[jatom]
        for row in range(nrows):
            for column in range(ncolumns):
                value = values[row * ncolumns + column]
                r, c = begins[iatom] + row, begins[jatom] + column
                matrix[(r, c)] = value
                matrix[(c, r)] = value.conjugate()
    if len(matrix) != naux * naux:
        fail("iq={} assembled {} of {} matrix entries".format(iq, len(matrix), naux * naux))
    return matrix


def main():
    if len(sys.argv) < 3:
        fail(__doc__)
    outdir = sys.argv[1]
    for reference in sys.argv[2:]:
        iq, expected = read_reference(reference)
        matrix = assemble(outdir, iq)
        if set(matrix) != set(expected):
            fail("{} and the shards of iq={} have different matrix entries".format(reference, iq))
        for key, value in expected.items():
            other = matrix[key]
            if not math.isfinite(other.real) or not math.isfinite(other.imag):
                fail("{} has a non-finite matrix entry at {}".format(reference, key))
            if abs(value - other) > TOLERANCE:
                fail("{} differs from the shards of iq={} at {}: {} vs {}".format(
                    reference, iq, key, value, other))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
