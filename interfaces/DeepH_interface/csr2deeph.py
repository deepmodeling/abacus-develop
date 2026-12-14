#!/usr/bin/env python3
"""Convert ABACUS compact H(R)/S(R) text CSR output (out_hsr=4) into the
HDF5 files required by the DeepH interface.

DeepH expects one HDF5 file per quantity (overlap.h5, hamiltonian.h5, ...)
sharing an identical ``atom_pairs`` array, where each atom-pair block of the
real-space matrix is stored contiguously.  See
https://docs.deeph-pack.com/deeph-dock/en/latest/key_concepts.html#file-types-and-their-purposes

Usage:
    python3 csr2deeph.py CASE_DIR [OUTPUT_DIR]

CASE_DIR must contain the STRU and INPUT files plus the compact matrices
``hrs1_comp_nao.csr`` and ``sr_nao.csr`` (either directly or under
``CASE_DIR/OUT*``).  The atom -> orbital-offset table (``iat2iwt``) is
reconstructed from STRU together with the numerical orbital files located
through the ``orbital_dir`` keyword of INPUT.

Outputs (written into OUTPUT_DIR, default ``CASE_DIR/deeph``):
    overlap.h5, hamiltonian.h5, info.json

Spin support:
  * nspin = 1 (scalar CSR):  a single scalar channel in OUTPUT_DIR.
  * nspin = 2 (scalar CSR, collinear):  two independent spin channels in
    OUTPUT_DIR/spin1 and OUTPUT_DIR/spin2, each with scalar blocks and
    spinful=false (DeepH "option A").  The overlap is spin-independent and is
    written into both channel directories.
  * nspin = 4 (SOC, spinor CSR):  ``hamiltonian.h5`` stores the full
    (2*nw_i, 2*nw_j) spinor blocks as ``[[up-up, up-dn], [dn-up, dn-dn]]``
    following the DeepH "spinful" convention, while ``overlap.h5`` stores
    scalar (nw_i, nw_j) blocks because S(R) is diagonal in spin space
    (``S = I_2 ⊗ S_0``).  ``info.json`` carries ``"spinful": true``.
"""

import json
import os
import re
import sys

import numpy as np

try:
    import h5py
except ImportError:
    sys.exit("error: h5py is required (pip install h5py)")

RY_TO_EV = 13.605693122994
HA_TO_EV = 2.0 * RY_TO_EV


def _is_int(tok):
    try:
        int(tok)
        return True
    except ValueError:
        return False


def _next_tag_is_values(lines, idx):
    """Return True when the next non-empty, non-banner/comment line after
    ``idx`` is the ``# CSR values`` tag.  Used to confirm a candidate R
    header instead of a unit-cell atom-count line of the same integer shape.
    Blank lines and banner lines such as ``#---...---#`` are skipped."""
    j = idx + 1
    while j < len(lines):
        tag = lines[j].strip()
        if not tag:
            j += 1
            continue
        if tag.startswith("# CSR values"):
            return True
        # Skip banner/comment lines but stop at real content (e.g. the
        # coordinate block or a species symbol) that follows an atom-count.
        if tag.startswith("#"):
            j += 1
            continue
        return False
    return False


# ---------------------------------------------------------------------------
# Numerical orbital file: number of atomic orbitals per element
# ---------------------------------------------------------------------------
_LETTER_TO_L = {"S": 0, "P": 1, "D": 2, "F": 3, "G": 4,
                "H": 5, "I": 6, "K": 7, "L": 8, "M": 9}


def count_orbitals_per_atom(orb_path):
    """Return the number of AOs of one atom the same way ABACUS does.

    ``UnitCell::read_orb_file`` trusts the ``Number of <L>orbital-->`` lines
    in the ORB file header and computes ``sum (2*L+1) * nzeta_L``; it does not
    count the radial-function blocks that follow (an ORB file may carry extra
    blocks beyond its declared basis).  Mirror that rule here so the
    atom -> orbital table matches ABACUS.
    """
    with open(orb_path) as fh:
        text = fh.read()

    norb = 0
    found = False
    for m in re.finditer(r"Number of\s+([A-Za-z])orbitals?\s*-->\s*(\d+)", text):
        letter = m.group(1).upper()
        if letter not in _LETTER_TO_L:
            continue
        found = True
        norb += (2 * _LETTER_TO_L[letter] + 1) * int(m.group(2))
    if found:
        return norb

    # Fallback for files without the declaration lines: sum (2*L+1) over the
    # (Type, L, N) index rows of the radial blocks.
    in_table = False
    for line in text.splitlines():
        cols = line.split()
        if len(cols) == 3 and cols[0] == "Type" and cols[1] == "L":
            in_table = True
            continue
        if in_table:
            if len(cols) == 3 and all(_is_int(c) for c in cols):
                norb += 2 * int(cols[1]) + 1
            in_table = False
    if norb == 0:
        raise ValueError("no L/N orbital table parsed from %s" % orb_path)
    return norb


# ---------------------------------------------------------------------------
# STRU / INPUT parsing
# ---------------------------------------------------------------------------
def _block(text, name):
    # The lookahead ends the block at the next section header (an all-caps
    # word such as ``ATOMIC_SPECIES``).  It must require at least two
    # characters: a single-letter element symbol alone on its line (e.g. the
    # ``O`` line inside ATOMIC_POSITIONS) is not a section header.
    m = re.search(r"^\s*%s\s*\n(.*?)(?=^\s*[A-Z_]{2,}\s*$|\Z)" % name,
                  text, re.M | re.S)
    return m.group(1) if m else ""


def read_input_value(input_path, key):
    """Return the value token of ``key`` in an ABACUS INPUT file, or None."""
    if not os.path.isfile(input_path):
        return None
    with open(input_path) as fh:
        for line in fh:
            line = line.split("#")[0].strip()
            if not line:
                continue
            parts = line.split()
            if parts and parts[0] == key and len(parts) > 1:
                return parts[1]
    return None


def parse_stru(case_dir):
    """Return (iat2iwt, norb_atom) for the atoms in STRU order.

    iat2iwt[i]  : 0-based global orbital offset of atom i
    norb_atom[i]: number of AOs of atom i
    """
    stru_path = os.path.join(case_dir, "STRU")
    with open(stru_path) as fh:
        text = fh.read()

    def clean_lines(name):
        out = []
        for ln in _block(text, name).splitlines():
            ln = ln.split("//")[0].strip()  # strip trailing // comments
            if ln:
                out.append(ln)
        return out

    species = [ln.split()[0] for ln in clean_lines("ATOMIC_SPECIES")]
    orb_files = [ln.split()[0] for ln in clean_lines("NUMERICAL_ORBITAL")]
    if len(orb_files) != len(species):
        raise ValueError("NUMERICAL_ORBITAL / ATOMIC_SPECIES length mismatch")

    # orbital_dir from INPUT, relative to the case directory
    input_path = os.path.join(case_dir, "INPUT")
    orb_dir = read_input_value(input_path, "orbital_dir") or "./"
    orb_dir = os.path.normpath(os.path.join(case_dir, orb_dir))

    norb_of_species = {}
    for sym, orb in zip(species, orb_files):
        norb_of_species[sym] = count_orbitals_per_atom(os.path.join(orb_dir, orb))

    pos = clean_lines("ATOMIC_POSITIONS")
    if pos:
        # Valid ABACUS coordinate-system markers (mirroring
        # read_atoms_helper.cpp): Direct, Cartesian, Cartesian_angstrom,
        # Cartesian_au and the Cartesian_angstrom_center_* variants.  All of
        # them start with "cartesian" or "direct"; recognize and skip the
        # marker so it is not mistaken for a species symbol below.
        marker = pos[0].split()[0].lower()
        if marker.startswith("cartesian") or marker.startswith("direct"):
            pos = pos[1:]
    norb_atom = []
    i = 0
    while i < len(pos):
        sym = pos[i].split()[0]
        natom = int(pos[i + 2].split()[0])
        norb_atom.extend([norb_of_species[sym]] * natom)
        i += 3 + natom

    iat2iwt = np.zeros(len(norb_atom), dtype=np.int64)
    off = 0
    for a, n in enumerate(norb_atom):
        iat2iwt[a] = off
        off += n
    return iat2iwt, np.array(norb_atom, dtype=np.int64)


# ---------------------------------------------------------------------------
# ABACUS text CSR parsing
# ---------------------------------------------------------------------------
_COMPLEX_TOKEN = re.compile(r"^\(\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)\s*\)$")


def _parse_value(tok):
    """Parse a scalar CSR value token.  Accepts both real ``1.0e-3`` and
    C++ ``std::ostream`` complex ``(re,im)`` forms (with or without spaces).
    Returns float or complex; raises ValueError on garbage."""
    if tok.startswith("("):
        # C++ streams may emit `(re,im)` with no internal whitespace, but a
        # line split on whitespace will then have glued tokens.  We rebuild
        # candidate complex tokens at the line level below; if we still see
        # a lone `(`-token here it is malformed.
        m = _COMPLEX_TOKEN.match(tok)
        if not m:
            raise ValueError("bad complex token: %r" % tok)
        return complex(float(m.group(1)), float(m.group(2)))
    return float(tok)


def _split_value_tokens(line):
    """Split a CSR value line into per-value tokens, reassembling C++ complex
    ``(re,im)`` pairs that whitespace-split may have broken into two tokens
    (e.g. ``(1.0,`` ``-2.0)`` when spaces appear inside the parenthesis)."""
    raw = line.split()
    tokens = []
    i = 0
    while i < len(raw):
        t = raw[i]
        if t.startswith("(") and not t.endswith(")"):
            # merge until the closing parenthesis
            j = i + 1
            while j < len(raw) and not raw[j].endswith(")"):
                j += 1
            if j >= len(raw):
                raise ValueError("unterminated complex token in line: %r" % line)
            t = "".join(raw[i:j + 1])
            i = j
        tokens.append(t)
        i += 1
    return tokens


def parse_csr(path):
    """Parse an ABACUS H(R)/S(R) text CSR file.

    Returns (nwfc, blocks, efermi_eV, is_complex); blocks is a list of
    ((Rx, Ry, Rz), dense (nwfc, nwfc) array) with the matrix of that R cell.
    The dtype of ``dense`` is float64 for real files and complex128 for
    files written from a ``HContainer<std::complex<double>>``.
    """
    with open(path) as fh:
        lines = fh.read().splitlines()

    nwfc = nR = None
    efermi_ev = None
    data_start = None
    for idx, ln in enumerate(lines):
        if "E_Fermi" in ln:
            m = re.search(r"E_Fermi\s*=\s*([-\d.eE+]+)", ln)
            if m:
                efermi_ev = float(m.group(1))
        if "number of localized basis" in ln:
            nwfc = int(ln.split("#")[0].split()[0])
        if "number of Bravais lattice vector R" in ln:
            nR = int(ln.split("#")[0].split()[0])
            data_start = idx + 1
            break
    if nwfc is None or nR is None:
        raise ValueError("header parse failed in %s" % path)

    blocks = []
    is_complex = False
    i = data_start
    while i < len(lines) and len(blocks) < nR:
        cols = lines[i].split()
        # A genuine R header ("Rx Ry Rz nnz") must be followed (skipping
        # blanks and banner/comment lines) by the "# CSR values" tag.  The
        # unit-cell header ends with per-species atom counts that may also be
        # four integers (e.g. "1 1 1 1" for four species); those are followed
        # by the coordinate block, not "# CSR values", and must be skipped.
        if len(cols) == 4 and all(_is_int(c) for c in cols) and _next_tag_is_values(lines, i):
            rx, ry, rz, nnz = map(int, cols)
            i += 1
            vals, col_idx, row_ptr = [], [], []
            section = None
            while i < len(lines):
                tag = lines[i].strip()
                if tag.startswith("# CSR values"):
                    section = "v"
                elif tag.startswith("# CSR column indices"):
                    section = "c"
                elif tag.startswith("# CSR row pointers"):
                    section = "r"
                elif tag and not tag.startswith("#"):
                    if section == "v":
                        for tok in _split_value_tokens(tag):
                            v = _parse_value(tok)
                            if isinstance(v, complex):
                                is_complex = True
                            vals.append(v)
                    elif section == "c":
                        col_idx.extend(int(x) for x in tag.split())
                    elif section == "r":
                        row_ptr.extend(int(x) for x in tag.split())
                        if len(row_ptr) == nwfc + 1:
                            break
                i += 1
            dtype = np.complex128 if is_complex else np.float64
            # Validate the CSR invariants before consuming the block.  A
            # truncated row_ptr, an over-long row_ptr, or a column index that
            # is out of range would otherwise be silently ignored or written
            # into the wrong place (e.g. a negative index indexes the last
            # column in NumPy).
            if section != "r":
                raise ValueError(
                    "incomplete CSR sections (missing row pointers) for "
                    "R=(%d,%d,%d) in %s" % (rx, ry, rz, path))
            if len(row_ptr) != nwfc + 1:
                raise ValueError(
                    "row_ptr has %d entries, expected nwfc+1=%d for R=(%d,%d,%d) in %s"
                    % (len(row_ptr), nwfc + 1, rx, ry, rz, path))
            if row_ptr[0] != 0 or row_ptr[-1] != len(vals):
                raise ValueError(
                    "row_ptr must start at 0 and end at nnz=%d for R=(%d,%d,%d) in %s"
                    % (len(vals), rx, ry, rz, path))
            if any(row_ptr[k] > row_ptr[k + 1] for k in range(len(row_ptr) - 1)):
                raise ValueError(
                    "row_ptr is not non-decreasing for R=(%d,%d,%d) in %s"
                    % (rx, ry, rz, path))
            if len(vals) != len(col_idx):
                raise ValueError(
                    "value/column count mismatch (%d vs %d) for R=(%d,%d,%d) in %s"
                    % (len(vals), len(col_idx), rx, ry, rz, path))
            if len(vals) != nnz:
                raise ValueError(
                    "declared nnz=%d but parsed %d values for R=(%d,%d,%d) in %s"
                    % (nnz, len(vals), rx, ry, rz, path))
            if any(c < 0 or c >= nwfc for c in col_idx):
                raise ValueError(
                    "column index out of range [0, %d) for R=(%d,%d,%d) in %s"
                    % (nwfc, rx, ry, rz, path))
            dense = np.zeros((nwfc, nwfc), dtype=dtype)
            for r in range(nwfc):
                for p in range(row_ptr[r], row_ptr[r + 1]):
                    dense[r, col_idx[p]] = vals[p]
            blocks.append(((rx, ry, rz), dense))
        i += 1
    if len(blocks) != nR:
        raise ValueError("expected %d R blocks, parsed %d in %s"
                         % (nR, len(blocks), path))
    return nwfc, blocks, efermi_ev, is_complex


# ---------------------------------------------------------------------------
# Atom-pair block assembly + HDF5 writing
# ---------------------------------------------------------------------------
def _atom_pair_block(dense, ia, ja, iat2iwt, norb_atom, spinful):
    """Extract one (i_atom, j_atom) block from a dense H(R) / S(R) matrix.

    Layout of the ABACUS spinor basis (npol = 2, nspin = 4):
      orbital index = iat2iwt[i] * 2 + 2 * local_orb + spin
    i.e. each atomic orbital carries an adjacent (up, down) spinor pair, so
    a (atom_i, atom_j) spinor block is ``(2*nw_i, 2*nw_j)`` with rows/cols
    ordered ``[(orb0,up), (orb0,dn), (orb1,up), (orb1,dn), ...]``.

    DeepH's spinful layout (see docs.deeph-pack.com) groups the same data as
      [[A_{up,up}, A_{up,dn}],
       [A_{dn,up}, A_{dn,dn}]]
    with each sub-block of shape (nw_i, nw_j).  We reorder the ABACUS block
    accordingly for the Hamiltonian; for the overlap we collapse to the
    scalar (nw_i, nw_j) up-up sub-block because S is diagonal in spin space.
    """
    if not spinful:
        lo_i = iat2iwt[ia]
        hi_i = lo_i + norb_atom[ia]
        lo_j = iat2iwt[ja]
        hi_j = lo_j + norb_atom[ja]
        return dense[lo_i:hi_i, lo_j:hi_j]

    nw_i = norb_atom[ia]
    nw_j = norb_atom[ja]
    lo_i = 2 * iat2iwt[ia]
    lo_j = 2 * iat2iwt[ja]
    sub = dense[lo_i:lo_i + 2 * nw_i, lo_j:lo_j + 2 * nw_j]
    # spin-strided views
    uu = sub[0::2, 0::2]
    ud = sub[0::2, 1::2]
    du = sub[1::2, 0::2]
    dd = sub[1::2, 1::2]
    # Reassemble as [[uu, ud], [du, dd]] — shape (2*nw_i, 2*nw_j).
    return np.block([[uu, ud], [du, dd]])


def assemble_atom_pairs(blocks, iat2iwt, norb_atom, spinful=False,
                        scalar_overlap=False):
    """Build the DeepH arrays from per-R dense blocks.

    Arguments
      spinful         : True when blocks come from a SOC (nspin=4) spinor
                        super-matrix.  Each (i, j) block becomes 2n_i x 2n_j.
      scalar_overlap  : Only meaningful with spinful=True.  When set, the
                        block is collapsed to its scalar up-up sub-block
                        (n_i x n_j); use this for S(R) since it is diagonal
                        in spin space.

    Returns (atom_pairs, chunk_shapes, entries) where
      atom_pairs   : (N, 5) int64 [Rx, Ry, Rz, i_atom, j_atom] (0-based)
      chunk_shapes : (N, 2) int64 (n_i, n_j) or (2 n_i, 2 n_j)
      entries      : (total,) float64 / complex128 row-major concatenation.
    Blocks are ordered by (i_atom, j_atom, R) for a deterministic layout.
    """
    natom = len(iat2iwt)

    atom_pairs = []
    chunk_shapes = []
    chunks = []
    for ia in range(natom):
        for ja in range(natom):
            ni, nj = norb_atom[ia], norb_atom[ja]
            for (r, dense) in blocks:
                sub = _atom_pair_block(dense, ia, ja, iat2iwt, norb_atom, spinful)
                if spinful and scalar_overlap:
                    # The block built above is [[S, 0], [0, S]]; pick the
                    # upper-left (nw_i, nw_j) piece.  Imaginary parts are
                    # identically zero for the overlap; strip them.
                    sub = sub[:ni, :nj].real
                atom_pairs.append([r[0], r[1], r[2], ia, ja])
                chunk_shapes.append(list(sub.shape))
                chunks.append(sub.reshape(-1))
    atom_pairs = np.array(atom_pairs, dtype=np.int64)
    chunk_shapes = np.array(chunk_shapes, dtype=np.int64)
    if chunks:
        entries = np.concatenate(chunks)
    else:
        entries = np.zeros(0)
    return atom_pairs, chunk_shapes, entries


def write_h5(path, atom_pairs, chunk_shapes, entries, fermi_ha=None):
    boundaries = np.zeros(len(chunk_shapes) + 1, dtype=np.int64)
    boundaries[1:] = np.cumsum(chunk_shapes[:, 0] * chunk_shapes[:, 1])
    with h5py.File(path, "w") as f:
        f.create_dataset("atom_pairs", data=atom_pairs)
        f.create_dataset("chunk_shapes", data=chunk_shapes)
        f.create_dataset("chunk_boundaries", data=boundaries)
        f.create_dataset("entries", data=entries)
        if fermi_ha is not None:
            info = f.create_group("info")
            info.attrs["fermi_level"] = fermi_ha


def find_matrix(case_dir, name):
    for cand in (os.path.join(case_dir, name),
                 os.path.join(case_dir, "OUT.autotest", name)):
        if os.path.isfile(cand):
            return cand
    # fall back to any OUT* directory
    for d in sorted(os.listdir(case_dir)):
        cand = os.path.join(case_dir, d, name)
        if d.startswith("OUT") and os.path.isfile(cand):
            return cand
    raise FileNotFoundError("cannot find %s under %s" % (name, case_dir))


def _write_channel(out_dir, h_path, s_blocks, iat2iwt, norb_atom,
                   spinful, nwfc_expect, extra_meta):
    """Convert one spin channel into out_dir/{overlap,hamiltonian}.h5 + info.json."""
    nwfc, h_blocks, efermi_ev, h_complex = parse_csr(h_path)
    if nwfc != nwfc_expect:
        raise ValueError(
            "expected nwfc=%d (from STRU orbitals, spinful=%s) in %s but CSR header says %d"
            " -- check that INPUT/STRU belong to the run that wrote the CSR"
            % (nwfc_expect, spinful, h_path, nwfc))
    if spinful and not h_complex:
        raise ValueError("spinful run but H(R) CSR is real-valued: %s" % h_path)

    s_ap, s_cs, s_en = assemble_atom_pairs(s_blocks, iat2iwt, norb_atom,
                                           spinful=spinful,
                                           scalar_overlap=spinful)
    h_ap, h_cs, h_en = assemble_atom_pairs(h_blocks, iat2iwt, norb_atom,
                                           spinful=spinful,
                                           scalar_overlap=False)
    if not np.array_equal(s_ap, h_ap):
        raise ValueError("H and S atom_pairs differ: %s" % h_path)
    # chunk_shapes differ by design in the spinful scalar-overlap scheme:
    # overlap carries (n_i, n_j), hamiltonian carries (2 n_i, 2 n_j).
    if not spinful and not np.array_equal(s_cs, h_cs):
        raise ValueError("H and S chunk_shapes differ: %s" % h_path)

    fermi_ha = (efermi_ev / HA_TO_EV) if efermi_ev is not None else None
    ovlp = os.path.join(out_dir, "overlap.h5")
    ham = os.path.join(out_dir, "hamiltonian.h5")
    info = os.path.join(out_dir, "info.json")
    write_h5(ovlp, s_ap, s_cs, s_en)
    write_h5(ham, h_ap, h_cs, h_en, fermi_ha)

    meta = {
        "atoms_quantity": int(len(norb_atom)),
        "orbits_quantity": int(iat2iwt[-1] + norb_atom[-1]),
        "orthogonal_basis": False,
        "spinful": bool(spinful),
    }
    if efermi_ev is not None:
        meta["fermi_energy_eV"] = float(efermi_ev)
    meta.update(extra_meta)
    with open(info, "w") as fh:
        json.dump(meta, fh, indent=2)

    print("nwfc=%d, %d H blocks, %d S blocks -> %s"
          % (nwfc, len(h_blocks), len(s_blocks), out_dir))
    print("wrote %s (%d atom-pair blocks)" % (ovlp, len(s_ap)))
    print("wrote %s" % ham)
    print("wrote %s" % info)
    if fermi_ha is not None:
        print("fermi level: %.6f eV -> %.6f Ha" % (efermi_ev, fermi_ha))


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    case_dir = os.path.abspath(sys.argv[1])
    out_dir = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 \
        else os.path.join(case_dir, "deeph")
    os.makedirs(out_dir, exist_ok=True)

    iat2iwt, norb_atom = parse_stru(case_dir)
    print("atoms: %d, iat2iwt: %s" % (len(norb_atom), iat2iwt.tolist()))

    nspin_tok = read_input_value(os.path.join(case_dir, "INPUT"), "nspin")
    nspin = int(nspin_tok) if nspin_tok else 1
    spinful = (nspin == 4)

    s_path = find_matrix(case_dir, "sr_nao.csr")
    nwfc_s, s_blocks, _, _ = parse_csr(s_path)
    nwfc_expect = int(iat2iwt[-1] + norb_atom[-1]) * (2 if spinful else 1)
    if nwfc_expect != nwfc_s:
        raise ValueError(
            "expected S(R) nwfc=%d (nspin=%d read from %s) but CSR header says %d"
            " -- check that INPUT/STRU belong to the run that wrote %s"
            % (nwfc_expect, nspin, os.path.join(case_dir, "INPUT"), nwfc_s, s_path))

    # nspin = 1 and 4 write a single channel into OUTPUT_DIR. nspin = 2
    # (collinear) is stored as two independent channels (DeepH "option A").
    if nspin == 2:
        channels = [(1, os.path.join(out_dir, "spin1"), {"spin_channel": 1, "nspin": 2}),
                    (2, os.path.join(out_dir, "spin2"), {"spin_channel": 2, "nspin": 2})]
    else:
        channels = [(1, out_dir, ({"nspin": nspin} if nspin != 1 else {}))]

    for ispin, chan_dir, extra_meta in channels:
        os.makedirs(chan_dir, exist_ok=True)
        h_path = find_matrix(case_dir, "hrs%d_comp_nao.csr" % ispin)
        _write_channel(chan_dir, h_path, s_blocks, iat2iwt, norb_atom,
                       spinful, nwfc_expect, extra_meta)


if __name__ == "__main__":
    main()
