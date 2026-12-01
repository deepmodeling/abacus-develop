#!/usr/bin/env python3
"""Compare LCAO wave-function files up to rotations inside degenerate bands.

Band coefficients written by out_wfc_lcao are not unique.  Bands that share an
eigenvalue may be mixed by any unitary matrix, and the mixing chosen by the
eigensolver depends on the library (LAPACK, ELPA, cuSOLVER) and on the MPI
process grid.  Comparing the raw coefficients therefore rejects physically
identical runs, for instance the 4-rank CPU CI run and the 2-rank GPU CI run.

This script compares only quantities that are invariant under such a mixing:

  * the number of frames, bands and orbitals;
  * band energies and occupations;
  * for every group of degenerate bands, the projector

        P_g(i, j) = sum_{b in g} f_b c_b(i) c_b(j),

    where f_b is the occupation when all occupations in the group are equal,
    and the unweighted projector otherwise (within a degenerate group the
    eigensolver may also distribute fixed occupations in an arbitrary way);
  * for every group with at least one non-negligibly occupied band, the
    occupation-independent subspace projector

        Q_g(i, j) = sum_{b in g} c_b(i) c_b(j),

    which stays sensitive to corrupted coefficients that the
    occupation-weighted block hides when the occupations are small.  Only
    degenerate groups whose occupations are all numerically zero are excluded
    from this check: they carry no density, and each eigensolver may return a
    different basis of their null subspace, so their subspace projector is
    run-dependent.  A lone unoccupied band has no such rotational freedom, so
    its subspace projector is still compared.

Usage:
    compare_wfc_nao.py ref.txt cal.txt [accuracy]

accuracy is the number of decimal digits of the tolerance (default 8).
Exit code is 0 when the files agree, 1 when they differ, and 2 when an input
file cannot be parsed.
"""

import math
import sys

MAX_REPORTED = 10
DEGENERACY_TOL = 1.0e-6
EQUAL_OCC_TOL = 1.0e-6
# A degenerate group whose occupations are all numerically zero carries no
# density in the SCF result, and different eigensolvers (LAPACK/ELPA/cuSOLVER)
# legitimately return different orthonormal bases for the corresponding null
# subspace.  Its plain subspace projector is therefore not comparable across
# runs and is skipped.  A single-band group has no such rotational freedom, so
# the plain block is kept regardless of occupation.
EMPTY_OCC_TOL = 1.0e-10


def parse(path):
    """Parse a wave-function text file into a list of frames.

    Each frame keeps the number of bands and orbitals, the band energies, the
    occupations and the coefficient vector of every band.  Comment lines
    (provenance headers) are ignored.
    """
    frames = []
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            text = line.strip()
            if not text or text.startswith("#"):
                continue
            if text.endswith("(number of bands)"):
                frames.append({
                    "nb": int(text.split()[0]),
                    "norb": None,
                    "eig": [],
                    "occ": [],
                    "coeff": [],
                })
                continue
            if not frames:
                raise ValueError("%s: data before the frame header: '%s'"
                                 % (path, text))
            frame = frames[-1]
            if text.endswith("(number of orbitals)"):
                frame["norb"] = int(text.split()[0])
            elif text.endswith("(band)"):
                # read_wfc_nao.cpp requires the label to equal the 1-based
                # band position; reject files its consumer refuses to read.
                label = int(text.split()[0])
                if label != len(frame["coeff"]) + 1:
                    raise ValueError(
                        "%s: band label %d out of sequence; expected %d"
                        % (path, label, len(frame["coeff"]) + 1))
                frame["eig"].append(None)
                frame["occ"].append(None)
                frame["coeff"].append([])
            elif text.endswith("(Ry)"):
                if not frame["eig"]:
                    raise ValueError("%s: band energy before a band header"
                                     % path)
                frame["eig"][-1] = float(text.split()[0])
            elif text.endswith("(Occupations)"):
                if not frame["occ"]:
                    raise ValueError("%s: occupation before a band header"
                                     % path)
                frame["occ"][-1] = float(text.split()[0])
            else:
                if not frame["coeff"]:
                    raise ValueError("%s: coefficients before a band header"
                                     % path)
                frame["coeff"][-1].extend(float(t) for t in text.split())
    for frame in frames:
        if frame["norb"] is None:
            raise ValueError("%s: missing '(number of orbitals)' header"
                             % path)
        if not (len(frame["eig"]) == len(frame["occ"]) == len(frame["coeff"])
                == frame["nb"]):
            raise ValueError("%s: inconsistent band counts" % path)
        for band, vec in enumerate(frame["coeff"]):
            if len(vec) != frame["norb"]:
                raise ValueError(
                    "%s: band %d holds %d coefficients for %d orbitals; "
                    "complex output must be compared on the multi-k path"
                    % (path, band + 1, len(vec), frame["norb"]))
        # Reject non-finite values: NaN compares unequal to nothing, so an
        # invalid energy or projector element would pass the tolerance checks.
        values = []
        for band in range(frame["nb"]):
            values.append(("band %d energy" % (band + 1), frame["eig"][band]))
            values.append(("band %d occupation" % (band + 1),
                           frame["occ"][band]))
        for band, vec in enumerate(frame["coeff"]):
            for orb, value in enumerate(vec):
                values.append(("band %d coefficient %d" % (band + 1, orb + 1),
                               value))
        for label, value in values:
            if not math.isfinite(value):
                raise ValueError("%s: non-finite %s" % (path, label))
    return frames


def degenerate_groups(eig):
    """Split the band list into groups of (nearly) equal eigenvalues.

    Bands are assumed to be ordered by energy, so a group is a run of
    consecutive bands.
    """
    groups = []
    start = 0
    for band in range(1, len(eig)):
        if abs(eig[band] - eig[band - 1]) > DEGENERACY_TOL:
            groups.append(list(range(start, band)))
            start = band
    groups.append(list(range(start, len(eig))))
    return groups


def projector(frame, group):
    """Build the rotation-invariant projectors of one degenerate group.

    Return (weighted, unweighted): ``weighted`` carries the common
    occupation factor when all occupations in the group are equal and is
    unweighted otherwise, while ``unweighted`` is always the plain subspace
    projector sum_b c_b c_b^T.  The unweighted block keeps the comparison
    sensitive to corrupted coefficients of unoccupied bands, whose weighted
    block is zero regardless of the stored wave functions.
    """
    norb = frame["norb"]
    occs = [frame["occ"][band] for band in group]
    weighted = (max(occs) - min(occs)) <= EQUAL_OCC_TOL
    block = [[0.0] * norb for _ in range(norb)]
    plain = [[0.0] * norb for _ in range(norb)]
    for band in group:
        weight = frame["occ"][band] if weighted else 1.0
        vec = frame["coeff"][band]
        for i in range(norb):
            ci = vec[i]
            if ci == 0.0:
                continue
            scaled = weight * ci
            row = block[i]
            prow = plain[i]
            for j in range(norb):
                cj = vec[j]
                row[j] += scaled * cj
                prow[j] += ci * cj
    return block, plain


def compare(ref_path, cal_path, tol):
    """Return the list of mismatch descriptions (empty when the files agree)."""
    ref = parse(ref_path)
    cal = parse(cal_path)
    problems = []

    def report(message):
        if len(problems) < MAX_REPORTED:
            problems.append(message)

    if len(ref) != len(cal):
        report("frame count: %d vs %d" % (len(ref), len(cal)))
        return problems

    for index, (rframe, cframe) in enumerate(zip(ref, cal)):
        tag = "frame %d" % (index + 1)
        if rframe["nb"] != cframe["nb"]:
            report("%s: number of bands: %d vs %d"
                   % (tag, rframe["nb"], cframe["nb"]))
            continue
        if rframe["norb"] != cframe["norb"]:
            report("%s: number of orbitals: %d vs %d"
                   % (tag, rframe["norb"], cframe["norb"]))
            continue
        for band in range(rframe["nb"]):
            if abs(rframe["eig"][band] - cframe["eig"][band]) > tol:
                report("%s: band %d energy: %.12e vs %.12e"
                       % (tag, band + 1, rframe["eig"][band],
                          cframe["eig"][band]))
            if abs(rframe["occ"][band] - cframe["occ"][band]) > tol:
                report("%s: band %d occupation: %.12e vs %.12e"
                       % (tag, band + 1, rframe["occ"][band],
                          cframe["occ"][band]))
        for group in degenerate_groups(rframe["eig"]):
            rblock, rplain = projector(rframe, group)
            cblock, cplain = projector(cframe, group)
            label = "bands %d-%d" % (group[0] + 1, group[-1] + 1)
            # A fully unoccupied degenerate group contributes nothing to the
            # density, and each eigensolver may return a different basis of
            # its null subspace, so its plain projector is not comparable and
            # is skipped.  A single unoccupied band has no such rotational
            # freedom, so keep its subspace projector check even when its
            # occupation is zero.
            blocks = [("projector", rblock, cblock)]
            if (max(rframe["occ"][band] for band in group) >= EMPTY_OCC_TOL
                    or len(group) == 1):
                blocks.append(("subspace projector", rplain, cplain))
            for name, rmat, cmat in blocks:
                worst = 0.0
                where = (0, 0)
                for i in range(rframe["norb"]):
                    for j in range(rframe["norb"]):
                        diff = abs(rmat[i][j] - cmat[i][j])
                        if diff > worst:
                            worst = diff
                            where = (i, j)
                if worst > tol:
                    report("%s: %s [%s] element (%d,%d): "
                           "max deviation %.3e (ref %.12e, cal %.12e)"
                           % (tag, name, label, where[0], where[1], worst,
                              rmat[where[0]][where[1]],
                              cmat[where[0]][where[1]]))
    return problems


def main(argv):
    if len(argv) not in (3, 4):
        print("Usage: compare_wfc_nao.py ref.txt cal.txt [accuracy]")
        return 2
    accuracy = int(argv[3]) if len(argv) == 4 else 8
    tol = 10.0 ** (-accuracy)
    try:
        problems = compare(argv[1], argv[2], tol)
    except (ValueError, OSError) as exc:
        print("CompareWFC Error: %s" % exc)
        return 2
    if not problems:
        return 0
    for message in problems:
        print("CompareWFC Error: " + message)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
