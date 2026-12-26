"""Compare scalar and nonmagnetic spinor LCAO projections in the same spatial basis."""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


# Include Gamma and a generic k, where complex orbital phases matter.
KPOINTS = "0 0 0\n0.25 0.125 0\n-0.25 -0.125 0"
STRUCTURE = """ATOMIC_SPECIES
Si 28.0855 Si_dojo_nsoc.upf
NUMERICAL_ORBITAL
Si_dojo_6au.orb
LATTICE_CONSTANT
10.26
LATTICE_VECTORS
0 0.5 0.5
0.5 0 0.5
0.5 0.5 0
ATOMIC_POSITIONS
Direct
Si
0.0
2
0 0 0 0 0 0
0.25 0.25 0.25 0 0 0
"""
# NNKP spin axes and the expected spinors as columns in the global basis.
AXES = [
    ("0 0 1", np.eye(2)),
    ("0 1 0", np.array([[1, -1], [1j, 1j]]) / np.sqrt(2)),
    ("1 0 0", np.array([[1, -1], [1, 1]]) / np.sqrt(2)),
    ("0 0 -1", np.array([[0, 1], [1, 0]])),
]


def write_nnkp(path, spinor):
    lattice = 10.26 * 0.529177210903 * (np.ones((3, 3)) - np.eye(3)) / 2
    reciprocal = 2 * np.pi * np.linalg.inv(lattice).T
    label = "spinor_projections" if spinor else "projections"
    with path.open("w") as stream:
        for name, vectors in (("real_lattice", lattice), ("recip_lattice", reciprocal)):
            print("begin", name, file=stream)
            np.savetxt(stream, vectors)
            print("end", name, file=stream)
        print(f"begin kpoints\n3\n{KPOINTS}\nend kpoints", file=stream)
        print(f"begin {label}\n{16 if spinor else 8}", file=stream)
        for site in (0, 0.25):
            for i, orbital in enumerate(("0 1", "1 1", "1 2", "1 3")):
                for spin in ((1, -1) if spinor else (1,)):
                    print(site, site, site, orbital, 1, file=stream)
                    print("0 0 1  1 0 0  1.0", file=stream)
                    if spinor:
                        print(spin, AXES[i][0], file=stream)
        print("end", label, file=stream)
        print("begin nnkpts\n1\n1 2 0 0 0\n2 3 0 0 0\n3 1 0 0 0\nend nnkpts", file=stream)
        print("begin exclude_bands\n0\nend exclude_bands", file=stream)


def run(work, abacus, spinor):
    work.mkdir()
    pp = Path(__file__).resolve().parents[3] / "tests" / "PP_ORB"
    bands, columns = (52, 16) if spinor else (26, 8)
    common = f"""INPUT_PARAMETERS
basis_type lcao
pseudo_dir {pp}
orbital_dir {pp}
ks_solver scalapack_gvx
ecutwfc 40
symmetry -1
scf_thr 1e-9
nbands {bands}
"""
    if spinor:
        common += "nspin 4\nnoncolin 1\nlspinorb 0\n"
    (work / "STRU").write_text(STRUCTURE)
    (work / "KPT").write_text("K_POINTS\n0\nGamma\n2 2 2 0 0 0\n")
    (work / "INPUT").write_text(common + "calculation scf\nout_chg 1\n")
    subprocess.run(abacus, cwd=work, check=True)
    (work / "KPT").write_text("K_POINTS\n3\nDirect\n" + "".join(
        row + " 1\n" for row in KPOINTS.splitlines()))
    write_nnkp(work / "si.nnkp", spinor)
    (work / "INPUT").write_text(
        common + "calculation nscf\ninit_chg file\ntowannier90 1\nwannier_method 1\n"
        "nnkpfile si.nnkp\nout_wannier_unk 0\nout_wannier_mmn 1\nout_wannier_amn 1\n"
    )
    subprocess.run(abacus, cwd=work, check=True)
    out = work / "OUT.ABACUS"
    with (out / "si.amn").open() as stream:
        next(stream)
        np.testing.assert_array_equal(np.fromstring(next(stream), sep=" "), [bands, 3, columns])
        rows = np.loadtxt(stream)
    np.testing.assert_equal(rows.shape, (3 * bands * columns, 5))
    amn = np.full((3, bands, columns), np.nan, dtype=complex)
    band, col, k = rows[:, :3].astype(int).T - 1
    amn[k, band, col] = rows[:, 3] + 1j * rows[:, 4]
    np.testing.assert_array_equal(np.isfinite(amn), True)
    # Both contractions cancel band phases and arbitrary rotations within degenerate subspaces.
    adjoint = amn.conj().transpose(0, 2, 1)
    links = []
    with (out / "si.mmn").open() as stream:
        next(stream)
        np.testing.assert_array_equal(np.fromstring(next(stream), sep=" "), [bands, 3, 1])
        for _ in range(3):
            i, j, _, _, _ = map(int, next(stream).split())
            data = np.loadtxt(stream, max_rows=bands * bands)
            mmn = (data[:, 0] + 1j * data[:, 1]).reshape((bands, bands), order="F")
            links.append(adjoint[i - 1] @ mmn @ amn[j - 1])
    return adjoint @ amn, np.stack(links)


def main(root, abacus):
    scalar = run(root / "scalar", abacus, False)
    spinor = run(root / "spinor", abacus, True)
    rotations = np.zeros((16, 16), dtype=complex)
    for i, (_, u) in enumerate(AXES * 2):
        rotations[2 * i:2 * i + 2, 2 * i:2 * i + 2] = u
    for reference, actual in zip(scalar, spinor):
        expected = rotations.conj().T @ np.kron(reference, np.eye(2)) @ rotations
        np.testing.assert_allclose(actual, expected, atol=1e-6, rtol=0, equal_nan=False)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as scratch:
        main(Path(scratch), sys.argv[1:])
