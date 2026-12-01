"""ABACUS localized resolution-of-the-identity integrals."""
from pathlib import Path

import numpy as np

from ._ri import _generate


def generate_ri_integrals(lattice, positions, species, orbital_files, *, kernel,
                          lcao_ecut, omega=0.11, singularity_correction=None,
                          lcao_dk=0.01, lcao_dr=0.01, lcao_rmax=30.0,
                          kmesh_times=4.0, rmesh_times=None, pca_threshold=1e-4,
                          cs_inv_thr=-1.0, auxiliary_files=(), derivatives=True):
    """Compute real Gamma-point C, V, dC, dV on one process with ABACUS two-center RI.

    Lattice rows and Cartesian positions are in bohr. Species are zero-based
    indices into orbital_files. Optional auxiliary files supplement the native
    on-site product PCA basis, one file per species. Use the same lcao_ecut
    (Ry) and EXX parameters as in the SCF that supplied the KS orbitals.

    Keys (i, j, (Rx, Ry, Rz)) use zero-based input atom indices and the image
    of j relative to i. C has axes (aux_i, orbital_i, orbital_j), V has axes
    (aux_i, aux_j). Each derivative is a tuple of three dictionaries, ordered
    x, y, z, for the relative Cartesian displacement at fixed cell, per bohr.
    With derivatives=False the three derivative dictionaries are empty.
    Arrays are read-only views owning shared native tensor storage.
    HF and short-range HSE both return unit-weight interactions; multiply the
    signed exchange action by the hybrid fraction once in the LR operator.
    """
    if np.iscomplexobj(lattice) or np.iscomplexobj(positions):
        raise ValueError("lattice and positions must be real")
    a = np.asarray(lattice, dtype=float)
    p = np.asarray(positions, dtype=float)
    s = np.asarray(species)
    if a.shape != (3, 3) or not np.isfinite(a).all() or not np.linalg.det(a):
        raise ValueError("lattice must contain three finite independent vectors")
    if p.ndim != 2 or p.shape[1] != 3 or not p.size or not np.isfinite(p).all():
        raise ValueError("positions must contain a finite Cartesian triple per atom")
    files = [str(Path(f).resolve(strict=True)) for f in orbital_files]
    aux = [str(Path(f).resolve(strict=True)) for f in auxiliary_files]
    if not files or (aux and len(aux) != len(files)):
        raise ValueError("provide one orbital file and optionally one auxiliary file per species")
    if any(not Path(f).is_file() for f in files + aux):
        raise ValueError("orbital and auxiliary paths must be files")
    if s.shape != (len(p),) or s.dtype.kind not in "iu" or np.any(s < 0) or np.any(s >= len(files)):
        raise ValueError("species must supply an orbital file index for each atom")
    if kernel not in ("hf", "hse"):
        raise ValueError("kernel must be hf or hse")
    if singularity_correction is None:
        singularity_correction = "spencer" if kernel == "hf" else "limits"
    if singularity_correction not in ("spencer", "limits"):
        raise ValueError("supported two-center singularity corrections are spencer and limits")
    if lcao_dr != 0.01:
        raise ValueError("native Center2_Orb RI interpolation requires lcao_dr=0.01 bohr")
    if rmesh_times is None:
        rmesh_times = 5.0 if kernel == "hf" else 1.5
    meshes = [lcao_ecut, lcao_dk, lcao_dr, lcao_rmax, kmesh_times, rmesh_times]
    if not all(np.isfinite(x) and x > 0 for x in meshes) or min(kmesh_times, rmesh_times) < 1:
        raise ValueError("mesh settings must be positive and mesh multipliers at least one")
    if not np.isfinite([cs_inv_thr, pca_threshold, omega]).all() or not 0 <= pca_threshold < 1:
        raise ValueError("provide finite RI kernel parameters and 0 <= pca_threshold < 1")
    if kernel == "hse" and omega <= 0:
        raise ValueError("HSE requires positive omega in inverse bohr")
    frac = np.linalg.solve(a.T, p.T).T
    images = np.floor(frac)
    if np.max(np.abs(images)) > np.iinfo(np.int32).max // 4:
        raise ValueError("atomic image outside the native integer range")
    # Subtract lattice translations directly to retain precision within a cell.
    wrapped = p - images @ a
    return _generate(a, wrapped, s, images.astype(np.int32), files, aux, kernel == "hse",
                     omega, singularity_correction, *meshes, pca_threshold, cs_inv_thr, derivatives)
