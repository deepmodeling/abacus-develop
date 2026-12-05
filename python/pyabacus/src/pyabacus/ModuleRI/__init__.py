"""ABACUS localized resolution-of-the-identity integrals."""
from operator import index
from pathlib import Path

import numpy as np

from pyabacus._geometry import cell_lattice, cell_positions, cell_species
from ._ri import _RIIntegrator


def _partition_indices(partition):
    rank, size = map(index, partition)
    if not 0 <= rank < size:
        raise ValueError("RI partition requires 0 <= rank < size")
    return rank, size


class RIIntegrator:
    """Tabulate native RI for a fixed row lattice, atom order, basis and Coulomb kernel.

    Lattice rows are in bohr. The zero-based species indices refer to orbital_files.
    Each process owns its tables, including those used for Cartesian derivatives.
    """

    def __init__(self, lattice, species, orbital_files, *, kernel, lcao_ecut,
                 omega=0.11, singularity_correction=None, lcao_dk=0.01,
                 lcao_dr=0.01, lcao_rmax=30.0, kmesh_times=4.0, rmesh_times=None,
                 pca_threshold=1e-4, cs_inv_thr=-1.0, auxiliary_files=()):
        files = [str(Path(f).resolve(strict=True)) for f in orbital_files]
        aux = [str(Path(f).resolve(strict=True)) for f in auxiliary_files]
        if not files or (aux and len(aux) != len(files)):
            raise ValueError("provide one orbital file and optionally one auxiliary file per species")
        if any(not Path(f).is_file() for f in files + aux):
            raise ValueError("orbital and auxiliary paths must be files")
        lattice, _ = cell_lattice(lattice)
        species = cell_species(species, len(files))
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
        self._lattice = lattice.copy()
        self._natoms = len(species)
        self._native = _RIIntegrator(
            self._lattice.ravel(), species, files, aux, kernel == "hse", omega,
            singularity_correction, *meshes, pca_threshold, cs_inv_thr,
        )

    def compute(self, positions, *, derivatives=True, partition=(0, 1)):
        """Fit C, V and optional dC, dV at new Cartesian positions in bohr.

        partition=(rank, size) selects the first atoms owned by this process.
        Output layout and units match generate_ri_integrals. Earlier results
        retain their storage when this integrator is reused or destroyed.
        """
        sites = cell_positions(positions, self._natoms)
        return self._fit(sites, derivatives, _partition_indices(partition))

    def _fit(self, positions, derivatives, partition):
        fractional = np.linalg.solve(self._lattice.T, positions.T).T
        return self._native.compute(positions, fractional, derivatives, *partition)


def generate_ri_integrals(lattice, positions, species, orbital_files, *, kernel,
                          lcao_ecut, omega=0.11, singularity_correction=None,
                          lcao_dk=0.01, lcao_dr=0.01, lcao_rmax=30.0,
                          kmesh_times=4.0, rmesh_times=None, pca_threshold=1e-4,
                          cs_inv_thr=-1.0, auxiliary_files=(), derivatives=True, partition=(0, 1)):
    """Compute real Gamma-point C, V, dC, dV on one process with ABACUS two-center RI.

    For successive fixed-cell ionic steps, construct one RIIntegrator and call
    its compute method for each set of positions.

    Lattice rows and Cartesian positions are in bohr. Species are zero-based
    indices into orbital_files. Optional auxiliary files supplement the native
    on-site product PCA basis, one file per species. Use the same lcao_ecut
    (Ry) and EXX parameters as in the SCF that supplied the KS orbitals.

    Keys (i, j, (Rx, Ry, Rz)) use zero-based input atom indices and the image
    of j relative to i. C has axes (aux_i, orbital_i, orbital_j), V has axes
    (aux_i, aux_j). Each derivative is a tuple of three dictionaries, ordered
    x, y, z, for the relative Cartesian displacement at fixed cell, per bohr.
    With derivatives=False the three derivative dictionaries are empty.
    partition=(rank, size) returns disjoint blocks by first atom index, including empty partitions.
    Arrays are read-only views owning shared native tensor storage.
    HF and short-range HSE both return unit-weight interactions; multiply the
    signed exchange action by the hybrid fraction once in the LR operator.
    """
    # Reject an invalid ionic step before paying for the one-shot tabulation.
    sites = cell_positions(positions, np.size(species))
    partition = _partition_indices(partition)
    integrator = RIIntegrator(
        lattice, species, orbital_files, kernel=kernel, lcao_ecut=lcao_ecut,
        omega=omega, singularity_correction=singularity_correction, lcao_dk=lcao_dk,
        lcao_dr=lcao_dr, lcao_rmax=lcao_rmax, kmesh_times=kmesh_times,
        rmesh_times=rmesh_times, pca_threshold=pca_threshold, cs_inv_thr=cs_inv_thr,
        auxiliary_files=auxiliary_files,
    )
    return integrator._fit(sites, derivatives, partition)
