"""Array conventions shared by the in-memory integral interfaces."""

import numpy as np


def real_array(values, name):
    values = np.asarray(values)
    if values.dtype.kind not in "fiu":
        raise ValueError(f"{name} must be a real numeric array")
    values = np.asarray(values, dtype=np.float64)
    if not np.isfinite(values).all():
        raise ValueError(f"{name} must be finite")
    return values


def cell_geometry(lattice, positions, species, ntypes):
    """Validate a row lattice in bohr, Cartesian sites and input-order species."""
    lattice = real_array(lattice, "lattice")
    positions = real_array(positions, "positions")
    species = np.asarray(species)
    if lattice.shape != (3, 3):
        raise ValueError("lattice must have shape (3, 3)")
    volume = abs(np.linalg.det(lattice))
    if not np.isfinite(volume) or volume == 0:
        raise ValueError("lattice must be nonsingular and have finite volume")
    if positions.ndim != 2 or positions.shape[1] != 3 or not positions.size:
        raise ValueError("positions must have shape (natoms, 3) with at least one atom")
    if (species.shape != (len(positions),) or species.dtype.kind not in "iu"
            or np.any(species < 0) or np.any(species >= ntypes)):
        raise ValueError("species must give one zero-based file index per atom")
    return lattice, positions, species, volume


def grid_mesh(mesh):
    mesh = np.asarray(mesh)
    if mesh.shape != (3,) or mesh.dtype.kind not in "iu" or np.any(mesh < 1):
        raise ValueError("mesh must contain three positive integers")
    return tuple(map(int, mesh))
