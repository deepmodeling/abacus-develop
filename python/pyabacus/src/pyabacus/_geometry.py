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


def cell_lattice(lattice):
    lattice = real_array(lattice, "lattice")
    if lattice.shape != (3, 3):
        raise ValueError("lattice must have shape (3, 3)")
    volume = abs(np.linalg.det(lattice))
    if not np.isfinite(volume) or volume == 0:
        raise ValueError("lattice must be nonsingular and have finite volume")
    return lattice, volume


def cell_positions(positions, natoms):
    positions = real_array(positions, "positions")
    if positions.shape != (natoms, 3) or not natoms:
        raise ValueError("positions must give one Cartesian site per atom in species, with shape (natoms, 3)")
    return positions


def cell_species(species, ntypes):
    species = np.asarray(species)
    if (species.ndim != 1 or not species.size or species.dtype.kind not in "iu"
            or np.any(species < 0) or np.any(species >= ntypes)):
        raise ValueError("species must give one zero-based file index per atom")
    return species


def cell_geometry(lattice, positions, species, ntypes):
    """Validate a row lattice in bohr, Cartesian sites and input-order species."""
    lattice, volume = cell_lattice(lattice)
    species = cell_species(species, ntypes)
    positions = cell_positions(positions, len(species))
    return lattice, positions, species, volume


def grid_mesh(mesh):
    mesh = np.asarray(mesh)
    if mesh.shape != (3,) or mesh.dtype.kind not in "iu" or np.any(mesh < 1):
        raise ValueError("mesh must contain three positive integers")
    return tuple(map(int, mesh))
