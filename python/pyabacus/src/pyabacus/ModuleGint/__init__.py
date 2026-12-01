"""Real-space AO blocks and Gamma-point grid integrals using ABACUS CPU Gint orbitals."""

from itertools import product
from math import prod
from typing import NamedTuple

import numpy as np

from pyabacus.ModuleNAO import RadialCollection
from ._gint_pack import _GridOrbitals

__all__ = ["GridIntegrator", "GridTile", "OrbitalImage"]


class OrbitalImage(NamedTuple):
    """One physical AO centre at positions[atom] + translation @ lattice."""

    atom: int
    translation: tuple
    orbitals: slice
    values: np.ndarray  # (points, orbitals)
    gradients: object  # spatial gradients (3, points, orbitals) in Bohr^-1, or None
    support: np.ndarray  # grid points inside the atom's orbital cutoff


class GridTile(NamedTuple):
    """One contiguous slice of the C-order flattened grid and its overlapping images."""

    points: slice
    images: tuple


def _real_array(values, name):
    raw = np.asarray(values)
    if raw.dtype.kind not in "fiu":
        raise ValueError(f"{name} must be a real numeric array")
    values = np.asarray(raw, dtype=np.float64)
    if not np.isfinite(values).all():
        raise ValueError(f"{name} must be finite")
    return values


class GridIntegrator:
    """Integrate on an unshifted uniform periodic grid using real scalar NAOs.

    lattice contains three row vectors in Bohr. positions contains Cartesian
    atomic positions in Bohr. species gives the zero-based orbital-file index
    for each atom in a ModuleNAO.RadialCollection built from .orb files.
    mesh is (nx, ny, nz), with z varying fastest. The AO order follows the
    supplied atoms, then ABACUS's (l, zeta, real spherical harmonic) order.
    Each instance owns its geometry and orbital interpolation tables.
    """

    def __init__(self, lattice, positions, species, orbitals, mesh):
        lattice = _real_array(lattice, "lattice")
        positions = _real_array(positions, "positions")
        species = np.asarray(species)
        mesh = np.asarray(mesh)
        if lattice.shape != (3, 3):
            raise ValueError("lattice must have shape (3, 3)")
        if positions.ndim != 2 or positions.shape[1] != 3 or len(positions) == 0:
            raise ValueError("positions must have shape (natoms, 3) with at least one atom")
        if species.shape != (len(positions),) or species.dtype.kind not in "iu":
            raise ValueError("species must contain one integer orbital-file index per atom")
        if mesh.shape != (3,) or mesh.dtype.kind not in "iu" or np.any(mesh < 1):
            raise ValueError("mesh must contain three positive integers")
        if not isinstance(orbitals, RadialCollection):
            raise TypeError("orbitals must be a ModuleNAO.RadialCollection")
        if np.any(species < 0) or np.any(species >= orbitals.ntype):
            raise ValueError("species index outside the radial collection")

        try:
            inverse = np.linalg.inv(lattice)
        except np.linalg.LinAlgError as exc:
            raise ValueError("lattice must be nonsingular") from exc
        self._lattice = lattice.copy()
        self._mesh = tuple(int(n) for n in mesh)
        self._size = prod(self._mesh)
        self._weight = abs(np.linalg.det(lattice)) / self._size

        self._species = tuple(int(it) for it in species)
        self._basis = {it: _GridOrbitals(orbitals, it) for it in set(self._species)}
        offsets = [0]
        self._images = []
        for atom, it in enumerate(self._species):
            basis = self._basis[it]
            offsets.append(offsets[-1] + basis.size)
            # A sphere of radius rcut spans at most rcut * |b_i| in
            # fractional component i, with b_i the dual vector without 2*pi.
            radius = basis.cutoff * np.linalg.norm(inverse, axis=0)
            fraction = positions[atom] @ inverse
            first = np.ceil(-fraction - radius).astype(int)
            last = np.floor(1 - 1 / mesh - fraction + radius).astype(int)
            image_ranges = [range(lo, hi + 1) for lo, hi in zip(first, last)]
            for translation in product(*image_ranges):
                center = positions[atom] + translation @ lattice
                self._images.append((atom, translation, center))
        self._offsets = offsets

    @property
    def nao(self):
        """Number of orbitals in one unit cell."""
        return self._offsets[-1]

    @property
    def grid_weight(self):
        """Volume per grid point, in Bohr cubed."""
        return self._weight

    def tiles(self, block_size=256, gradients=False):
        """Yield image-resolved Gint AO samples, optionally with Cartesian gradients.

        Tile slices index an array of shape mesh flattened in C order. Values
        sum over images at Gamma. Positive translation denotes the physical
        periodic image of the atom, in lattice coordinates.
        """
        if isinstance(block_size, bool) or not isinstance(block_size, (int, np.integer)) or block_size < 1:
            raise ValueError("block_size must be a positive integer")
        for begin in range(0, self._size, int(block_size)):
            end = min(begin + block_size, self._size)
            indices = np.arange(begin, end)
            frac = np.column_stack(np.unravel_index(indices, self._mesh)) / self._mesh
            points = frac @ self._lattice
            images = []
            for atom, translation, center in self._images:
                basis = self._basis[self._species[atom]]
                delta = points - center
                support = np.einsum("ij,ij->i", delta, delta) <= basis.cutoff ** 2
                if not np.any(support):
                    continue
                values, grad = basis.evaluate(delta, gradients)
                indices_ao = slice(self._offsets[atom], self._offsets[atom + 1])
                images.append(OrbitalImage(atom, translation, indices_ao, values, grad, support))
            yield GridTile(slice(begin, end), tuple(images))

    def _gamma_orbitals(self, block_size):
        for tile in self.tiles(block_size):
            npoints = tile.points.stop - tile.points.start
            phi = np.zeros((npoints, self.nao))
            for image in tile.images:
                phi[:, image.orbitals] += image.values
            yield tile.points, phi

    @staticmethod
    def _pairs(tile):
        for bra in tile.images:
            for ket in tile.images:
                if not np.any(bra.support & ket.support):
                    continue
                translation = tuple(b - a for a, b in zip(bra.translation, ket.translation))
                yield (bra.atom, ket.atom, translation), bra, ket

    def _potential(self, potential):
        potential = _real_array(potential, "potential")
        if potential.shape != self._mesh:
            raise ValueError(f"potential must have the mesh shape {self._mesh}")
        return potential.ravel()

    def local_blocks(self, potential, block_size=256):
        """Return real <i,0|V|j,R> matrices keyed by (atom_i, atom_j, R).

        Atom indices are zero-based, R is the ket-minus-bra lattice translation
        tuple, and each block has (nw_i, nw_j) rows and columns. All oriented
        blocks whose two cutoffs share at least one grid point are included.
        This index set is independent of block_size and field values.
        """
        values = self._potential(potential)
        blocks = {}
        for tile in self.tiles(block_size):
            weighted = values[tile.points, None] * self.grid_weight
            for key, bra, ket in self._pairs(tile):
                product = bra.values.T @ (weighted * ket.values)
                if key in blocks:
                    blocks[key] += product
                else:
                    blocks[key] = product
        return blocks

    def density_from_blocks(self, dm_blocks, block_size=256):
        """Contract real oriented DM(i,j,R) blocks, including occupations, onto the grid.

        Keys match local_blocks(). Both orientations are consumed independently.
        Supply both members of a Hermitian pair; omitted blocks contribute zero.
        """
        blocks = {}
        for (i, j, translation), data in dm_blocks.items():
            if any(not isinstance(a, (int, np.integer)) or not 0 <= a < len(self._species) for a in (i, j)):
                raise ValueError("density block atom index outside the cell")
            image = np.asarray(translation)
            if image.shape != (3,) or image.dtype.kind not in "iu":
                raise ValueError("density block translation must contain three integers")
            matrix = _real_array(data, "density block")
            ni = self._offsets[i + 1] - self._offsets[i]
            nj = self._offsets[j + 1] - self._offsets[j]
            if matrix.shape != (ni, nj):
                raise ValueError(f"density block must have shape {(ni, nj)}")
            blocks[i, j, tuple(image)] = matrix

        rho = np.zeros(self._size)
        for tile in self.tiles(block_size):
            for key, bra, ket in self._pairs(tile):
                matrix = blocks.get(key)
                if matrix is not None:
                    rho[tile.points] += np.einsum("ij,ij->i", bra.values @ matrix, ket.values)
        return rho.reshape(self._mesh)

    def local_matrix(self, potential, block_size=256):
        """Project a real periodic potential of shape mesh onto Gamma orbitals."""
        values = self._potential(potential)
        matrix = np.zeros((self.nao, self.nao))
        for indices, phi in self._gamma_orbitals(block_size):
            matrix += phi.T @ (values[indices, None] * phi)
        return matrix * self.grid_weight

    def density(self, dm, block_size=256):
        """Contract a real Gamma AO density matrix (including occupations) onto the mesh."""
        dm = _real_array(dm, "dm")
        if dm.shape != (self.nao, self.nao):
            raise ValueError(f"dm must have shape ({self.nao}, {self.nao})")
        rho = np.empty(self._size)
        for indices, phi in self._gamma_orbitals(block_size):
            rho[indices] = np.einsum("ij,ij->i", phi @ dm, phi)
        return rho.reshape(self._mesh)
