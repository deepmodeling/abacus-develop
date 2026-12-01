"""Real-space AO blocks and Gamma-point grid integrals using native ABACUS Gint."""

from itertools import product
from math import prod
from typing import NamedTuple

import numpy as np

from pyabacus.ModuleNAO import RadialCollection
from ._gint_pack import _NativeGrid, cuda_available
from ._local_ionic import LocalIonicPotential

__all__ = ["GridIntegrator", "GridTile", "OrbitalImage", "LocalIonicPotential", "cuda_available"]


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

    def __init__(self, lattice, positions, species, orbitals, mesh, *, device="cpu"):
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
        if device not in ("cpu", "cuda"):
            raise ValueError("device must be 'cpu' or 'cuda'")
        self._native = _NativeGrid(
            lattice.ravel(), positions @ inverse, self._species, orbitals, self._mesh, device == "cuda"
        )
        self._positions = positions.copy()
        self._inverse = inverse
        self._offsets = [0]
        for atom in range(len(species)):
            self._offsets.append(self._offsets[-1] + self._native.atom_size(atom))
        self._layout = None
        self._slices = None
        self._sampled = None

    def _images(self):
        for atom, position in enumerate(self._positions):
            radius = self._native.atom_cutoff(atom) * np.linalg.norm(self._inverse, axis=0)
            fraction = position @ self._inverse
            first = np.ceil(-fraction - radius).astype(int)
            last = np.floor(1 - 1 / np.asarray(self._mesh) - fraction + radius).astype(int)
            for translation in product(*(range(lo, hi + 1) for lo, hi in zip(first, last))):
                yield atom, translation, position + translation @ self._lattice

    @property
    def block_layout(self):
        """Native ordered (bra atom, ket atom, R, offset, rows, cols) block descriptors.

        Use values[offset:offset+rows*cols].reshape(rows, cols) for a block.
        R is the ket-minus-bra translation relative to the supplied atom positions.
        The fixed layout includes geometric candidates even on very coarse grids.
        """
        if self._layout is None:
            self._layout = self._native.layout
        return self._layout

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
        _check_block_size(block_size)
        images_to_sample = tuple(self._images())
        for begin in range(0, self._size, int(block_size)):
            end = min(begin + block_size, self._size)
            indices = np.arange(begin, end)
            frac = np.column_stack(np.unravel_index(indices, self._mesh)) / self._mesh
            points = frac @ self._lattice
            images = []
            for atom, translation, center in images_to_sample:
                cutoff = self._native.atom_cutoff(atom)
                delta = points - center
                support = np.einsum("ij,ij->i", delta, delta) <= cutoff ** 2
                if not np.any(support):
                    continue
                values, grad = self._native.evaluate(atom, delta, gradients)
                indices_ao = slice(self._offsets[atom], self._offsets[atom + 1])
                images.append(OrbitalImage(atom, translation, indices_ao, values, grad, support))
            yield GridTile(slice(begin, end), tuple(images))

    def cal_gint_vl(self, potential):
        """Project a real periodic mesh to a flat float64 array in block_layout order."""
        return self._native.cal_gint_vl(_real_array(potential, "potential"), False)

    def cal_gint_rho(self, values, *, symmetric=False):
        """Contract packed real DM values in block_layout order (including occupations).

        Both orientations are consumed. Set symmetric=True only for a density
        matrix satisfying D(i,j,R) = D(j,i,-R).T.
        """
        return self._native.cal_gint_rho(_real_array(values, "density matrix"), symmetric, False)

    def cal_gint_dvlocal(self, potential):
        """Return <i,0|V|grad j,R> for x, y, z as a (3, packed_size) array.

        Each row follows block_layout, including both orientations. The gradient
        acts on the ket's spatial coordinate. A derivative with respect to that
        ket centre carries a minus sign. This native kernel runs on the CPU.
        """
        return self._native.cal_gint_dvlocal(_real_array(potential, "potential"))

    def cal_gint_fvl(self, potential, packed_dm):
        """Return the local-potential AO force contribution, shape (natoms, 3).

        Supply a real mesh and a packed real DM, or give both a matching leading
        spin axis (one or two channels). Include occupations and k weights in
        the DM. Rows follow the supplied atom order. V in Ry gives Ry/Bohr.

        ABACUS accumulates twice the contraction of P(i,j,R) with
        <i,0|V|grad j,R> on atom j. For the two-sided AO force, use a DM
        symmetric under (i,j,R) -> (j,i,-R) and block transpose. A general
        directed DM returns the doubled ket contribution without symmetrization.
        """
        field = _real_array(potential, "potential")
        values = _real_array(packed_dm, "density matrix")
        if field.ndim == 3 and values.ndim == 1:
            field = field[None]
            values = values[None]
        return self._native.cal_gint_fvl(field, values)

    def local_blocks(self, potential, block_size=256):
        """Return oriented <i,0|V|j,R> blocks whose cutoffs share a grid point.

        The native grid chooses its own big-grid sizes. block_size is accepted
        for compatibility, and controls chunking only in the diagnostic tiles().
        """
        _check_block_size(block_size)
        values = self.cal_gint_vl(potential)
        if self._sampled is None:
            sampled = self._native.sampled_blocks()
            self._sampled = [block for block, used in zip(self.block_layout, sampled) if used]
        return {
            (i, j, r): values[start:start + rows * cols].reshape(rows, cols)
            for i, j, r, start, rows, cols in self._sampled
        }

    def density_from_blocks(self, dm_blocks, block_size=256):
        """Contract real oriented DM(i,j,R) blocks. Missing blocks contribute zero."""
        _check_block_size(block_size)
        values = np.zeros(self._native.size)
        if self._slices is None:
            self._slices = {
                (i, j, r): slice(start, start + rows * cols)
                for i, j, r, start, rows, cols in self.block_layout
            }
        for (i, j, r), block in dm_blocks.items():
            if any(not isinstance(a, (int, np.integer)) or not 0 <= a < len(self._species) for a in (i, j)):
                raise ValueError("density block atom index outside the cell")
            translation = np.asarray(r)
            if translation.shape != (3,) or translation.dtype.kind not in "iu":
                raise ValueError("density block translation must contain three integers")
            data = _real_array(block, "density block")
            shape = (self._offsets[i+1] - self._offsets[i], self._offsets[j+1] - self._offsets[j])
            if data.shape != shape:
                raise ValueError(f"density block must have shape {shape}")
            dest = self._slices.get((i, j, tuple(translation)))
            if dest is not None:
                values[dest] = data.ravel()
        return self._native.cal_gint_rho(values, False, False)

    def local_matrix(self, potential, block_size=256):
        """Project the potential and fold real-space blocks to a dense Gamma AO matrix."""
        _check_block_size(block_size)
        return self._native.cal_gint_vl(_real_array(potential, "potential"), True)

    def density(self, dm, block_size=256):
        """Contract a dense real Gamma AO density matrix (including occupations)."""
        _check_block_size(block_size)
        return self._native.cal_gint_rho(_real_array(dm, "dm"), False, True)


def _check_block_size(block_size):
    if isinstance(block_size, bool) or not isinstance(block_size, (int, np.integer)) or block_size < 1:
        raise ValueError("block_size must be a positive integer")
