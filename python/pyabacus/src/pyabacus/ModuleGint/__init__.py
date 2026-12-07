"""Real-space AO blocks and Gamma-point grid integrals using native ABACUS Gint."""

from math import prod
from typing import NamedTuple

import numpy as np

from pyabacus.ModuleNAO import RadialCollection
from pyabacus._geometry import cell_geometry, grid_mesh, real_array
from ._gint_pack import _NativeGrid, cuda_available
from ._local_ionic import LocalIonicPotential
from ._distributed import DistributedGridIntegrator

__all__ = ["GridIntegrator", "DistributedGridIntegrator", "GridTile", "OrbitalImage", "LocalIonicPotential", "cuda_available"]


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


class GridIntegrator:
    """Integrate on an unshifted uniform periodic grid using real scalar NAOs.

    lattice contains three row vectors in Bohr. positions contains Cartesian
    atomic positions in Bohr. species gives the zero-based orbital-file index
    for each atom in a ModuleNAO.RadialCollection built from .orb files.
    mesh is (nx, ny, nz), with z varying fastest. The AO order follows the
    supplied atoms, then ABACUS's (l, zeta, real spherical harmonic) order.
    grid_slice optionally selects a nonempty rectangular box of the global mesh.
    Mesh fields and tile indices are local to this box. Matrix and force outputs
    are partial integrals; sum matching AO blocks or atomic forces across boxes.
    Each instance owns its geometry and orbital interpolation tables.
    """

    def __init__(self, lattice, positions, species, orbitals, mesh, *, device="cpu", grid_slice=None):
        if not isinstance(orbitals, RadialCollection):
            raise TypeError("orbitals must be a ModuleNAO.RadialCollection")
        if device not in ("cpu", "cuda"):
            raise ValueError("device must be 'cpu' or 'cuda'")
        lattice, positions, species, volume = cell_geometry(lattice, positions, species, orbitals.ntype)
        self._lattice = lattice.copy()
        self._positions = positions.copy()
        self._mesh = grid_mesh(mesh)
        if grid_slice is None:
            grid_slice = (slice(None),) * 3
        if len(grid_slice) != 3 or any(not isinstance(s, slice) or s.step not in (None, 1) for s in grid_slice):
            raise ValueError("grid_slice requires three contiguous slices")
        bounds = [s.indices(n) for s, n in zip(grid_slice, self._mesh)]
        self._origin = tuple(lo for lo, hi, step in bounds)
        self._extent = tuple(hi-lo for lo, hi, step in bounds)
        self._size = prod(self._extent)
        self._weight = volume / prod(self._mesh)
        self._native = _NativeGrid(
            lattice.ravel(), positions @ np.linalg.inv(lattice), species, orbitals, self._mesh, device == "cuda",
            self._origin, self._extent
        )
        self._offsets = self._native.ao_offsets
        self._layout = None
        self._slices = None
        self._sampled = None
        self._images = None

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

        Tile slices index the local mesh box flattened in C order. Values
        sum over images at Gamma. Positive translation denotes the physical
        periodic image of the atom, in lattice coordinates.
        """
        _check_block_size(block_size)
        if self._images is None:
            self._images = [(i, translation, self._positions[i] + translation @ self._lattice, image)
                            for i, translation, image in self._native.sampling_images()]
        for begin in range(0, self._size, int(block_size)):
            end = min(begin + block_size, self._size)
            indices = np.arange(begin, end)
            local = np.column_stack(np.unravel_index(indices, self._extent))
            frac = (local + self._origin) / self._mesh
            points = frac @ self._lattice
            images = []
            for atom, translation, center, image in self._images:
                delta = points - center
                support = np.einsum("ij,ij->i", delta, delta) <= image.cutoff ** 2
                if not np.any(support):
                    continue
                values, grad = image.evaluate(delta, gradients)
                indices_ao = slice(self._offsets[atom], self._offsets[atom + 1])
                images.append(OrbitalImage(atom, translation, indices_ao, values, grad, support))
            yield GridTile(slice(begin, end), tuple(images))

    def cal_gint_vl(self, potential):
        """Project a real periodic mesh to a flat float64 array in block_layout order."""
        return self._native.cal_gint_vl(real_array(potential, "potential"), False)

    def cal_gint_rho(self, values, *, symmetric=False):
        """Contract packed real DM values in block_layout order (including occupations).

        An optional leading spin axis (one or two channels) is kept on output.
        Both orientations are consumed. Set symmetric=True only for a density
        matrix satisfying D(i,j,R) = D(j,i,-R).T.
        """
        return self._native.cal_gint_rho(real_array(values, "density matrix"), symmetric, False)

    def cal_gint_tau(self, values, *, symmetric=False):
        """Return ABACUS kinetic density sum(D * grad(phi_i) . grad(phi_j)).

        The input and spin axes follow cal_gint_rho. Divide by two for LibXC.
        """
        return self._native.cal_gint_tau(real_array(values, "density matrix"), symmetric, False)

    def cal_gint_rho_tau(self, values, *, symmetric=False):
        """Return (rho, ABACUS kinetic density) from the same packed DM buffers."""
        return self._native.cal_gint_rho_tau(real_array(values, "density matrix"), symmetric, False)

    def cal_gint_dvlocal(self, potential):
        """Return <i,0|V|grad j,R> for x, y, z as a (3, packed_size) array.

        Each row follows block_layout, including both orientations. The gradient
        acts on the ket's spatial coordinate. A derivative with respect to that
        ket centre carries a minus sign. This native kernel runs on the CPU.
        """
        return self._native.cal_gint_dvlocal(real_array(potential, "potential"))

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
        field = real_array(potential, "potential")
        values = real_array(packed_dm, "density matrix")
        if field.ndim == 3 and values.ndim == 1:
            field = field[None]
            values = values[None]
        return self._native.cal_gint_fvl(field, values)

    def local_blocks(self, potential, block_size=256):
        """Return oriented <i,0|V|j,R> blocks whose cutoffs share a grid point.

        The native grid chooses its own big-grid sizes. block_size is accepted
        for compatibility. Only tiles() uses Python-visible chunk sizes.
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

    def density_from_blocks(self, dm_blocks, block_size=256, *, symmetric=False):
        """Contract oriented DM(i,j,R) blocks. Set symmetric for D(i,j,R) = D(j,i,-R).T.

        Missing blocks contribute zero. Supply both orientations for a symmetric DM.
        """
        return self.cal_gint_rho(self._pack_blocks(dm_blocks, block_size), symmetric=symmetric)

    def kinetic_density_from_blocks(self, dm_blocks, block_size=256, *, symmetric=False):
        """Contract oriented DM blocks with AO gradients as in cal_gint_tau."""
        return self.cal_gint_tau(self._pack_blocks(dm_blocks, block_size), symmetric=symmetric)

    def density_and_kinetic_density_from_blocks(self, dm_blocks, block_size=256, *, symmetric=False):
        """Pack the oriented DM blocks once and return both mesh fields."""
        return self.cal_gint_rho_tau(self._pack_blocks(dm_blocks, block_size), symmetric=symmetric)

    def _pack_blocks(self, dm_blocks, block_size):
        _check_block_size(block_size)
        values = np.zeros(self._native.size)
        if self._slices is None:
            self._slices = {
                (i, j, r): slice(start, start + rows * cols)
                for i, j, r, start, rows, cols in self.block_layout
            }
        for (i, j, r), block in dm_blocks.items():
            if any(not isinstance(a, (int, np.integer)) or not 0 <= a < len(self._positions) for a in (i, j)):
                raise ValueError("density block atom index outside the cell")
            translation = np.asarray(r)
            if translation.shape != (3,) or translation.dtype.kind not in "iu":
                raise ValueError("density block translation must contain three integers")
            data = real_array(block, "density block")
            shape = (self._offsets[i+1] - self._offsets[i], self._offsets[j+1] - self._offsets[j])
            if data.shape != shape:
                raise ValueError(f"density block must have shape {shape}")
            dest = self._slices.get((i, j, tuple(translation)))
            if dest is not None:
                values[dest] = data.ravel()
        return values

    def local_matrix(self, potential, block_size=256):
        """Project the potential and fold real-space blocks to a dense Gamma AO matrix."""
        _check_block_size(block_size)
        return self._native.cal_gint_vl(real_array(potential, "potential"), True)

    def density(self, dm, block_size=256, *, symmetric=False):
        """Contract a real Gamma AO density matrix. Set symmetric when dm equals dm.T."""
        _check_block_size(block_size)
        return self._native.cal_gint_rho(real_array(dm, "dm"), symmetric, True)

    def kinetic_density(self, dm, block_size=256, *, symmetric=False):
        """Return ABACUS kinetic density for a real Gamma AO density matrix."""
        _check_block_size(block_size)
        return self._native.cal_gint_tau(real_array(dm, "dm"), symmetric, True)

    def density_and_kinetic_density(self, dm, block_size=256, *, symmetric=False):
        """Return both mesh fields from a real Gamma DM, packed once per spin."""
        _check_block_size(block_size)
        return self._native.cal_gint_rho_tau(real_array(dm, "dm"), symmetric, True)


def _check_block_size(block_size):
    if isinstance(block_size, bool) or not isinstance(block_size, (int, np.integer)) or block_size < 1:
        raise ValueError("block_size must be a positive integer")
