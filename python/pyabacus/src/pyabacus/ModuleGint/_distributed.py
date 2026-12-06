"""Redistribute block-cyclic AO matrices to native Gint atom blocks."""
from operator import index

import numpy as np

from pyabacus._geometry import grid_mesh, real_array


class DistributedGridIntegrator:
    """Collective real scalar Gint on an MPI communicator and a 2D AO process grid.

    process_grid=(Pr,Pc) uses communicator ranks in row-major order and the
    first matrix block belongs to (0,0). block_size is the square AO block
    width. rows and cols list global AO indices in local storage order.
    grid_slice identifies the local real-space field. local_matrix/density
    use dense Gamma fragments. local_blocks/density_from_blocks retain R.
    All members call methods in the same order.
    """

    def __init__(self, lattice, positions, species, orbitals, mesh, *, comm,
                 process_grid, block_size, device="cpu", grid_slice=None):
        from . import GridIntegrator
        from mpi4py import MPI

        self._comm = comm
        def layout():
            pr, pc = map(index, process_grid)
            nb = index(block_size)
            if min(pr, pc, nb) < 1 or pr*pc != comm.size:
                raise ValueError("invalid AO process grid or block size")
            return pr, pc, nb, grid_mesh(mesh)

        pr, pc, nb, mesh = self._collect(layout)
        if grid_slice is None:
            grid_slice = (slice(comm.rank*mesh[0]//comm.size, (comm.rank+1)*mesh[0]//comm.size),
                          slice(None), slice(None))
        def make_grid():
            return GridIntegrator(lattice, positions, species, orbitals, mesh,
                                  grid_slice=grid_slice, device=device)

        self._grid = self._collect(make_grid)
        self.grid_slice = tuple(slice(start, start+width)
                                for start, width in zip(self._grid._origin, self._grid._extent))
        params = (mesh, self._grid.nao, tuple(self._grid._offsets), pr, pc, nb)
        bounds = tuple((s.start, s.stop) for s in self.grid_slice)
        geometry = comm.allgather((params, bounds))
        boxes = []
        volume = 0
        for other_params, box in geometry:
            if other_params != params:
                raise ValueError("AO and mesh layouts must agree across the communicator")
            if any(all(lo < b and a < hi for (lo, hi), (a, b) in zip(box, other)) for other in boxes):
                raise ValueError("real-space grid boxes overlap")
            boxes.append(box)
            volume += int(np.prod([hi-lo for lo, hi in box]))
        if volume != int(np.prod(mesh)):
            raise ValueError("real-space grid boxes must cover the global mesh")
        offsets = self._grid._offsets
        self.nao = self._grid.nao
        self.grid_weight = self._grid.grid_weight
        irow, icol = divmod(comm.rank, pc)
        ao = np.arange(self.nao)
        self.rows = ao[ao//nb % pr == irow]
        self.cols = ao[ao//nb % pc == icol]
        self.rows.setflags(write=False)
        self.cols.setflags(write=False)
        self.shape = (len(self.rows), len(self.cols))

        # Each grid atom block requests a rectangle from every intersecting AO
        # owner. Exchange keys once. Subsequent transfers carry only doubles.
        keys = [[] for _ in range(comm.size)]
        indices = [[] for _ in range(comm.size)]
        for i, j, r, offset, nr, nc in self._grid.block_layout:
            row_owner = (offsets[i]+np.arange(nr))//nb % pr
            col_owner = (offsets[j]+np.arange(nc))//nb % pc
            for u in np.unique(row_owner):
                row = np.flatnonzero(row_owner == u)
                for v in np.unique(col_owner):
                    col = np.flatnonzero(col_owner == v)
                    dest = u*pc+v
                    keys[dest].append((i, j, r))
                    indices[dest].append((offset+row[:, None]*nc+col).ravel())
        def flatten(parts):
            return np.concatenate(parts) if parts else np.empty(0, dtype=np.intp)
        self._grid_indices = flatten([x for batch in indices for x in batch])
        self._grid_counts = [sum(x.size for x in batch) for batch in indices]
        requests = comm.alltoall(keys)
        self._blocks = {}
        dense, sparse = [], []
        self._ao_counts = []
        ndata = 0
        for batch in requests:
            count = 0
            for key in batch:
                i, j, _ = key
                row = np.flatnonzero((offsets[i] <= self.rows) & (self.rows < offsets[i+1]))
                col = np.flatnonzero((offsets[j] <= self.cols) & (self.cols < offsets[j+1]))
                n = len(row)*len(col)
                if key not in self._blocks:
                    self._blocks[key] = (slice(ndata, ndata+n), (len(row), len(col)))
                    ndata += n
                span, _ = self._blocks[key]
                sparse.append(np.arange(span.start, span.stop))
                dense.append((row[:, None]*len(self.cols)+col).ravel())
                count += n
            self._ao_counts.append(count)
        self._dense = flatten(dense)
        self._sparse = flatten(sparse)
        self._ndata = ndata
        self._mpi_double = MPI.DOUBLE

    @property
    def block_shapes(self):
        """Local (rows, cols) for each owned (i, j, R) block, in global AO order."""
        return {key: shape for key, (_, shape) in self._blocks.items()}

    def _exchange(self, values, send_counts, recv_counts):
        recv = np.empty(sum(recv_counts))
        self._comm.Alltoallv([values, send_counts, self._mpi_double],
                             [recv, recv_counts, self._mpi_double])
        return recv

    def _collect(self, fn):
        try:
            value = fn()
            error = None
        except Exception as exc:
            value, error = None, str(exc)
        for error in self._comm.allgather(error):
            if error is not None:
                raise ValueError(error)
        return value

    def _pack_dm(self, dm):
        def validate():
            d = real_array(dm, "dm")
            if d.shape != self.shape:
                raise ValueError(f"expected local Gamma DM of shape {self.shape}")
            return d.ravel()
        return self._to_grid(self._collect(validate), self._dense)

    def _to_grid(self, values, indices):
        received = self._exchange(values[indices], self._ao_counts, self._grid_counts)
        packed = np.empty(len(received))
        packed[self._grid_indices] = received
        return packed

    def density(self, dm, *, symmetric=False):
        """Evaluate local rho from a 2D Gamma DM. Set symmetric if the global DM equals its transpose."""
        return self._grid.cal_gint_rho(self._pack_dm(dm), symmetric=symmetric)

    def kinetic_density(self, dm, *, symmetric=False):
        """Return local ABACUS kinetic density from one 2D-distributed Gamma DM."""
        return self._grid.cal_gint_tau(self._pack_dm(dm), symmetric=symmetric)

    def density_and_kinetic_density(self, dm, *, symmetric=False):
        """Return both local mesh fields with one AO-to-grid DM exchange."""
        return self._grid.cal_gint_rho_tau(self._pack_dm(dm), symmetric=symmetric)

    def basis_force(self, field, dm):
        """Return the total scalar AO basis force from a local field and local Gamma DM."""
        packed = self._pack_dm(dm)
        partial = self._collect(lambda: self._grid.cal_gint_fvl(field, packed))
        total = np.empty_like(partial)
        self._comm.Allreduce(partial, total)
        return total

    def density_from_blocks(self, dm, *, symmetric=False):
        """Use local (bra, ket, R) fragments. Missing blocks are zero.

        Set symmetric for a global D(i,j,R) = D(j,i,-R).T with both orientations supplied.
        """
        return self._grid.cal_gint_rho(self._pack_blocks(dm), symmetric=symmetric)

    def kinetic_density_from_blocks(self, dm, *, symmetric=False):
        """Return local ABACUS kinetic density from oriented AO block fragments."""
        return self._grid.cal_gint_tau(self._pack_blocks(dm), symmetric=symmetric)

    def density_and_kinetic_density_from_blocks(self, dm, *, symmetric=False):
        """Exchange the oriented AO fragments once and return both local mesh fields."""
        return self._grid.cal_gint_rho_tau(self._pack_blocks(dm), symmetric=symmetric)

    def _pack_blocks(self, dm):
        def pack():
            values = np.zeros(self._ndata)
            for key, block in dm.items():
                span, shape = self._blocks[key]
                a = real_array(block, "density block")
                if a.shape != shape:
                    raise ValueError(f"expected local block {key} of shape {shape}")
                values[span] = a.ravel()
            return values
        return self._to_grid(self._collect(pack), self._sparse)

    def _project(self, field, indices, size):
        packed = self._collect(lambda: self._grid.cal_gint_vl(field))
        received = self._exchange(packed[self._grid_indices], self._grid_counts, self._ao_counts)
        values = np.zeros(size)
        np.add.at(values, indices, received)
        return values

    def local_matrix(self, field):
        """Project a local real-space field into this rank's 2D Gamma matrix."""
        return self._project(field, self._dense, len(self.rows)*len(self.cols)).reshape(self.shape)

    def local_blocks(self, field):
        """Return this rank's sparse hR fragments, preserving each translation."""
        values = self._project(field, self._sparse, self._ndata)
        return {key: values[span].reshape(shape) for key, (span, shape) in self._blocks.items()}
