"""Periodic local ionic potential and its fixed-density Hellmann–Feynman force."""
from operator import index
from pathlib import Path
from xml.etree import ElementTree

import numpy as np

from pyabacus._geometry import cell_geometry, grid_mesh
from pyabacus.io._upf import numbers, read_nc_upf
from ._gint_pack import _local_form_factors


def _species_shells(path, g2, volume, rcut):
    path = Path(path).resolve()
    try:
        root, header, r, rab = read_nc_upf(path)
        if header.get("is_coulomb", "F").strip().lower() not in ("f", "false", ".false.", "0"):
            raise ValueError("expected a numeric local pseudopotential")
        mesh = len(r)
        charge = float(header.attrib["z_valence"])
        if not np.isfinite(charge) or charge <= 0:
            raise ValueError("expected a finite positive valence charge")
        vloc = numbers(root.find("PP_LOCAL"), mesh, "PP_LOCAL")
        # Match read_pseudo_upf201 and complete_default_atom, including their
        # first point above pseudo_rcut and the odd Simpson mesh.
        odd_mesh = mesh if mesh % 2 else mesh - 1
        n = min(odd_mesh, int(np.searchsorted(r, rcut, side="right")) + 1)
        if n % 2 == 0:
            n -= 1
        if n < 3:
            raise ValueError("pseudo_rcut must include at least three radial points")
        result = _local_form_factors(r[:n], rab[:n], vloc[:n], charge, g2, volume)
    except (ElementTree.ParseError, ValueError, KeyError) as exc:
        raise ValueError(f"{path}: {exc}") from exc
    print(f"Read local UPF potential from {path}")
    return result


class LocalIonicPotential:
    """Local ionic pseudopotential on an unshifted periodic FFT grid.

    Use lattice rows and Cartesian sites in bohr, zero-based species, scalar
    numeric NC UPF2 files, the charge mesh and density cutoff (Ry) of the SCF.
    Uses exact structure factors. field is in Ry. force(rho) returns only the
    movement of the ionic potentials at fixed density, in Ry/bohr.
    An optional distributed FFT supplies mesh, real_slice, reciprocal_slice,
    fftn, ifftn and sum. Its transforms use NumPy normalization and return
    local arrays; sum combines reciprocal-space partial forces.
    """

    def __init__(self, lattice, positions, species, mesh, upf_files, ecutrho, *, pseudo_rcut=15.0, fft=None):
        paths = tuple(upf_files)
        a, sites, it, self._volume = cell_geometry(lattice, positions, species, len(paths))
        self._mesh = grid_mesh(mesh)
        if not (np.isfinite(ecutrho) and np.isfinite(pseudo_rcut) and ecutrho > 0 and pseudo_rcut > 0):
            raise ValueError("density cutoff and radial cutoff must be finite and positive")
        self._species = it.copy()
        # Integer lattice shifts leave all structure factors invariant.
        inverse = np.linalg.inv(a)
        self._sites = (sites @ inverse % 1.0) @ a
        self._fft = fft
        if fft is not None and tuple(fft.mesh) != self._mesh:
            raise ValueError("FFT layout and global mesh differ")
        spectral_slice = (slice(None),)*3 if fft is None else fft.reciprocal_slice
        real_slice = (slice(None),)*3 if fft is None else fft.real_slice
        self._real_shape = tuple(len(range(*s.indices(n))) for s, n in zip(real_slice, self._mesh))
        freqs = [np.rint(np.fft.fftfreq(n)*n)[s] for n, s in zip(self._mesh, spectral_slice)]
        miller = np.stack(np.meshgrid(*freqs, indexing="ij"), axis=-1)
        reciprocal = 2 * np.pi * inverse.T
        g = miller @ reciprocal
        g2 = np.einsum("...i,...i->...", g, g)
        self._keep = g2 <= ecutrho
        # Check the same outer Miller-index faces that bound an explicit ABACUS
        # charge mesh. Odd meshes have two distinct faces outside the FFT box.
        half = (np.asarray(self._mesh) + 1) // 2
        for axis in range(3):
            # Cauchy's bound |h_i| <= |G| |a_i|/(2*pi) certifies most SCF grids.
            if np.sqrt(ecutrho)*np.linalg.norm(a[axis]) < 2*np.pi*half[axis]:
                continue
            edges = [np.arange(-n, n+1) for n in half]
            edges[axis] = [half[axis]]  # inversion supplies the opposite face
            face = np.stack(np.meshgrid(*edges, indexing="ij"), axis=-1) @ reciprocal
            if np.any(np.einsum("...i,...i->...", face, face) <= ecutrho):
                raise ValueError("charge mesh does not resolve the supplied cutoff")
        shells, index = np.unique(g2[self._keep], return_inverse=True)
        self._g = g[self._keep]
        self._index = index
        self._shells = [_species_shells(p, shells, self._volume, pseudo_rcut) if len(shells) else np.empty(0) for p in paths]
        self._size = int(np.prod(self._mesh))
        vg = np.zeros(len(index), dtype=complex)
        for i in range(len(sites)):
            vg += self._atom_potential(i)
        self.field = self._real_field(vg)
        self.field.setflags(write=False)

    def _real_field(self, coefficients):
        spectrum = np.zeros(self._keep.shape, dtype=complex)
        spectrum[self._keep] = coefficients
        return np.ascontiguousarray((np.fft if self._fft is None else self._fft).ifftn(spectrum).real * self._size)

    def _atom_potential(self, i):
        phase = np.einsum("gi,i->g", self._g, self._sites[i])
        return self._shells[self._species[i]][self._index] * np.exp(-1j * phase)

    def derivative_field(self, atom, axis):
        """Return the Gamma ionic field derivative dV/dR for one atom and axis.

        Both indices start at zero. Values are in Ry/bohr with the AO basis
        held fixed. grid.local_matrix(result) gives the explicit AO term.
        """
        atom = index(atom)
        axis = index(axis)
        if not 0 <= atom < len(self._sites) or not 0 <= axis < 3:
            raise IndexError("atom or Cartesian axis out of range")
        derivative = -1j*self._g[:, axis]*self._atom_potential(atom)
        return self._real_field(derivative)

    def force(self, density):
        """Contract -dV_ion/dR with the real density (electrons/bohr^3).

        Negative or signed response densities are accepted without rescaling.
        No AO Pulay term is included. Add cal_gint_fvl(field, packed_dm)
        for the complete ionic-potential contribution of a symmetric AO DM.
        """
        rho = np.asarray(density)
        if rho.shape != self._real_shape or rho.dtype.kind not in "ifu" or not np.isfinite(rho).all():
            raise ValueError("density must be a finite real field of the charge mesh shape")
        rho_star = (np.fft if self._fft is None else self._fft).fftn(rho)[self._keep].conj() / self._size
        result = np.empty((len(self._sites), 3))
        for i in range(len(result)):
            weight = (rho_star * self._atom_potential(i)).imag
            result[i] = -self._volume * np.einsum("g,gi->i", weight, self._g)
        return result if self._fft is None else self._fft.sum(result)
