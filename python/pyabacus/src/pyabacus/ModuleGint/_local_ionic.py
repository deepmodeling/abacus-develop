"""Periodic local ionic potential and its fixed-density Hellmann–Feynman force."""
from operator import index
from pathlib import Path
from xml.etree import ElementTree

import numpy as np

from pyabacus.io._upf import numbers, read_upf_xml
from ._gint_pack import _local_form_factors


def _species_shells(path, g2, volume, rcut):
    path = Path(path).resolve()
    try:
        root = read_upf_xml(path)
        header = root.find("PP_HEADER")
        if (root.tag != "UPF" or root.get("version", "").split(".")[0] != "2"
                or header is None or header.get("pseudo_type", "").strip().upper() != "NC"):
            raise ValueError("expected a norm-conserving UPF version 2 pseudopotential")
        if header.get("is_coulomb", "F").strip().lower() not in ("f", "false", ".false.", "0"):
            raise ValueError("expected a numeric local pseudopotential")
        mesh = int(header.attrib["mesh_size"])
        charge = float(header.attrib["z_valence"])
        if not np.isfinite(charge) or charge <= 0:
            raise ValueError("expected a finite positive valence charge")
        r = numbers(root.find("PP_MESH/PP_R"), mesh, "PP_R")
        rab = numbers(root.find("PP_MESH/PP_RAB"), mesh, "PP_RAB")
        vloc = numbers(root.find("PP_LOCAL"), mesh, "PP_LOCAL")
        if np.any(r < 0) or np.any(np.diff(r) <= 0) or np.any(rab <= 0):
            raise ValueError("expected increasing radii and positive radial weights")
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
    """

    def __init__(self, lattice, positions, species, mesh, upf_files, ecutrho, *, pseudo_rcut=15.0):
        a = np.asarray(lattice)
        sites = np.asarray(positions)
        it = np.asarray(species)
        dims = np.asarray(mesh)
        if a.shape != (3, 3) or a.dtype.kind not in "ifu" or not np.isfinite(a).all():
            raise ValueError("lattice must be three finite real vectors")
        self._volume = abs(np.linalg.det(a))
        if not self._volume:
            raise ValueError("lattice must be nonsingular")
        if (sites.ndim != 2 or sites.shape[1] != 3 or not sites.size
                or sites.dtype.kind not in "ifu" or not np.isfinite(sites).all()):
            raise ValueError("expected finite Cartesian atom coordinates")
        if dims.shape != (3,) or dims.dtype.kind not in "iu" or np.any(dims <= 0):
            raise ValueError("mesh must contain three positive integers")
        paths = tuple(upf_files)
        if it.shape != (len(sites),) or it.dtype.kind not in "iu" or np.any(it < 0) or np.any(it >= len(paths)):
            raise ValueError("each atom needs a zero-based UPF species index")
        if not (np.isfinite(ecutrho) and np.isfinite(pseudo_rcut) and ecutrho > 0 and pseudo_rcut > 0):
            raise ValueError("density cutoff and radial cutoff must be finite and positive")
        self._mesh = tuple(map(int, dims))
        self._species = it.copy()
        # Integer lattice shifts leave all structure factors invariant.
        self._sites = (sites @ np.linalg.inv(a) % 1.0) @ a
        freqs = [np.rint(np.fft.fftfreq(n)*n) for n in self._mesh]
        miller = np.stack(np.meshgrid(*freqs, indexing="ij"), axis=-1)
        reciprocal = 2 * np.pi * np.linalg.inv(a).T
        g = miller @ reciprocal
        g2 = np.einsum("...i,...i->...", g, g)
        self._keep = g2 <= ecutrho
        # Check the same outer Miller-index faces that bound an explicit ABACUS
        # charge mesh. Odd meshes have two distinct faces outside the FFT box.
        half = (dims + 1) // 2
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
        self._shells = [_species_shells(p, shells, self._volume, pseudo_rcut) for p in paths]
        self._size = int(np.prod(self._mesh))
        vg = np.zeros(len(index), dtype=complex)
        for i in range(len(sites)):
            vg += self._atom_potential(i)
        self.field = self._real_field(vg)
        self.field.setflags(write=False)

    def _real_field(self, coefficients):
        spectrum = np.zeros(self._mesh, dtype=complex)
        spectrum[self._keep] = coefficients
        return np.ascontiguousarray(np.fft.ifftn(spectrum).real * self._size)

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
        if rho.shape != self._mesh or rho.dtype.kind not in "ifu" or not np.isfinite(rho).all():
            raise ValueError("density must be a finite real field of the charge mesh shape")
        rho_star = np.fft.fftn(rho)[self._keep].conj() / self._size
        result = np.empty((len(self._sites), 3))
        for i in range(len(result)):
            weight = (rho_star * self._atom_potential(i)).imag
            result[i] = -self._volume * np.einsum("g,gi->i", weight, self._g)
        return result
