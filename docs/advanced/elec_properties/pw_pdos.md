# Experimental plane-wave PDOS with numerical atomic orbitals

This prototype keeps the Kohn–Sham wavefunctions in the plane-wave basis and
uses numerical atomic orbitals only for postprocessing. Enable `out_pdos true`
together with `out_dos 1`. The implementation is opt-in and supports
norm-conserving pseudopotentials, collinear `nspin 1/2`, and single-point KSDFT
SCF/NSCF calculations. It also works alongside PW DFT+U in an MPI build.

## Definitions and existing implementations

The projection convention must be specified when comparing PDOS between codes.
Atomic PDOS is basis dependent and need not sum to the entire plane-wave DOS.

| Code / method | Local representation | Relevant consequence |
| --- | --- | --- |
| [Quantum ESPRESSO `projwfc.x`](https://www.quantum-espresso.org/Doc/INPUT_PROJWFC.html) | Orthogonalized atomic wavefunctions, Löwdin charges and spilling | A suitable model for positive atomic-orbital spectral weights; a separate PAW option exists. |
| [VASP `LORBIT`](https://www.vasp.at/wiki/LORBIT) | Spherical harmonics inside `RWIGS` spheres for values below 10; PAW projectors for values at least 10 | The localization definition differs from an NAO subspace. Atomic radii and projector choices influence the weights. |
| [CASTEP population analysis](https://www.tcm.phy.cam.ac.uk/castep/documentation/WebHelp/content/modules/castep/thcastepmulliken.htm) | Projection of PW states onto a nonorthogonal atomic basis, followed by population analysis | Includes the atomic overlap matrix and checks the basis with spilling. |
| [ABINIT `prtdos`](https://docs.abinit.org/variables/files/#prtdos) | Angular-momentum-resolved local DOS in atom-centered spheres, with optional m decomposition | The integration radius is part of the definition. |
| [GPAW DOS](https://gpaw.readthedocs.io/tutorialsexercises/electronic/dos/dos.html) | Atomic, molecular and spatial local projections within PAW | The all-electron overlap includes PAW augmentation terms; a bare pseudo-wavefunction overlap cannot replace them. |

The atomic-subspace projector and spilling diagnostic follow the general
framework of Sánchez-Portal, Artacho and Soler,
[Solid State Communications 95, 685 (1995)](https://doi.org/10.1016/0038-1098(95)00341-X)
([preprint, Eqs. 1–4](https://arxiv.org/pdf/cond-mat/9505075)), and their
[extended analysis](https://arxiv.org/pdf/cond-mat/9509053).
These papers develop the nonorthogonal projection framework; the positive
orbital partition chosen for this prototype is the symmetric Löwdin partition.

## Mathematical definition

For atom/orbital index \(\mu=(a,l,\zeta,m)\), construct the Bloch-summed NAO
in the **same finite PW space** as the Kohn–Sham state:

\[
\Phi_{\mu G}(k)=\frac{4\pi}{\sqrt{\Omega}}(-i)^l
Y^{\mathrm{real}}_{lm}(\widehat{G+k})
e^{-i(G+k)\cdot R_a}
\int_0^\infty r^2 R_{l\zeta}(r)j_l(|G+k|r)\,dr.
\]

The existing `RadialProjection::RadialProjector` supplies the spherical Bessel
transform and real harmonics. All zeta functions and polarization channels in
each `.orb` file are retained; the DFT+U smoothing radius is not applied.
Each column is first normalized with its finite-PW norm. Write the normalized
column matrix as \(A\), and the normalized PW state coefficients as \(C\).

\[
S=A^\dagger A,\qquad B=A^\dagger C,\qquad
S=U\Lambda U^\dagger,
\]

\[
S_+^{-1/2}=U\,\mathrm{diag}(d_i)\,U^\dagger,\qquad
d_i=\begin{cases}\lambda_i^{-1/2}&\lambda_i>10^{-10}\lambda_{\max}\\0&\text{otherwise},\end{cases}
\]

\[
q=S_+^{-1/2}B,\qquad W_{\mu nk}=|q_{\mu nk}|^2.
\]

The final multiplication by \(U\) is essential: without it, the weights refer
to overlap eigenvectors rather than atom/l/zeta/m labels. For a full-rank
overlap, these are projections onto orthonormal Löwdin orbitals. When directions
are discarded, the symmetric pseudoinverse gives a redundant frame whose
weights still sum to the projector onto the retained subspace.

\[
D_{\mu s}(E)=\sum_{nk\in s}\widetilde w_k W_{\mu nk}
\frac{\exp[-(E-\epsilon_{nk})^2/(2\sigma^2)]}{\sqrt{2\pi}\sigma}.
\]

`kv.wk` supplies \(\widetilde w_k\), including ABACUS's spin degeneracy
convention. Do **not** multiply by the band occupation: empty states belong in
the DOS. Energies, grid spacing and `dos_sigma` are in eV; DOS is states/eV/cell.
The grid and Gaussian match the existing smeared total-DOS column.

For a normalized state,

\[
0\le\sum_\mu W_{\mu nk}=B_{nk}^\dagger S_+^{-1}B_{nk}\le1.
\]

The missing weight is reported as residual DOS. It is the complement of the
chosen atomic subspace, not a geometrically defined interstitial DOS. Neither
states nor their orbital weights are rescaled to force completeness. Occupied
spilling is weighted by the actual `wg` occupations, whereas all-band spilling
uses k weights and every computed band. Both are independent of the displayed
energy window.

## Relation to LCAO PDOS and DFT+U

The existing LCAO PDOS is a Mulliken-type partition. If
\(|\psi\rangle=\sum_\mu|\phi_\mu\rangle c_\mu\), its orbital weight is
\(\operatorname{Re}[c_\mu^*(Sc)_\mu]\). In PW calculations, the raw overlaps
\(B_\mu=\langle\phi_\mu|\psi\rangle\) are not expansion coefficients.
Simply replacing `c` by `B`, or summing `abs(B)^2`, mishandles nonorthogonality.
The PW least-squares coefficients would instead be \(c=S_+^{-1}B\).

For a fixed projector definition, an occupation matrix has the form
\(n_{\mu\nu}=\sum_{nk}\widetilde w_k f_{nk}q_{\mu nk}q_{\nu nk}^*\).
PDOS is the corresponding diagonal spectral resolution without `f` and with
energy delta functions. They can share overlap machinery, but their sums and
weighting are different.

The current PW+U projectors use selected radial functions and onsite smoothing.
This PDOS uses the complete, untruncated `.orb` basis and global Löwdin
orthogonalization. Therefore integrating this PDOS must not be equated to the
current DFT+U occupation-matrix trace. A future explicit “Hubbard projector DOS”
mode could preserve that exact projector definition and emit a separate label.

## Running and plotting

Add the following to a valid PW calculation:

```text
basis_type       pw
esolver_type     ksdft
out_dos          1
out_pdos         true
symmetry         -1
nspin            1
mem_saver        0
bndpar           1
orbital_dir      /absolute/path/to/orbitals/
dos_sigma        0.15
dos_edelta_ev    0.03
```

Include one `.orb` filename per species under `NUMERICAL_ORBITAL` in `STRU`.
For NSCF, also set `calculation nscf`, `scf_nmax 1` and `init_chg file`, and
provide the converged PW charge-density restart file through the usual restart
directory. With DFT+U, also provide its occupation restart as required by the
existing DFT+U workflow. The PDOS feature does not change restart handling.

The runnable [Si example](../../../examples/13_dos/pw_lowdin/README.md) includes
`plot_pdos.py`. It plots species/s/p/d contributions, sums radial zeta and m
channels, and verifies spectral sum rules. Atom and species filters are optional.

| Output in the configured DOS directory | Columns / contents |
| --- | --- |
| `pw_pdos_s1.txt`, and `pw_pdos_s2.txt` for nspin=2 | `energy_eV atom species l zeta m pdos` |
| `pw_pdos_totals1.txt`, optionally `pw_pdos_totals2.txt` | `energy_eV tdos projected_dos residual_dos` |
| `pw_pdos_projection.txt` | Orbital count, retained ranks, overlap eigenvalue extrema, maximum state projectability and two spilling diagnostics |

Atom and zeta indices are one-based. `m` labels real combinations in the order
`0,+1,-1,+2,-2,...`, not complex \(L_z\) eigenstates. For p orbitals the order
is z, x, y; for d it is z², xz, yz, x²−y², xy. Input and output use the global
Cartesian axes. Files retain individual radial-zeta channels and small values.
Both spin spectra are positive; plotting may mirror spin down.

## Implementation and validation boundaries

`module_proj/nao_pdos` owns orbital loading and Fourier coefficients;
`module_proj/lowdin_pdos` owns metric normalization and the pseudoinverse;
`module_dos/write_pdos_pw` owns spectral accumulation and output. The existing
PW output controller only requests a CPU wavefunction mirror and calls the
writer. The DFT+U projector singleton is never modified.

Each pool reduces the G-distributed overlap and projection matrices before
squaring. Only one rank in each pool accumulates spectra, followed by a world
sum. This also handles pools containing different numbers of processes.

Focused tests cover analytical nonorthogonal/complex/redundant/incomplete
projectors and INPUT constraints. The `pw_pdos_lowdin` Autotest compares the
full projected and residual spectra against a small reference. Actual runtime
checks additionally exercise SCF/NSCF, spin factors, MPI pool arrangements,
DFT+U coexistence and the unchanged energy when PDOS is disabled.

The following remain outside this prototype:

- Ultrasoft/PAW overlap metrics and augmentation. Such calculations are rejected.
- SOC/noncollinear spinors, band-group parallelism, and NSCF wavefunction memory
  saving. Unsupported input combinations are rejected.
- Point-group symmetrization of atom/m projectors. `symmetry -1` is required;
  the KPT must describe a full Brillouin-zone integration mesh, not a reduced
  point list or a band-structure path.
- Device-native postprocessing and large-system optimization. Projection runs
  on the double CPU mirror; GPU and single-precision runtime have not been validated. Dense overlap
  storage scales as \(M^2\), diagonalization as \(M^3\), and spectra as
  \(M N_E\) per spin. Orbital files and radial tables are read/built on each
  process in this first version.
- Automatic convergence of the PW cutoff, projector basis, empty bands, k mesh,
  DOS width or energy window. In particular, conduction-state spilling can be
  much larger than occupied-state spilling.
