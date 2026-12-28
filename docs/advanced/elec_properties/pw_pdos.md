# Experimental Direct PW PDOS

Kohn–Sham states remain in the plane-wave basis. Numerical atomic orbitals
(NAOs) are used only for postprocessing. Enable `out_pdos true` with `out_dos 1`.
This first version implements **Direct projection** only.

## Definition

For orbital index \(\mu=(a,l,\zeta,m)\), the existing
`RadialProjection::RadialProjector` transforms the radial function and real
spherical harmonic into the same finite PW basis as the KS state:

\[
\Phi_{G\mu}(k)=\frac{4\pi}{\sqrt{\Omega}}(-i)^l
Y^{\mathrm{real}}_{lm}(\widehat{G+k})e^{-i(G+k)\cdot R_a}
\int_0^\infty r^2R_{l\zeta}(r)j_l(|G+k|r)\,dr.
\]

Read all radial zeta functions and polarization channels from each `.orb` file.
No DFT+U onsite smoothing or interorbital orthogonalization is applied.
For normalized PW eigenvectors \(C_{Gn}(k)\), compute only

\[
B_{\mu n}(k)=\sum_G\Phi^*_{G\mu}(k)C_{Gn}(k),\qquad
N_\mu(k)=\sum_G|\Phi_{G\mu}(k)|^2,
\]

\[
\boxed{W^{\mathrm{Direct}}_{\mu n}(k)=|B_{\mu n}(k)|^2/N_\mu(k).}
\]

The denominator removes arbitrary radial normalization in the finite PW space.
No full overlap matrix, inverse, eigensolver or linear-dependence cutoff is
needed. Each orbital weight is nonnegative and at most one for a normalized
KS state, but **the sum over overlapping orbitals may exceed one**. Duplicate
orbitals each retain their full weight. Do not interpret the sum as an
orthogonal-subspace projectability or use it to compute spilling.

\[
D_{\mu s}(E)=\sum_{nk\in s}\widetilde w_k W^{\mathrm{Direct}}_{\mu n}(k)
\frac{e^{-(E-\epsilon_{nk})^2/(2\sigma^2)}}{\sqrt{2\pi}\sigma}.
\]

`kv.wk` supplies the k weights, including ABACUS's spin degeneracy convention.
No occupation factor is applied: empty states also belong in DOS. Energies,
`dos_sigma` and `dos_edelta_ev` are in eV; spectra are states/eV/cell. The energy
grid and Gaussian convention match the existing smeared TDOS.

## Running and plotting

Add to a valid PW KSDFT calculation:

```text
basis_type       pw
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

Include one `.orb` filename per species in `STRU`'s `NUMERICAL_ORBITAL` section.
Collinear `nspin 1/2` and single-point SCF/NSCF are supported. NSCF uses the
usual converged charge restart (`init_chg file`, `scf_nmax 1`); PDOS does not
change restart handling. The full Brillouin-zone integration mesh is required,
rather than a symmetry-reduced list or a band path.

The [Si example](../../../examples/13_dos/pw_direct/README.md) includes a plotting
script with atom/species selection. The [Fe example](../../../examples/13_dos/pw_direct/Fe2/README.md)
shows collinear PW DFT+U. Both spin spectra are positive; the plot may mirror
spin down.

| Output in the configured DOS directory | Columns |
| --- | --- |
| `pw_pdos_s1.txt`, and `pw_pdos_s2.txt` for nspin=2 | `energy_eV atom species l zeta m pdos` |
| `pw_pdos_totals1.txt`, optionally `pw_pdos_totals2.txt` | `energy_eV tdos direct_pdos_sum` |

Atom and zeta indices are one-based. Real-harmonic labels are
`0,+1,-1,+2,-2,...`: p orbitals are z,x,y; d orbitals are
z²,xz,yz,x²−y²,xy, in global Cartesian axes. Individual zeta channels and small
values are retained. Files are overwritten on each requested single-point run.
There is no residual DOS or spilling file: the Direct sum may exceed TDOS.

## Module ownership and parallelism

- `source_pw/module_proj/nao_pdos`: checked orbital loading, channel labels,
  spherical Bessel transforms and atomic phases.
- `source_pw/module_proj/direct_pdos`: PW overlaps, individual orbital norms,
  pool reductions, and normalized Direct weights.
- `source_io/module_dos/write_pdos_pw`: energy broadening and file output.
- `source_io/module_ctrl/ctrl_output_pw`: requests the CPU wavefunction mirror
  and calls the writer; it contains no projection arithmetic.

Pool reductions sum **complex amplitudes before taking their squared norms**.
Ranks with zero local G vectors participate. One rank per pool accumulates
spectra before the world reduction, so unequal pool sizes do not duplicate
weights. Projection storage is linear in the number of orbitals; spectrum
storage is \(M N_E\) per spin. There is no \(M\times M\) overlap allocation.

## Scope and relation to other projections

The existing LCAO PDOS uses a Mulliken-type definition. Direct PW PDOS retains
the original orbital shapes and does not distribute overlap populations.
Löwdin and Mulliken PW modes are future work, with distinct definitions.
Quantum ESPRESSO's default [`projwfc.x`](https://www.quantum-espresso.org/Doc/INPUT_PROJWFC.html)
uses orthogonalized atomic orbitals, so this Direct implementation is not an
implementation of QE's default weights.

The general PW-to-atomic-orbital framework is discussed by
[Sánchez-Portal, Artacho and Soler (1995)](https://doi.org/10.1016/0038-1098(95)00341-X)
and in their [extended analysis](https://arxiv.org/abs/cond-mat/9509053).
Their subspace projector includes the inverse overlap; it differs from the
individual rank-one projectors used here.

The existing DFT+U projector selects radial functions and applies onsite
smoothing. This PDOS uses all original `.orb` channels and does not modify the
DFT+U singleton or occupation matrices. Its occupied integral is therefore not
the existing Hubbard occupation trace.

Ultrasoft/PAW augmentation, SOC/noncollinear spinors, band parallelism, NSCF
wavefunction memory saving, and projector symmetrization are outside this
version; unsupported combinations are rejected. Projection uses the double CPU
mirror. GPU and single-precision runtime are not validated. Converge the PW
cutoff, orbital basis, empty bands, k mesh, energy window and broadening before
interpreting material spectra.
