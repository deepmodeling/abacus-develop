# Experimental Direct PW PDOS

Kohn–Sham states remain in the plane-wave basis. Numerical atomic orbitals
(NAOs) are used only for postprocessing. Enable `out_dos 3` (text) or `out_dos 4` (NumPy).
This first version implements **Direct projection** only.

## Definition

For orbital index $\mu=(a,l,\zeta,m)$, the existing
`RadialProjection::RadialProjector` transforms the radial function and real
spherical harmonic into the same finite PW basis as the KS state:

$$
\Phi_{G\mu}(k)=\frac{4\pi}{\sqrt{\Omega}}(-i)^l
Y^{\mathrm{real}}_{lm}(\widehat{G+k})e^{-i(G+k)\cdot R_a}
\int_0^\infty r^2R_{l\zeta}(r)j_l(|G+k|r)\,dr.
$$

Read all radial zeta functions and polarization channels from each `.orb` file.
No DFT+U onsite smoothing or interorbital orthogonalization is applied.
For normalized PW eigenvectors $C_{Gn}(k)$, compute only

$$
B_{\mu n}(k)=\sum_G\Phi^*_{G\mu}(k)C_{Gn}(k),\qquad
N_\mu(k)=\sum_G|\Phi_{G\mu}(k)|^2,
$$

$$
\boxed{W^{\mathrm{Direct}}_{\mu n}(k)=|B_{\mu n}(k)|^2/N_\mu(k).}
$$

The denominator removes arbitrary radial normalization in the finite PW space.
No full overlap matrix, inverse, eigensolver or linear-dependence cutoff is
needed. Each orbital weight is nonnegative and at most one for a normalized
KS state, but **the sum over overlapping orbitals may exceed one**. Duplicate
orbitals each retain their full weight. Do not interpret the sum as an
orthogonal-subspace projectability or use it to compute spilling.

$$
D_{\mu s}(E)=\sum_{nk\in s}\widetilde w_k W^{\mathrm{Direct}}_{\mu n}(k)
\frac{e^{-(E-\epsilon_{nk})^2/(2\sigma^2)}}{\sqrt{2\pi}\sigma}.
$$

`kv.wk` supplies the k weights, including ABACUS's spin degeneracy convention.
No occupation factor is applied: empty states also belong in DOS. Energies,
`dos_sigma` and `dos_edelta_ev` are in eV; spectra are states/eV/cell. The energy
grid and Gaussian convention match the existing smeared TDOS.

## Running and plotting

Add to a valid PW KSDFT calculation:

```text
basis_type       pw
out_dos          3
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

Runnable Autotest cases are in `tests/tests_pw_ksdft`:
[Si text](https://github.com/deepmodeling/abacus-develop/tree/develop/tests/tests_pw_ksdft/pw_pdos_direct),
[Si NumPy](https://github.com/deepmodeling/abacus-develop/tree/develop/tests/tests_pw_ksdft/pw_pdos_direct_npy),
and [Fe DFT+U](https://github.com/deepmodeling/abacus-develop/tree/develop/tests/tests_pw_ksdft/pw_pdos_direct_dftu).
Their relative pseudopotential/orbital paths assume the repository layout.
Copy `INPUT`, `STRU` and `KPT` into a working directory and set `pseudo_dir`
and `orbital_dir` to absolute paths to `tests/PP_ORB` when running elsewhere.
Use `OMP_NUM_THREADS=1`; the Fe DFT+U case requires an MPI build.

Plot either basis with the existing
[abacus_plot package](https://github.com/deepmodeling/abacus-develop/tree/develop/tools/02_postprocessing/plot-tools).
Install it from the repository root with
`python3 -m pip install ./tools/02_postprocessing/plot-tools`.
For the Si NumPy output, save `config.json` in the calculation directory:

```json
{
  "pdosfile": "OUT.autotest/pdos.npy",
  "pdosfig": "Si_pdos.png",
  "efermi": 0.0,
  "energy_range": [-10, 15],
  "species": {"Si": [0, 1, 2]}
}
```

Run `abacus-plot -d -p -f config.json`. Replace `efermi` with the Fermi energy
in eV from `running_scf.log`. For text output, set `pdosfile` to
`OUT.autotest/pdoss1.txt`; the spin-2 file is paired automatically.
For Fe use `"species": {"Fe": [0, 1, 2, 3]}` to include s/p/d/f.
Use `"atom_index": {"1": [2]}` instead of `species` to select atom 1's d shell.
Both spin spectra are positive in the files; the tool mirrors spin down.
The aggregate curve labelled "Sum of PDOS" is a projected sum, which may
exceed total DOS for Direct projection. Plot actual TDOS separately with
`abacus-plot -d` and `tdosfile` set to `OUT.autotest/dos.npy`.

| `out_dos` | Output in the configured DOS directory | Layout |
| --- | --- | --- |
| `3 [precision]` | `doss1.txt`, `pdoss1.txt` (also spin 2 for `nspin 2`) | Existing LCAO text formats |
| `4` | `dos.npy`, `pdos.npy` | Existing LCAO structured NumPy arrays, both spins together |

Both bases use the same [DOS/PDOS formats](dos.md), precision, energy limits,
Gaussian width and output directory (`DOS/` for `out_app_flag 2`). Text PDOS
columns are `energy(eV) atom species s p(3) d(5) ...`. Channels are ordered by
`l` and real-harmonic column, with **zeta functions summed**, just as in LCAO.
Each atom uses the channels present in its orbital file. Real-harmonic labels
are `0,+1,-1,+2,-2,...`: p orbitals are z,x,y; d orbitals are
z²,xz,yz,x²−y²,xy, in global Cartesian axes. Values with absolute magnitude
below `1e-6` are zeroed **after** zeta summation, preserving LCAO behavior.
NumPy preserves binary64 values above this shared threshold.

Single-point runs overwrite the requested outputs. The common text writer
retains LCAO's append and `g{N}` naming rules; PW Direct currently accepts only
SCF/NSCF, so it does not add support for ionic trajectories. There are no
separate `pw_pdos_*` files, residual DOS or spilling output. Direct weights
from overlapping orbitals can sum above total DOS.

Modes `0/1/2` retain their existing behavior: `0` disables DOS, `1` writes
text and `2` writes NumPy. LCAO includes Mulliken PDOS in modes `1/2`, while
PW writes total DOS only. Modes `3/4` enable PW Direct PDOS and are rejected
for LCAO. Mode `3` no longer denotes the removed Fermi-surface output.
PW Mulliken remains an internal extension point without a public INPUT mode;
PW Mulliken and LCAO Direct are not implemented in this version.

## Module ownership and parallelism

- `source_base/module_out/orb_io`: shared checked `.orb` reader for PW NAO
  initialization, DFT+U and PDOS. The root parses the complete file and
  broadcasts either an error or validated original radial data.
- `source_pw/module_proj/nao_pdos`: common-reader adaptation, channel labels,
  spherical Bessel transforms and atomic phases.
- `source_pw/module_proj/direct_pdos`: PW overlaps, individual orbital norms,
  pool reductions, and normalized Direct weights.
- `source_io/module_dos/write_pdos_pw`: PW orchestration, spectrum accumulation
  and adaptation of NAO labels to the common `PdosAtom` layout.
- `source_io/module_dos/cal_pdos`: Gaussian kernel shared by PW and both LCAO
  (Gamma and multi-k) implementations. LCAO's Mulliken weights are unchanged.
- `source_io/module_dos/write_dos`: common total-DOS calculation and text/NumPy
  dispatch; `write_dos_pw` and `write_dos_lcao` retain basis-specific setup.
- `source_io/module_dos/write_pdos_text`: common text/NumPy PDOS writers;
  LCAO keeps its original UnitCell entry points as thin adapters.
- `source_io/module_ctrl/ctrl_output_pw`: requests the CPU wavefunction mirror
  and calls the writer; it contains no projection arithmetic.

Pool reductions sum **complex amplitudes before taking their squared norms**.
Ranks with zero local G vectors participate. One rank per pool accumulates
spectra before the world reduction, so unequal pool sizes do not duplicate
weights. Projection storage is linear in the number of orbitals; spectrum
storage is $M N_E$ per spin. There is no $M\times M$ overlap allocation.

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
