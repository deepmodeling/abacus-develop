# Direct, Mulliken and Löwdin PDOS for PW and LCAO

PW and LCAO use the same method definitions, Gaussian broadening, orbital
labels and native output formats. Select the method and format with `out_dos`:

| `out_dos` | PW | LCAO |
| --- | --- | --- |
| `0` | No output | No output |
| `1 [precision]` | Text TDOS | Text TDOS + Mulliken PDOS (legacy default) |
| `2` | NumPy TDOS | NumPy TDOS + Mulliken PDOS (legacy default) |
| `3 [precision]` / `4` | Direct PDOS + TDOS, text / NumPy | Same |
| `5 [precision]` / `6` | Mulliken PDOS + TDOS, text / NumPy | Same |
| `7 [precision]` / `8` | Löwdin PDOS + TDOS, text / NumPy | Same |

Modes 3–8 require single-point KSDFT SCF/NSCF. Modes 0–2 retain their existing
behavior, including LCAO Mulliken trajectory text output. No `pdos_method`
INPUT parameter is used. Mode 3 no longer denotes the removed Fermi-surface
output. All methods include empty states without occupation weighting.

## Definitions and the QE convention

Let $F(k)$ contain the original atomic orbitals as columns, and define
$S=F^\dagger F$ and $B=F^\dagger\Psi$. For PW, NAOs are transformed into the
same finite PW space as the KS states. For LCAO, the existing overlap matrix
and eigenvectors $C$ give $B=SC$.

$$
W^{\mathrm D}_{\mu n}=\frac{|B_{\mu n}|^2}{S_{\mu\mu}},\qquad
W^{\mathrm M}_{\mu n}=\operatorname{Re}[(S^{-1}B)^*_{\mu n}B_{\mu n}],\qquad
W^{\mathrm L}_{\mu n}=|(S^{-1/2}B)_{\mu n}|^2.
$$

For LCAO the last two expressions are evaluated as
$W^{\mathrm M}=\operatorname{Re}[C^*\circ SC]$ and
$W^{\mathrm L}=|S^{1/2}C|^2$. This avoids solving for coefficients already
available in the LCAO basis. The original distributed Mulliken matrix-vector
calculation is retained and shared with Direct and Löwdin.

- Direct retains each original orbital and normalizes its individual overlap.
  It is nonnegative; overlapping orbitals can double count. No full PW overlap
  matrix or diagonalization is needed, and duplicate orbitals are allowed.
- Mulliken partitions overlap populations between original orbitals and their
  duals. Negative orbital contributions are valid and are preserved in output.
- Löwdin uses the symmetrically orthogonalized orbitals $\bar F=FS^{-1/2}$.
  It is nonnegative but changes the original orbital shapes. No additional
  diagonal normalization of $S$ is performed before symmetric orthogonalization.

Mulliken and Löwdin obey
$\sum_\mu W_{\mu n}=B_n^\dagger S^{-1}B_n$, the weight of the state in the
analyzed orbital subspace. It need not be one for PW. For normalized LCAO
states spanning that basis, it is one. There is no renormalization to TDOS.

The Löwdin definition follows Quantum ESPRESSO's
[`projwfc.x` documentation](https://www.quantum-espresso.org/Doc/INPUT_PROJWFC.html)
and the overlap diagonalization and inverse-square-root construction in
[`projwave`, QE 7.5](https://github.com/QEF/q-e/blob/qe-7.5/PP/src/projwfc.f90#L905-L1015).
Both diagonalize the orbital Gram matrix and apply symmetric orthogonalization.
This implementation uses ABACUS `.orb` functions, not QE's pseudopotential
atomic functions. It implements the norm-conserving overlap metric, without
QE's ultrasoft/PAW augmentation or symmetry averaging; matching the formula
alone does not imply matching numerical spectra across codes.

The matrix power is evaluated as $U\Lambda^pU^\dagger$. A nonpositive or
numerically dependent metric is rejected if
$\lambda_{\min}\le64\epsilon_{\mathrm{machine}}M\lambda_{\max}$, where $M$ is
its dimension. Unlike an implicit pseudoinverse, this does not silently remove
orbitals. Reduce the orbital set or increase the PW cutoff when this occurs.
Converge nearly dependent orbital sets with care; Direct has no such cutoff.

The PW-to-atomic-orbital analysis and dual-basis subspace projector are discussed
by [Sánchez-Portal, Artacho and Soler (1995)](https://doi.org/10.1016/0038-1098(95)00341-X)
and their [extended analysis](https://arxiv.org/abs/cond-mat/9509053).

## PW orbitals and spectra

For $\mu=(a,l,\zeta,m)$ the existing `RadialProjection::RadialProjector`
constructs

$$
\Phi_{G\mu}(k)=\frac{4\pi}{\sqrt{\Omega}}(-i)^l
Y^{\mathrm{real}}_{lm}(\widehat{G+k})e^{-i(G+k)\cdot R_a}
\int_0^\infty r^2R_{l\zeta}(r)j_l(|G+k|r)\,dr.
$$

All radial zeta functions and polarization channels in `.orb` are retained.
DFT+U's orbital selection and onsite smoothing are not applied; its singleton,
occupation matrices and SCF are not changed. An occupied PDOS integral is
therefore not the existing Hubbard occupation trace.

For every method, the shared Gaussian spectrum is

$$
D_{\mu s}(E)=\sum_{nk\in s}\widetilde w_kW_{\mu n}(k)
\frac{e^{-(E-\epsilon_{nk})^2/(2\sigma^2)}}{\sqrt{2\pi}\sigma}.
$$

`kv.wk` includes ABACUS's spin degeneracy convention. Energies, `dos_sigma`
and `dos_edelta_ev` are in eV; spectra are states/eV/cell. The Gaussian and
energy grid follow the existing smeared TDOS.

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
The same commands read Mulliken and Löwdin outputs. For Fe use `"species": {"Fe": [0, 1, 2, 3]}` to include s/p/d/f.
Use `"atom_index": {"1": [2]}` instead of `species` to select atom 1's d shell.
Both spin spectra are positive in the files; the tool mirrors spin down.
The aggregate curve labelled "Sum of PDOS" is a projected sum, which may
exceed total DOS for Direct projection. Plot actual TDOS separately with
`abacus-plot -d` and `tdosfile` set to `OUT.autotest/dos.npy`.

| `out_dos` | Output in the configured DOS directory | Layout |
| --- | --- | --- |
| `3 [precision]` | `doss1.txt`, `pdoss1.txt` (also spin 2 for `nspin 2`) | Existing LCAO text formats |
| `4` | `dos.npy`, `pdos.npy` | Existing LCAO structured NumPy arrays, both spins together |

All methods and both bases use the same [DOS/PDOS formats](dos.md), precision, energy limits,
Gaussian width and output directory (`DOS/` for `out_app_flag 2`). Text PDOS
columns are `energy(eV) atom species s p(3) d(5) ...`. Channels are ordered by
`l` and real-harmonic column, with **zeta functions summed**, just as in LCAO.
Each atom uses the channels present in its orbital file. Real-harmonic labels
are `0,+1,-1,+2,-2,...`: p orbitals are z,x,y; d orbitals are
z²,xz,yz,x²−y²,xy, in global Cartesian axes. Values with absolute magnitude
below `1e-6` are zeroed **after** zeta summation, preserving LCAO behavior.
NumPy preserves binary64 values above this shared threshold.

Single-point runs overwrite the requested outputs. The common text writer
retains LCAO's append and `g{N}` naming rules; explicit projection modes 3–8 currently accept only
SCF/NSCF, so it does not add support for ionic trajectories. There are no
separate `pw_pdos_*` files, residual DOS or spilling output. Direct weights
from overlapping orbitals can sum above total DOS.

## Shared implementation and tests

```text
source_base/module_math/orbital_projection
  Hermitian matrix powers and the three scalar weight definitions
source_pw/module_proj/
  nao_pdos                  original NAOs, radial transforms and labels
  project_pdos              PW B and S, pool reductions, shared weights
source_io/module_dos/
  project_pdos_lcao          distributed Gamma/multi-k overlaps, shared weights
  cal_pdos_lcao              one Gamma/multi-k/spinor spectrum accumulator
  cal_pdos                  shared Gaussian
  write_dos                 centralized method/format selection and TDOS
  write_pdos_pw             PW orchestration and labels
  write_dos_lcao            LCAO orchestration
  write_pdos_text           shared native text and NumPy writers
source_base/module_out/orb_io
  checked reader shared by PDOS, PW initialization and DFT+U
```

The common `dos_energy_grid` utility checks finite energy limits, a finite
positive interval, representable node/bin boundaries and integer/array extents
before conversion or allocation. A failed TDOS calculation (including text
file I/O failure) stops the output workflow before PDOS. PW prepares the
energy range once and passes the validated `DosEnergyGrid` from TDOS to PDOS;
the eigenvalue scan, global extrema reductions and range log are not repeated.
The existing node-count formula and histogram/Gaussian arithmetic are retained.

PW projection computes and reduces individual orbital norms only for Direct.
Direct reads its original overlap buffer; Mulliken and Löwdin allocate the
transformed-amplitude buffer without copying overlaps that GEMM will replace.
Weight traversal follows column-major storage, with bands outside orbitals.

PW reduces complex $B$ and $S$ inside each k pool before any nonlinear
transformation. Direct reduces only $B$ and diagonal norms. Empty local G
partitions participate; one rank per pool accumulates spectra before world
reduction, including uneven pool sizes. PW Mulliken and Löwdin require
$O(M^2)$ replicated overlap/transform memory and $O(M^3)$ diagonalization per k.

LCAO Mulliken and Direct retain block-cyclic matrices and wavefunctions.
Only Löwdin assembles a dense $S$ within the matrix communicator, evaluates
$S^{1/2}$ on each rank, then maps the transform back into the original
block-cyclic distribution. The multiplication with $C$ stays distributed.
This first Löwdin implementation is intended for moderate orbital counts;
distributed diagonalization can replace this matrix-power adapter later.
Gamma-only collinear, general multi-k, and existing LCAO spinor output share
the accumulator and writers. The original LCAO modes retain signed Mulliken
weights, zeta/spinor sums, append behavior and geometry suffixes.

Autotest cases cover PW Direct text/NumPy, PW Mulliken
([spin-2 NumPy](https://github.com/deepmodeling/abacus-develop/tree/develop/tests/tests_pw_ksdft/pw_pdos_mulliken)),
PW Löwdin
([text](https://github.com/deepmodeling/abacus-develop/tree/develop/tests/tests_pw_ksdft/pw_pdos_lowdin)),
and LCAO
[Direct text](https://github.com/deepmodeling/abacus-develop/tree/develop/tests/tests_basic_nao_multik/scf_pdos_direct)
and [Löwdin NumPy](https://github.com/deepmodeling/abacus-develop/tree/develop/tests/tests_basic_nao_multik/scf_pdos_lowdin).
Full text references check every orbital and energy point; NumPy references
check schema, labels, finite values and one spectral peak for every channel.
LCAO new-method references are independently reconstructed from exported
$S(k)$ and $C(k)$ with NumPy. Unit tests cover analytic real/complex matrices,
negative Mulliken weights, sum rules, dependent orbitals, MPI G partitions,
block-cyclic ownership, INPUT selection and unchanged output formats.

PW scope remains norm-conserving collinear `nspin 1/2`, full complex G storage,
`bndpar 1`, `mem_saver 0` and `symmetry -1`. PW ultrasoft/PAW augmentation,
SOC/noncollinear spinors, band parallelism, and projector symmetrization are
outside this version and are rejected. Projection uses the double CPU mirror;
GPU and single-precision runtime are not validated. Converge the PW cutoff,
orbital basis, empty bands, k mesh, energy window and broadening before
interpreting material spectra.
