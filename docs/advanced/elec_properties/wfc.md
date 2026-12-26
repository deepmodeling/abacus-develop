# Extracting Wave Functions

ABACUS is able to output electron wave functions in both PW and LCAO basis calculations. One can find the examples in [examples/11_wfc](https://github.com/deepmodeling/abacus-develop/tree/develop/examples/11_wfc).

## Wave Function in G-Space

For `basis_type=pw` and `esolver_type=ksdft`, [`out_wfc_pw`](https://abacus-rtd.readthedocs.io/en/latest/advanced/input_files/input-main.html#out-wfc-pw) controls the output of plane-wave Kohn-Sham coefficients:

* `0`: Do not write wave-function coefficients.
* `1`: Write text files with the `.txt` suffix.
* `2`: Write binary files with the `.dat` suffix.

The files are stored in `OUT.${suffix}/`. Their pattern is `wfk{k}[s{spin}][g{ionic_step}][e{electronic_step}]_pw.txt` for `out_wfc_pw=1` and `wfk{k}[s{spin}][g{ionic_step}][e{electronic_step}]_pw.dat` for `out_wfc_pw=2`. The `s*` label is omitted for `nspin=1`, is `s1` or `s2` for `nspin=2`, and is `s4` for `nspin=4`. All PW files include the `k*` label, including Gamma-only calculations.

For `esolver_type=sdft`, `out_wfc_pw` writes the orbitals once per selected ionic step, after the last electronic iteration, so no `e{electronic_step}` block is ever added and `out_freq_elec` has no effect. In MDFT (`nbands>0`) the deterministic KS orbitals keep the plain KSDFT name, `wfk{k}[s{spin}][g{ionic_step}]_pw.txt`, and are written only when `bndpar=1`; the stochastic orbitals orthogonalized against the KS subspace are `wfk{k}[s{spin}][b{band group}][g{ionic_step}]_sto_ortho_pw.txt`. In pure SDFT (`nbands=0`) the raw stochastic orbitals are `wfk{k}[s{spin}][b{band group}][g{ionic_step}]_sto_pw.txt`. Both stochastic sets write every orbital of the band group (reduce `nbands_sto` to dump fewer), while the MDFT KS file keeps every KS band. The `b*` label is present only for `bndpar>1` and counts from 1, while `g*` follows `out_freq_ion` and `out_app_flag` exactly like KSDFT; with `out_app_flag=2` the files are placed in the `PSI/` subdirectory.

With `out_freq_ion=0`, files are written only when the electronic calculation converges or reaches `scf_nmax`; no `g*` or `e*` index is added. During structural relaxation or molecular dynamics with `out_app_flag=1`, the first written step truncates the unindexed files and later ionic steps append one frame per step; with `out_app_flag=0` (the default) the unindexed files are overwritten at every write. With `out_freq_ion>0`, output is restricted to the ionic steps selected by `out_freq_ion`. For `out_app_flag=0` or `2`, output occurs at multiples of `out_freq_elec`, at convergence, or at `scf_nmax`; for `out_app_flag=1` only the last electronic iteration of each selected ionic step is written (`out_freq_elec` is ignored), so the appended file holds exactly one frame per step. Both `g*` and `e*` indices are then added only when `out_app_flag=2`; with `out_app_flag=0` the fixed files are truncated and overwritten at every write, and with `out_app_flag=1` they accumulate one frame per written step.

The [`init_wfc file binary`](../scf/initialization.md#wavefunction) path reads only unindexed binary `wf*_pw.dat` files from `read_file_dir`, starting from the first frame. Such directly reusable files are normally generated with `out_wfc_pw=2` and `out_freq_ion=0`; multi-frame files accumulated under `out_app_flag=1` are trajectories and only their first frame is visible to the reader. Text `wf*_pw.txt` files and files containing `g*` or `e*` indices are not matched automatically.

## LCAO Wave Function Coefficients

For `basis_type=lcao`, [`out_wfc_lcao`](https://abacus-rtd.readthedocs.io/en/latest/advanced/input_files/input-main.html#out-wfc-lcao) writes text (`1`, `.txt`) or binary (`2`, `.dat`) coefficients in `OUT.${suffix}/`. The k-point index `{k}` starts at 1 in each spin channel. A complex calculation at Gamma still uses `k1` when `gamma_only=0`.

| `nspin` | Multi-k (`gamma_only=0`) | Gamma-only (`gamma_only=1`) |
| --- | --- | --- |
| 1 | `wfk{k}_nao.{txt,dat}` | `wf_nao.{txt,dat}` |
| 2 | `wfk{k}s1_nao.{txt,dat}` or `wfk{k}s2_nao.{txt,dat}` | `wfs1_nao.{txt,dat}` or `wfs2_nao.{txt,dat}` |
| 4 | `wfk{k}s4_nao.{txt,dat}` | `wfs4_nao.{txt,dat}` |

For example, the first k point of a spin-polarized binary calculation uses `wfk1s1_nao.dat` and `wfk1s2_nao.dat`. With `out_app_flag=0`, each write replaces the previous coefficients. Mode `1` appends frames. Mode `2` writes separate files under `PSI/` and inserts `g{istep+1}` before `_nao`. The number after `g` is the 1-based ionic-step index, so `istep=2` gives `PSI/wfk1s2g3_nao.dat`.

For `get_wf` and `get_pchg`, set `read_file_dir` to the directory containing the unindexed files. The reader takes the first frame. Select `init_wfc file txt` or `init_wfc file binary` to match the SCF format. These calculations normally default to `symmetry 0`, while SCF normally defaults to `symmetry 1`. Explicitly match the SCF `symmetry` (including `-1` when used), `KPT`, k-point order, basis and spin settings. A Cartesian k-vector mismatch stops these calculations and real-time TDDFT restarts. For an initial guess it produces a warning.

### LCAO real-time propagation

CPU MPI calculations use per-band normalization by default. To orthonormalize
the occupied columns at each k point, set

```
td_orthonormal lowdin
td_occ_thr     1e-12
```

For propagated columns $C$ and the endpoint overlap $S$, the corrected
columns $Q$ minimize $\sum_i f_i \|Q_i-C_i\|_S^2$ subject to $Q^\dagger S Q=I$.
Here $f_i$ are the positive frozen occupations. Equal weights give symmetric
Löwdin orthonormalization. The matrix grid distributes the overlap products and orbital update.
For at most 256 occupied columns the grid root factors the Gram matrix.
Larger matrices use distributed eigendecomposition and, for unequal weights,
SVD. To avoid a broadcast issue observed with oneMKL 2022.1, a grid that
contains MPI world rank zero away from its origin also uses the grid root
for this factorization. Other grids remain independent.

Each k point keeps a compact history of its occupied columns in the existing
wavefunction allocation. Self-consistency iterations reuse the last accepted
state and build the density matrix directly from the compact trial. Leading
columns use the original storage. Noncontiguous columns are packed once and
scattered to the original band positions when the electronic step is saved.
Entries for excluded bands in `eig_occ` have zero energy placeholders.

Full wavefunction output (including restart snapshots), Eij and band-resolved
outputs such as `out_eband` and `out_mat_xc` require all bands to propagate
from the first step, even when output is infrequent. This also applies to
RPA exports and DeePKS bandgap labels. Excluded columns are then normalized
individually and need not be orthogonal to the occupied set. The log reports
which path was used. PW keeps its existing full-band orthonormalization methods.

LCAO RT saves a step at convergence or at the iteration limit. If
`scf_os_stop` detects oscillation before either condition, the run stops
without publishing a current or wavefunction for the unsaved step.

The initial diagonalization is unchanged. At entry to real-time propagation, automatic
occupation fractions at or below `td_occ_thr` are zeroed in the density and
energy weights. The log reports the discarded electron count. Zero keeps
all positive weights. Explicit `ocp_set` weights bypass this cutoff. Negative
weights are unsupported. Keep the same method, cutoff and occupation
settings on restart. Lowering the cutoff cannot recover weights already
zeroed in a saved wavefunction.

## Wave Function in Real Space

One can also choose to output real-space wave functions with the keyword [`out_wfc_norm`](https://abacus-rtd.readthedocs.io/en/latest/advanced/input_files/input-main.html#out-wfc-norm) or [`out_wfc_re_im`](https://abacus-rtd.readthedocs.io/en/latest/advanced/input_files/input-main.html#out-wfc-re-im).

Real-space wavefunctions follow `wfi{band}k{kpoint}[s{spin}][g{ionic_step}].cube` for the norm and `...[_re|_im].cube` for the real and imaginary parts, where `_re` is the real part and `_im` the imaginary part. The `s*` label is omitted for `nspin=1`, is the spin index for `nspin=2`, and labels the two spinor components (`s1`/`s2`) for `nspin=4`; `g*` appears only with `out_app_flag=2`.

Notice: When the [`basis_type`](https://abacus-rtd.readthedocs.io/en/latest/advanced/input_files/input-main.html#basis-type) is `lcao`, only `get_wf` [`calculation`](https://abacus-rtd.readthedocs.io/en/latest/advanced/input_files/input-main.html#calculation) is effective. An example is [examples/11_wfc/lcao_ienvelope_Si2](https://github.com/deepmodeling/abacus-develop/tree/develop/examples/11_wfc/lcao_ienvelope_Si2).
