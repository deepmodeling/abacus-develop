# DeepH Interface

Converter from ABACUS real-space Hamiltonian/overlap output to the HDF5
data format used by [DeepH](https://docs.deeph-pack.com/deeph-dock/en/latest/key_concepts.html#file-types-and-their-purposes).

ABACUS and DeepH describe the same physical matrices (H(R), S(R) in an
atom-pair-resolved form) with different conventions. This directory bridges
the two: ABACUS writes compact text CSR files, and `csr2deeph.py` turns them
into DeepH's `hamiltonian.h5`, `overlap.h5` and `info.json`.

## Layout

```
DeepH_interface/
├── csr2deeph.py        # the converter (CSR -> DeepH HDF5)
├── README.md           # this file
├── example01/          # spin-unpolarized (nspin 1): diamond Si
├── example02/          # collinear magnetic (nspin 2): bcc Fe
├── example03/          # non-collinear without SOC (nspin 4): O dimer
└── example04/          # non-collinear with SOC (nspin 4): O dimer
```

## Workflow

```
ABACUS (out_hsr = 4)                       csr2deeph.py                DeepH
  OUT.autotest/hrs1_comp_nao.csr  ─┐
  OUT.autotest/sr_nao.csr         ─┼──►  parse + regroup  ──►  deeph/overlap.h5
  STRU / INPUT / *.orb            ─┘                          deeph/hamiltonian.h5
                                                              deeph/info.json
```

Step 1 (optional) - run ABACUS with `out_hsr = 4`. This writes H(R) and S(R)
only for atom pairs with non-zero orbital overlap, so both matrices share the
same sparse pattern, which DeepH requires.

Step 2 - convert:

```bash
python3 csr2deeph.py CASE_DIR [OUTPUT_DIR]
```

`CASE_DIR` must contain `STRU`, `INPUT` and the CSR files (either directly or
under an `OUT*` subdirectory). The atom -> orbital offset table is rebuilt
from `STRU` plus the numerical orbital files found via `orbital_dir` in
`INPUT`.

Output files (default `CASE_DIR/deeph/`):

| file | content |
|---|---|
| `overlap.h5`     | S(R) blocks |
| `hamiltonian.h5` | H(R) blocks |
| `info.json`      | atom/orbital counts, `spinful` flag, Fermi energy (eV) |

All HDF5 files share an identical `atom_pairs` array, as required by DeepH.
Matrix `entries` keep the unit ABACUS writes (Ry); the converter does not
rescale them. The Fermi level is stored in eV in `info.json` and converted to
Ha in the `info` group of `hamiltonian.h5`. Confirm the unit expected by your
DeepH build before training.

## Supported spin configurations

ABACUS selects the spin treatment with `nspin` and `lspinorb`:

| `nspin` | `lspinorb` | physical setup | H(R) structure | converter status |
|---|---|---|---|---|
| 1 | - | spin-unpolarized | real N x N | supported |
| 2 | - | collinear spin-polarized (magnetic) | real N x N, two spin files | supported (spin1/, spin2/) |
| 4 | 0 | non-collinear, no SOC | complex 2N x 2N (spin-diagonal only if z-collinear) | supported |
| 4 | 1 | non-collinear + SOC | complex 2N x 2N, spin off-diagonal | supported |

For `nspin = 2` (collinear), ABACUS writes one H(R) file per spin
(`hrs1_comp_nao.csr`, `hrs2_comp_nao.csr`) and a single spin-independent
`sr_nao.csr`. The converter follows DeepH "option A": each spin is written as
an independent dataset under `OUTPUT_DIR/spin1/` and `OUTPUT_DIR/spin2/`, each
with `spinful=false` and a `spin_channel` field in `info.json`. The overlap is
identical in both directories.

For `nspin = 4`, the ABACUS basis has dimension `2*N` with the spinor pair
`(up, down)` of each orbital adjacent. The converter reorders each atom-pair
block into DeepH's spinful layout

```
A_{i,j,R} = [[A_up-up,   A_up-down  ],
             [A_down-up, A_down-down]]
```

and writes it as a complex `(2*nw_i, 2*nw_j)` block. Because the overlap is
diagonal in spin space (`S = I_2 (x) S_0`), `overlap.h5` keeps scalar
`(nw_i, nw_j)` blocks, which halves its storage and is accepted by the DeepH
loader. `info.json` carries `"spinful": true`.

## Examples

The examples are designed to cover every spin configuration above.

| example | system | ABACUS switches | purpose | status |
|---|---|---|---|---|
| `example01` | diamond Si | `nspin 1` | spin-unpolarized baseline | available |
| `example02` | bcc Fe | `nspin 2` | collinear spin-polarized (magnetic) | available |
| `example03` | O dimer | `nspin 4`, `lspinorb 0` | non-collinear without SOC | available |
| `example04` | O dimer | `nspin 4`, `lspinorb 1` | non-collinear with SOC | available |

`example02` writes two independent spin channels under `deeph/spin1/` and
`deeph/spin2/` (DeepH option A); the two Hamiltonians differ while the overlap
is shared.

`example03` and `example04` share the same `STRU` and differ only by
`lspinorb` and the fully relativistic pseudopotential (`*_FR.upf`). The initial
moments point along z (z-collinear), so without SOC the spinor matrix is
spin-diagonal (`A_up-down = 0`) here; with transverse moments the off-diagonal
blocks are non-zero even without SOC. With SOC off-diagonal spin blocks appear
for any orientation. The off-diagonal blocks obey the Hermitian symmetry
`H_ij(R) = H_ji(-R)^dagger`; the up-down and down-up blocks of the same
(i, j, R) pair are not in general equal.

### Running an example

```bash
cd example03
bash workflow.sh                 # convert the provided CSR files
bash workflow.sh /path/to/abacus # run ABACUS first, then convert
```

Outputs are written to `example03/deeph/` (or `deeph/spin1/`, `deeph/spin2/`
for `example02`).

## Converter internals

- `parse_csr` reads the ABACUS text CSR format and accepts both real values
  and C++ complex `(re,im)` tokens, including tokens split across whitespace.
- `assemble_atom_pairs` iterates `(i_atom, j_atom, R)` in a deterministic
  order so the Hamiltonian and overlap files get identical `atom_pairs`.
- `write_h5` emits `atom_pairs`, `chunk_boundaries`, `chunk_shapes` and
  `entries` exactly as described in the DeepH documentation.

## Limitations

- DeepH's optional split-HKB storage (`"split_hkb": true`, used for
  non-magnetic SOC with fully relativistic norm-conserving pseudopotentials)
  is not implemented; only the conventional full Hamiltonian storage is
  written.
- Gamma-only folding: for `gamma_only` runs ABACUS sums the R-space
  contributions into `R = (0,0,0)`; the converter does not unfold them.
