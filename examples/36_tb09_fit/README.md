# TB-mBJ fit examples for Si and GaAs with spin–orbit coupling

These examples reproduce the Si `fit` and GaAs SOC `fit` checks with GNU, MPI, OpenMP, and Libxc 5.2.3. Build ABACUS with LCAO and Libxc enabled. Both PBE and mBJ use the supplied `8 × 8 × 8` Γ-centered k-point mesh and 100 Ry cutoff.

## Input data

| Example | UPF and TB09 data | Numerical orbitals |
| --- | --- | --- |
| `Si` | [Scalar-relativistic PBE ONCVPSP 4.0.1 Si pair](../../tests/PP_ORB/tb09_si_fit) | [Si orbital](Si/orbitals) |
| `GaAs_SOC` | [Matched Ga and As spinor pairs](GaAs_SOC/pseudo) | [Ga and As orbitals](GaAs_SOC/orbitals) |

The Ga and As spinor UPFs combine scalar PBE ONCV data with the traceless ionic SOC term from matching fully relativistic ONCV data. The additional `fit` projectors have zero ionic D-matrix coupling. Keep each UPF and its corresponding `.upf.tb09` together. Run Si from a checkout so its inputs can access the shared regression data under `tests/PP_ORB`.

## Run PBE, then TB-mBJ

From the root of the repository, set `abacus` to an absolute path and choose `GaAs_SOC` or `Si`. The inputs use eight k-point pools and the commands here use eight MPI ranks.

```bash
abacus=/absolute/path/to/abacus
example=examples/36_tb09_fit/GaAs_SOC
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
(
  cd "$example/pbe" &&
  mpirun -np 8 "$abacus" >run.log &&
  grep -F '#SCF IS CONVERGED#' OUT.PBE/running_scf.log &&
  test -s OUT.PBE/dmrs1_nao.csr
) && (
  cd "$example/mbj_fit" &&
  mpirun -np 8 "$abacus" >run.log &&
  grep -F 'TB09 SCF converged.' OUT.TB09/running_scf.log
)
```

PBE writes `OUT.PBE/dmrs1_nao.csr`. The second input reads this density matrix from `../pbe/OUT.PBE` and adds the one-center correction using `tb09_augmentation fit`. The GaAs inputs enable spin–orbit coupling with `nspin 4` and `lspinorb 1` in both stages.

## Check the results

Look for `TB09 SCF converged.` in `mbj_fit/OUT.TB09/running_scf.log`. The final `DRHO`, `DKIN` and `DPROJ` in `mbj_fit/run.log` should each be below `1e-7`. The same output directory contains `hrs1_nao.csr` for the real-space Hamiltonian and `sr_nao.csr` for the overlap.

| Example | TB09 iterations | Automatic `c` | Matrix dimension |
| --- | ---: | ---: | ---: |
| Si `fit` | 19 | 1.13837758215 | 44 |
| GaAs SOC `fit` | 18 | 1.23119591665 | 290 |

For GaAs, the first row of band data in `band.txt` is Γ. The Γ₈ quartet comprises bands 15–18, and the Γ₇ doublet comprises bands 13–14. Run the following from the repository root to compute their valence splitting in meV.

```bash
awk '$1 == 1 && NF >= 20 {
  lower = ($15 + $16) / 2
  upper = ($17 + $18 + $19 + $20) / 4
  printf "%.6f meV\n", 1000 * (upper - lower)
  exit
}' examples/36_tb09_fit/GaAs_SOC/mbj_fit/OUT.TB09/band.txt
```

The observed splitting was `306.149063 meV`. The V4_pro benchmark gives the same value at this precision, and the VASP PAW reference gives `310.459 meV`.
