# TB-mBJ fit examples for Si and GaAs with spin–orbit coupling

Run these fixed-geometry LCAO examples with Libxc enabled. Both stages use an 8 × 8 × 8 Γ-centered mesh and a 100 Ry cutoff. The numerical orbitals come from [tests/PP_ORB](../../tests/PP_ORB).

## Input data

Si runs directly from the checkout using `Si_gga_8au_100Ry_3s3p2d.orb` and the [ONCVPSP 4.0.1 Si data](../../tests/PP_ORB/tb09_si_fit) shared with the offline regression.

GaAs uses `Ga_gga_9au_60Ry_2s2p2d.orb` and `As_gga_8au_100Ry_2s2p1d.orb`. Its UPFs combine scalar PBE ONCV data with the traceless ionic SOC term from matching fully relativistic ONCV data. The auxiliary `fit` projectors have zero ionic D-matrix coupling. Each UPF requires its matching `.upf.tb09` companion.

For GaAs only, fetch the four files from the pinned benchmark revision. Run this once from the repository root in a fresh checkout. Check the hashes before starting PBE.

```bash
(
  set -e
  cd examples/36_tb09_fit/GaAs_SOC
  mkdir -p pseudo
  cd pseudo
  base=https://raw.githubusercontent.com/smz-hubsun/abacus-develop/a145f6c666c2b8f4c67730d5d26bf9519b25f291/examples/36_tb09_fit/GaAs_SOC/pseudo
  for file in As.upf As.upf.tb09 Ga.upf Ga.upf.tb09; do
    curl -fLsS --retry 3 --connect-timeout 15 --max-time 120 "$base/$file" -o "$file"
  done
  sha256sum -c ../SHA256SUMS
)
```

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
| Si `fit` | 18 | 1.13805933079 | 44 |
| GaAs SOC `fit` | 18 | 1.22745181131 | 62 |

For GaAs, the first row of band data in `band.txt` is Γ. The Γ₈ quartet comprises bands 15–18, and the Γ₇ doublet comprises bands 13–14. Run the following from the repository root to compute their valence splitting in meV.

```bash
awk '$1 == 1 && NF >= 20 {
  lower = ($15 + $16) / 2
  upper = ($17 + $18 + $19 + $20) / 4
  printf "%.6f meV\n", 1000 * (upper - lower)
  exit
}' examples/36_tb09_fit/GaAs_SOC/mbj_fit/OUT.TB09/band.txt
```

With GNU, eight MPI ranks and Libxc 5.2.3, the repository orbitals gave **323.526442 meV**. The [original benchmark inputs and larger orbitals](https://github.com/smz-hubsun/abacus-develop/tree/a145f6c666c2b8f4c67730d5d26bf9519b25f291/examples/36_tb09_fit) gave 306.149063 meV. The 17.377 meV shift illustrates the sensitivity to the basis. Regenerate the PBE density matrix whenever the orbitals change.
