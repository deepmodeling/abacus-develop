# Si TB-mBJ fit regression

The case uses a `2 × 2 × 2` Γ-centered mesh and the existing `Si_dojo_6au_sz.orb` basis with the matched `Si.upf` and `Si.upf.tb09` from `tests/PP_ORB/tb09_si_fit`. Autotest checks SCF convergence, automatic `c`, band energies, and the exported `H(R)` and `S(R)` matrices.

The two-atom diamond cell uses symmetric fcc primitive vectors and a lattice parameter 15% larger than the original Si benchmark to reduce the number of nonzero real-space matrix elements. Use the full Si example for physical comparisons. Both stages use ScaLAPACK so the same inputs work with two or four MPI ranks. The regression uses one set of references for both layouts.

To regenerate `dmrs1_nao.csr`, start from the repository root. Place `INPUT.pbe` (as `INPUT`), `STRU` and `KPT` in a scratch directory next to this case so the paths to `PP_ORB` still resolve. Run with Libxc 5.2.3, two MPI ranks and `OMP_NUM_THREADS=1`. The converged PBE calculation writes the density matrix in `OUT.PBE`.

Both cases are listed in `CASES_CPU.txt`. Build with Libxc, LCAO and MPI. To run just these cases from the repository root with a local build, use

```bash
exe="$PWD/build/abacus_basic_para"
cd tests/tests_basic_nao_multik
for np in 2 4; do
  bash ../integrate/Autotest.sh -a "$exe" -n "$np" -o 1 -r '^scf_tb09_' || exit 1
done
```
