# Si TB-mBJ fit regression

The case uses a `2 × 2 × 2` Γ-centered mesh and the existing `Si_dojo_6au_sz.orb` basis with the matched `Si.upf` and `Si.upf.tb09` from `tests/PP_ORB/tb09_si_fit`. Autotest checks SCF convergence, automatic `c`, band energies, and the exported `H(R)` and `S(R)` matrices.

To regenerate `dmrs1_nao.csr`, start from the repository root. Place `INPUT.pbe` (as `INPUT`), `STRU` and `KPT` in a scratch directory next to this case so the paths to `PP_ORB` still resolve. Run with Libxc 5.2.3, two MPI ranks and `OMP_NUM_THREADS=1`. The converged PBE calculation writes the density matrix in `OUT.PBE`.

Run this case and the grid-only TB09 regression with the usual CTest entry.

```bash
ctest --test-dir build -V -R '^tests_basic_nao_multik_tb09$'
```
