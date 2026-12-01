# DFPT numerical validation

Run the Gamma Autotest cases with one MPI process and one OpenMP thread. From
`tests/01_PW`, for example:

```bash
dfpt_exe="$(realpath ../../build-gcc13/abacus_basic_para)"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 bash ../integrate/Autotest.sh \
  -a "$dfpt_exe" -n 0 -o 1 -r '^dfpt_si_g(_symm|_aniso(_full)?)?$'
```

`dfpt_si_g_aniso` and `dfpt_si_g_aniso_full` use identical inputs except for
`symmetry`. Their orthorhombically strained cell has three distinct optical
frequencies, so a cubic triplet cannot conceal direction-dependent errors.
They use Davidson with `scf_thr=1e-16`, `pw_diag_thr=1e-14`, and a 16³ FFT
grid compatible with quarter-cell translations. These are small regression
calculations, not converged material predictions.

Compare their raw complex force constants independently of their frequencies:

```bash
python3 ../integrate/validation_tools/compare_dfpt_dyn.py \
  dfpt_si_g_aniso/OUT.autotest/dyn.q0 \
  dfpt_si_g_aniso_full/OUT.autotest/dyn.q0 \
  --left-log dfpt_si_g_aniso/log.txt \
  --right-log dfpt_si_g_aniso_full/log.txt --atol 2e-7 --rtol 1e-7
```

The tolerances were chosen before running the pair. The maximum difference
decreased from 3.20e-7 to 9.50e-10 Ry/bohr² when tightening the ground state.
The audit checks every complex element against `atol + rtol * abs(reference)`.
It reports the maximum difference and relative Frobenius norm; it rejects
incomplete/duplicate/nonfinite blocks, different cells or physical Cartesian
q vectors, changed atom order, and logs reporting nonconvergence. Appended
dielectric/Born tensors are not consumed as matrix entries. This parser accepts
the explicit-cell ABACUS dyn format; it does not align arbitrary QE conventions.

`MODULE_DFPT_rho_serial` and `MODULE_DFPT_phon_serial` additionally apply a
complex unitary mixing to two equally occupied bands and their response legs.
The density and bilinear electronic matrix must be invariant. This exercises
occupied-subspace gauge freedom without averaging states at different k points.

The existing Gamma activation requires `nrotk > 1`. P1/time-reversal-only
Gamma response remains outside the validated reduced path: a separate P1 BN
comparison exposes an imaginary bilinear contribution that needs TR completion.
Use the explicit full mesh as its reference; this validation change does not
modify the production solver.

The parser's cheap regression tests are available as CTest `dfpt_matrix_audit`
or with `python3 -m unittest discover -s tests/integrate/validation_tools
-p test_compare_dfpt_dyn.py` from the repository root.
