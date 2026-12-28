# CPU plane-wave performance experiment

This example compares a clean ABACUS baseline with an optimized executable on
three small silicon SCF inputs. It records every input, console log, running log,
energy, timer and executable SHA-256. These are local performance measurements;
they do not replace an external evaluator's workload or acceptance criteria.

## Build

Use the same compiler, numerical libraries and Release options for both builds.
The tested baseline is commit `0d35f6f` (full SHA from `git rev-parse 0d35f6f`).
Dependencies are CMake, Ninja, a C++11 compiler, MPI, FFTW3 with OpenMP,
BLAS/LAPACK, ScaLAPACK and LibXC. GoogleTest is needed for unit tests.

```bash
git worktree add --detach ../abacus-baseline 0d35f6f
cmake -S ../abacus-baseline -B ../abacus-baseline/build -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DENABLE_LCAO=OFF -DENABLE_ELPA=OFF \
  -DBUILD_TESTING=OFF
cmake --build ../abacus-baseline/build -j4 --target abacus_pw_para
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DENABLE_LCAO=OFF -DENABLE_ELPA=OFF -DBUILD_TESTING=ON
cmake --build build -j4 --target abacus_pw_para MODULE_PW_op_pw_veff \
  MODULE_PW_Hamilt_Kernels_UTs MODULE_PW_PW_Kernels_UTs \
  MODULE_PW_basis_pw_k_serial MODULE_PW_pw_test MODULE_PW_op_pw_meta
```

If libraries are in a non-system prefix, pass `-DCMAKE_PREFIX_PATH=<prefix>`
and the matching `-DLibxc_DIR=<prefix>/lib/cmake/Libxc` to both configure commands.
Do not mix LibXC headers and libraries from different installations.

## Measure

```bash
python3 examples/cpu_pw_bench/reproduce_abacus_bench.py \
  --baseline ../abacus-baseline/build/abacus_pw_para \
  --candidate build/abacus_pw_para --out ../bench-results \
  --omp 1 2 4 --reps 3
```

Linux `taskset`, `lscpu` and Python 3 are required. MPI launches one rank for
these measurements. Each configuration warms both executables once, then uses
three alternating paired measurements. OpenMP is pinned to distinct available
physical cores; `OPENBLAS_NUM_THREADS=1` avoids oversubscription. Reported speedup
is the median of paired baseline/candidate wall-time ratios. The ratio of the
two separate time medians can differ from that value.

A valid run must exit successfully, print `#SCF IS CONVERGED#`, record an energy
and the `Operator:veff_pw` timer, and satisfy the default energy tolerance of
`1e-8 eV` across all baseline/candidate repetitions. Failure returns nonzero;
invalid configurations do not report a speedup. To verify the convergence guard:

```bash
python3 examples/cpu_pw_bench/reproduce_abacus_bench.py \
  --baseline ../abacus-baseline/build/abacus_pw_para \
  --candidate build/abacus_pw_para --out ../unconverged-check \
  --cases Si8_gamma --omp 1 --reps 1 --scf-nmax 1
# Expected: exit 1, converged=False, speedup=None.
```

## Verify

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 \
  build/source/source_pw/module_pwdft/unittests/MODULE_PW_op_pw_veff
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 \
  build/source/source_pw/module_pwdft/kernels/test/MODULE_PW_Hamilt_Kernels_UTs
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 mpirun -np 2 \
  build/source/source_basis/module_pw/test/MODULE_PW_pw_test --gtest_brief=1
python3 tools/03_code_analysis/agent_governance_check.py --staged
```

The operator test compares one-thread and four-thread results for 4, 16 and 17
bands, both FFT orders and two k-points. Six cases cover the small-band fallback,
the band-parallel threshold and uneven band counts. Existing kernel tests cover
the noncollinear contraction and projector-origin behavior. GPU, KML, MKL and
Sunway builds are outside the local verification matrix.

## Inputs and scope

The silicon geometry and numerical settings are embedded, deterministic example
inputs. They use `tests/PP_ORB/Si.pz-vbc.UPF` from the pinned upstream tree; its
SHA-256 is recorded. This file identifies the Von Barth-Car author and PZ
functional but does not contain a separate license statement. The repository
root `LICENSE` is LGPL-3.0; no independent pseudopotential license is inferred.

The band-parallel path applies only to a CPU, one rank per pool, a non-gamma
scalar wavefunction and at least four bands per requested OpenMP thread. Each
thread owns FFTW-allocated scratch arrays. Smaller groups keep grid parallelism.
Y-direction FFT plans are created with one planner thread because their callers
already parallelize over x planes. Other plans retain the prior planner setting.
No INPUT parameter or public operator interface changes.
