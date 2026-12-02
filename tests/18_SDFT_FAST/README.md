# Fast interval / DOS regression suite

Run `ctest --test-dir build -L SDFT_FAST --output-on-failure -j 1`.
CPU builds cover one-atom carbon at 9, 348 and 1400 eV, including densities
above 100 g/cc, methods 1/2, 2/4 MPI ranks, k pools, stochastic band groups,
empty groups and intentionally insufficient DOS order. GPU builds select
the two SCF GPU cases (DOS remains CPU-only).

Autotest supplies scalar energy/charge references. The validation helper also
checks the DOS curve, units and diagnostic headers, which scalar references
cannot express. Invalid INPUT fixtures test expected failures before allocation.
Use OMP_NUM_THREADS=1; launch flags and process counts are forwarded by CTest.
The Ne/TS total-error estimator studies are kept outside this PR.

The spectral estimator and DOS calculation receive logging/output dependencies
explicitly. The application Driver is the legacy-global adaptation boundary;
no exception is requested for the global dependency budget.
