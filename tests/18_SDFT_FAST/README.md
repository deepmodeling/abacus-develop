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

PR 8383 extracts window/dimension helpers and adds warnings for coarse energy
grids and visible negative DOS. A requested energy outside the Hamiltonian
interval is valid for a broadened DOS: Gaussian tails must not be clipped, and
narrowing the grid does not reduce the required Chebyshev order. The helpers do
not change the spectral interval or use global variables.

## Review regression additions

CPU builds register seven calculation cases and one DOS input check. The latter
checks four invalid zero values, an oversized method-2 order (`dos_nche=100000`),
and one valid boundary input. The method-2 DOS matrix uses BLAS integer
dimensions, so `dos_nche` must not exceed 46340 in method 2. This is checked
before allocation; method 1 does not inherit the square-matrix restriction.
The positive `dos_sigma`, `dos_edelta_ev`, `npart_sto`, and `dos_nche >= 1`
requirements still apply.

The DOS output window is independent of the polynomial spectral interval.
Explicit endpoints are preserved; automatic endpoints include scale padding and
three Gaussian widths. Last-term DOS errors are reported in eV^-1, without
claiming that the last term bounds the total truncation error.

`conductivity/` is a manual 348 eV sKG smoke fixture for the shared interval-check
call chain. Copy it to scratch alongside `pseudo/` and run ABACUS with one MPI
rank. Its coarse frequency/time settings keep runtime short; they are not
conductivity accuracy references. Check that `OUT.autotest/Onsager.txt` contains
five finite rows. `MODULE_PW_Sto_Tool_UTs` also tests a missed orthogonal direction
in `check_che_op`, with positive and shifted spectra.

The scalar references and `reference.json` derive from prior full-Hamiltonian
certification, including every SCF step and the final DOS potential. Normal
DOS relative L1 error must stay below 5e-4. The intentionally low-order case
must retain its warning and expected error; references were not rewritten to
match this implementation. GPU cases exercise SCF/intervals only. Two MPI
ranks on a single GPU establish shared-device coverage, not multiple devices.

The method-1 two-rank fixture also uses `out_app_flag=2`: the helper checks
`OUT.autotest/DOS/dos_sdftg1.txt` against the same dense-H DOS reference.
Other CPU fixtures retain the fixed-name output layout.
