# Small SDFT wavefunction output regressions

Run `ctest --test-dir build -L SDFT_WFC --output-on-failure -j 1`.
CPU and GPU builds each register text/binary output at one and two MPI ranks.
The one-atom fixtures have 12 KS bands and one stochastic orbital; two band
groups therefore exercise both a one-row group and an empty group. Output is
scheduled after SCF in the first ionic step. Up to four KS/raw/filtered rows and
two orthogonal stochastic rows are written, limited by the available rows.
The shared PW writer is used on CPU and GPU. The ordinary KSDFT cadence and
append controls do not change this SDFT schedule.

The checker independently parses text blocks and binary Fortran records,
checks coefficient counts and finiteness, and verifies the unit magnitude of
raw random coefficients. A separate CPU two-rank case forces a text-file open
failure and requires an explicit error and termination within the timeout.
These file-layout and failure/liveness checks cannot be expressed by Autotest's
scalar `result.ref`, which is why this suite uses a dedicated Python driver.
It forwards the configured MPI launcher flags and runs immutable fixtures in
temporary scratch space with OMP_NUM_THREADS=1.

On a single GPU, two MPI ranks share the device; this does not establish
multi-device coverage. No physical accuracy reference is inferred from these
short SCF output checks.
