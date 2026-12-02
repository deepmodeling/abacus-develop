# Small SDFT wavefunction-output regressions

Run `ctest --test-dir build -L SDFT_WFC --output-on-failure`.

Each case uses one carbon atom, 12 KS bands and one stochastic band, with
text/binary output and one/two MPI ranks. Two ranks use two stochastic band
groups, one empty. CPU and GPU builds select their own four cases.

The validation driver checks record boundaries, header/coefficient counts,
finite coefficients and the known unit magnitude of the raw stochastic phases.
These file-format and collective-liveness checks cannot be represented by
Autotest's scalar result.ref; the driver uses dedicated immutable fixtures,
temporary work directories, standard MPI launch flags and a bounded timeout.
