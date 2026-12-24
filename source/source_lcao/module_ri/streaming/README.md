# Streaming RI-RS

Real Gamma calculations use a single block-cyclic fit. One MPI process uses
local cuBLAS and cuSOLVER. Assign one GPU per world rank. With both
`ENABLE_CUBLASMP` and `ENABLE_CUSOLVERMP`, multiple processes use the ABACUS
Mp context on the world communicator. Otherwise, one BLACS tile places the
dense operands on rank zero for local cuBLAS and cuSOLVER. They must fit
on that GPU. Every rank still integrates its sample rows. GEMR2D gathers
the operands and returns the matching rows of the adjoints. The row-major BLACS grid
uses the closest factor pair with the smaller factor first. Prime process
counts give a single process row.

The quadrature owns one-dimensional sample slabs. The fit and the direct and
translated reciprocal projections share the same two-dimensional tile
ownership. Local storage includes a valid leading dimension for ranks with
zero local rows or columns. These ranks still enter redistribution, reductions
and, with Mp, distributed solves. A single global axis must fit the LP64 ScaLAPACK
descriptor. Element counts and offsets use 64-bit addressing. The sample
redistribution bounds the global area of each transfer and restarts column
ownership at the correct process column. CUDA 11.0 uses the generic
cuSOLVER calls with byte-sized workspaces. CUDA 11.1 and newer use the X
interfaces. Older toolkits must return a representable workspace length
from the typed solver query.

Build `rirs_quadrature` with the executable and set `RIRS_LIB` to its
`fine.so`. The `fine_batch_v2` entry point takes explicit reverse and ionic
flags. Rebuild the module when upgrading the executable. No fit-selection
environment setting is needed. The general-k path retains its complex
transfer-space metric and shares the local dense solver.

With `BUILD_TESTING=ON`, `rirs_matrix_extent` and `rirs_process_grid` test
large counts and grid ownership without device allocations. The
`rirs_fit_check` executable checks metric whitening, triangular solves,
redistribution, fit adjoints and reciprocal projections. CTest uses one
process. On an allocated GPU node, set `OMP_NUM_THREADS=1`, export
`RIRS_LIB` and launch the same executable with the site's MPI launcher
to test rectangular grids and empty tiles. A one-process Mp-enabled build
also exercises the 1x1 Mp backend.
