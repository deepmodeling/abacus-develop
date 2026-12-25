# Streaming RI-RS

## Virtual bands after SCF

Set `RIRS_VIRTUAL_BANDS="10 16"` and `out_band 1 8` to print two virtual
spectra using one post-SCF RI-V projection on the larger window. Unset or
`0` disables the projection. Each upper boundary includes adjacent bands
within 10 meV if available. Supply enough unoccupied bands and check window
convergence. The last computed band cannot reveal a missing partner.
Only converged, separate-loop, closed-shell adaptive CUDA runs with a single
rank and a complete Gamma-centered mesh are supported. The Gamma split is
required for Bloch meshes. The calculation uses the original AO exchange
and the generalized eigenvectors, then diagonalizes only the empty block.
The SCF spectrum, density, wavefunctions, energy, forces and stress are kept.

An optional `RIRS_VIRTUAL_FIT="0.01 8 1 16"` adds two fits to that same
projection. Each pair specifies a nonnegative weight and a training window.
The training pairs augment the occupied products and their right-hand side.
The robust exchange subtracts the error norm from the RI-V Coulomb product.
Small training windows can give poor extrapolations for higher empty bands.
The implementation computes explicit pair integrals, so this diagnostic
costs more than direct RI-V projection alone.
For real Gamma exchange, `RIRS_VIRTUAL_ALPHA=10` rebuilds the local atomic
sampling grid for these fits without changing `RIRS_ALPHA` during SCF.

For real Gamma orbitals with a screened kernel, `RIRS_VIRTUAL_RESIDUAL="56 8 16"`
also prints `B+`. This samples the first 16 empty bands (including partners)
and occupied orbitals on a 56-cubed FFT grid. It adds the Coulomb norm of
the pair density left outside the auxiliary projection through 8 inverse
bohr. Test convergence in grid size, reciprocal cutoff, residual window
and projected virtual space separately. The grid must resolve the chosen
sphere. The cost includes a CPU FFT per selected pair and grid samples
of all AOs. In a large vacuum cell this can be much larger than the cost
of the original atom-centered projection.

The separate stdout records have these comma-delimited columns

    RIRS_VIRTUAL,method,eta,training,requested,used,k,band,SCF_eV,output_eV

`B` denotes RI-V and `A` the augmented fit. Both indices are one-based.
Use the occupied entries in the original `eig_occ.txt` for either spectrum.
`RIRS_VIRTUAL_BEGIN` and `RIRS_VIRTUAL_END` record total and exchange energies
in Ry with a monotonic start time and elapsed seconds, respectively.
`RIRS_VIRTUAL_COST` gives occupied, projected, AO, sample, auxiliary and k
counts followed by the additional seconds for all requested fits.
`RIRS_VIRTUAL_STATE` reports the maximum absolute changes of occupied
eigenvalues in Ry, occupation weights and all projected coefficients.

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
environment setting is needed. For multi-k calculations the library
also supplies cuSPARSE sampling and the `transfer_batch_v3` projection kernel.
The v2 entry point remains available for a single panel.

With `BUILD_TESTING=ON`, `rirs_matrix_extent` and `rirs_process_grid` test
large counts and grid ownership without device allocations. The
`rirs_fit_check` executable checks metric whitening, triangular solves,
redistribution, fit adjoints and reciprocal projections. CTest uses one
process. On an allocated GPU node, set `OMP_NUM_THREADS=1`, export
`RIRS_LIB` and launch the same executable with the site's MPI launcher
to test rectangular grids and empty tiles. A one-process Mp-enabled build
also exercises the 1x1 Mp backend.

## Bloch transfers

Use a complete, uniformly weighted rectangular mesh with collinear spin.
Time-reversal stars can replace pairs of k points if their weights count
each member exactly once. The real-space density can be real on a mesh
closed under time reversal. A mesh without that closure requires
`exx_real_number 0` and retains all transfers. A shifted origin requires
complex samples even when the physical density blocks are real.

Each group factors one q at a time. The real squared overlaps and real
auxiliary orbitals give conjugate transfer blocks. On a paired mesh, a
non-self-inverse q contributes twice the real part **after** application
of the inverse Fourier phase. Self-inverse transfers have real matrices
and unit multiplicity. A 3x3x3 mesh uses one real and thirteen complex
solves. A 2x2x2 mesh uses eight real solves.

Set `RIRS_Q_GROUP_SIZE` to `auto` (default), `all`, or a positive divisor of
the MPI rank count. Use one rank per GPU. The automatic choice uses the
minimum free device memory at setup, the maximum scalar width on the mesh,
the sample and auxiliary tile extents, resident XD and adjoints, the
quadrature cache, and a workspace reserve. It is an estimate. Vendor
workspaces and device memory held by other libraries can vary. Use a larger
group if the reported estimate is close to the available memory.

Representatives are assigned round-robin after symmetry reduction. Each
group uses an independent communicator. A single rank uses local cuBLAS
and cuSOLVER without a BLACS grid. Larger groups use two BLACS grids and
their own Mp context when available, otherwise the first rank owns the
dense fit. Idle groups contribute zero. Only group leaders contribute
the already reduced group energy to the global sum.

Each rank owns sample rows of XD and its response for every translation.
The orbital images are CSR matrices with real or complex values. One
owner per working group stores each spin-density block for recomputation of the analytic
derivatives. The Hamiltonian is reduced for an opposite pair of translations
at a time and stored in the local atom-pair distribution. For rectangular
repeating geometries, the short-range projection reuses auxiliary columns
at translated sites with their wrapping phase. Displaced columns and
partition weights keep their physical positions. Ionic derivatives use
explicit images so that separations enter the virial before folding.

The sample rows of G and B are redistributed to the block-cyclic grid.
Cholesky whitening uses V = L L^H and T = L^-H. The complex path uses
`CUDA_C_64F` throughout the dense fit. Both the metric and the regularized
Gram must be positive definite. A failed factorization stops the run.
Energy, sample adjoints and the shifted metric response are accumulated
before releasing each q block. The derivative pass recomputes the fits
from the last density, including the q=0 Coulomb strain correction.

Up to four transfers share a pass through the real-space
grid. The group chooses the batch size from the available memory after
contracting XD. `RIRS_Q_REUSE=0` selects one transfer per pass and preserves
the original point cache and bounded sample cache. A group with only one
transfer always uses a single pass. On translated sites the group shares AO
sampling and the density contraction. Periodic and displaced auxiliary
columns keep their individual image phases. The combined projection scratch
and ideal and displaced auxiliary tiles are limited to 1 GiB.
Changing geometry creates a fresh image grid and clears the caches. The
ion response copies cached samples before writing adjoints. Neither the
mesh phases nor the shifted Fourier complement are reused across q.

Each group leader prints `RIRS_Q` for each transfer. Phase times in seconds include
the final barrier of each phase. `solve` includes redistribution, whitening,
both solves and dense adjoints. `response` includes the metric derivative
on ionic passes. `total` excludes initial density contraction and final
Hamiltonian assembly. Shared times are divided by the number of transfers
in the batch. Sum within one group, then take the maximum over groups.
Use `RIRS_IO,exchange,0` and `RIRS_IO,force,0` for end-to-end times.
`RIRS_BATCH` counts quadrature blocks, previous cache hits and additional
q evaluations sharing each block on the leader. `RIRS_Q_PROFILE=1` separates
the normally fused AO and short-range auxiliary sampling and synchronizes
CUDA for phase timing. Use separate runs without profiling for speedups.

## Fine quadrature

Set `RIRS_QUAD` before starting ABACUS. The default is `256x3470:0:0`.
The first two fields specify radial shells and peak Lebedev order.
Mapping 0 uses the original cosine mesh, 1 the quadratic mesh. The last
number is the absolute quadrature-weight threshold. Without a partition
suffix the original 2.5 bohr difference switch uses three Becke iterations
at Gamma and two for Bloch samples.

Append at most one radial suffix (`:m4` or `:mk`) to mapping 0 and at most
one partition suffix (`:ssf`, `:becke2` or `:becke3`). The independent
`:pruned` suffix retains the existing bands in r/B for peaks 974 and 1202.
For example, `60x1202:0:1e-12:pruned:m4:ssf` requests all three changes.
For any normalized partition, append `:equal` to disable the Bragg shift
or `:half` to halve its clipped value. Both keep the full distance
denominator and its response. Radius lookup for radial scaling, angular
pruning or nonzero pair adjustment requires labels from H to Lr.

Use `:scale=1.25` with `:m4` or `:mk` to multiply the radial map's Bragg
length by 1.25. Use `:bands=0.8` with `:pruned` to multiply each angular
band boundary by 0.8. Both factors must be finite and positive. Each
defaults to 1 and leaves the partition radii unchanged.

Use `:tail` for screened RI-RS quadrature, for example
`60x974:0:1e-12:becke2:equal:tail`. Build each screened table from its
original auxiliary function out to at least R_aux + 4.4 / omega (bohr),
rounded up to the odd Simpson mesh. Over the final 0.4 / omega apply a
C3 taper to the value and the corresponding product rule to the slope.
The image lists and CUDA tables use this same support for Gamma and
general k. The auxiliary fit, global LRI cutoff and grid defaults are
unchanged. Do not combine this option with `:smooth`.

To check support convergence, `:tail=3.8` replaces 4.4 by 3.8 while
keeping the final taper width at 0.4 / omega. The factor must exceed
0.4. Shorter support reduces image counts but can truncate a physical
tail. Check forces and stresses against a longer table for the system
and basis in use before selecting a smaller extent.

## Range split

Set `RIRS_GAMMA` (in bohr⁻¹, strictly greater than omega) to split the
three-center Coulomb kernel into a short-range `erfc(gamma r)/r` real-space
table and a smooth long-range Fourier complement
`4 pi [exp(-G^2/(4 gamma^2)) - exp(-G^2/(4 omega^2))] / G^2`. The real-space
support uses `:tail` scaled by `1 / gamma` (default `4.4 / gamma`, or
`:tail=3.8` for `3.8 / gamma`), and cannot be combined with `:smooth`.
The reciprocal complement defaults to `Gmax = 10 * gamma` and can be
overridden with `RIRS_SPLIT_GMAX`. Periodic translation families and
displaced integration sites reuse folded primitive-cell Fourier panels for
both energies and analytic forces/stress.

For Bloch transfers the sum over real-space images selects only the
`G + q` waves in the primitive-cell volume. The long-range contribution
is added to the folded short-range panel before projecting orbital pairs.
The reverse pass differentiates the same panel before distributing its
adjoint to the short-range images. Only q = 0 uses a half sphere and the
zero-mode strain correction. For complex q, a second set of columns with
angles shifted by pi/2 supplies the sine samples and their derivatives.

For untruncated bare Coulomb exchange (PBE0 or HF, `omega = 0`), set
`RIRS_GAMMA > 0` with `exx_singularity_correction massidda`. The Born-von
Karman `G = 0` mode is evaluated by Poisson summation with its analytic
strain derivative, and `rirs_range_split` tests the screened interval,
Madelung zero mode, and strain derivatives.

Append `:smooth` to taper the screened auxiliary potential over the last
0.5 bohr of its radial table. A C3 switch multiplies both the value and
its Hermite slope, including the switch derivative. This removes a steep
drop to zero in the last interpolation interval when the potential tail
is finite. It changes the sampled exchange energy. The default preserves
the original tables. For example, use `60x974:0:1e-12:mk:becke2:smooth`.

For a rigid displacement of a rectangular supercell, append `:anchored`
to infer the half-cell grid origin from the first atom. Choose a repeating
site as the first atom. This affects only recognition of translational
families and their common origin. It preserves the Cartesian positions
and explicit off-site columns. The default assumes a zero origin.

## Radial rule

B is the Bragg radius in bohr from the existing PySCF table. These are
finite-interval variants with element-dependent scales. For shell j from
0 through n-1, use theta = pi (j + 1/2) / n, t = t_max sin²(theta/2),
with r(t_max) equal to the maximum orbital cutoff. The differential is
dr/dt times t_max sin(theta) pi/(2n). The volume element adds r² and the
Lebedev weights sum to 4 pi.

* [Treutler and Ahlrichs M4](https://doi.org/10.1063/1.469408) uses
  r = -B (2t)^0.6 log(1-t)/log(2).
* [Mura and Knowles](https://doi.org/10.1063/1.471749) uses
  r = -2.5 B log(1-t³).

## Periodic partitions

For image centres i,j separated by D, let mu = (r_i-r_j)/D and
a = clamp((B_j/B_i - B_i/B_j)/4, -0.5, 0.5). A larger i gets more
weight at the midpoint. Use nu = mu + a(1-mu²) in the [Becke
switch](https://doi.org/10.1063/1.454033) or the
[Stratmann-Scuseria-Frisch switch](https://doi.org/10.1016/0009-2614(96)00600-5)
of half-width 0.64. The latter also includes the Bragg correction here.

Every owner at the same Cartesian point must see the same competitors.
Let h_i be one up to 3/4 of the maximum orbital cutoff, tapering with
the SSF polynomial to zero at the cutoff. Form
P_i = h_i product_{j != i} (1 - h_j + h_j s_ij) and normalize by the
sum of P. This removes both the image and its effect on other products
smoothly as it leaves the sphere.

Direct, translated and Bloch samples use the same host-side partition.
The GPU contracts with these weights and returns their adjoints.
The response includes both tapers, normalization and
d mu = (dr_i - dr_j - mu dD)/D. Integration offsets stay Cartesian.
Image separations enter the strain derivative before atom indices are
folded. A periodic image of the same atom can contribute to stress even
when its force cancels. The weight threshold is a discrete filter, so
finite differences that cross the threshold can include a small jump.

## Linear-scaling O(N) mode

Set `RIRS_LINEAR` (for example `RIRS_LINEAR=1`, `RIRS_LINEAR=atom`, or
`RIRS_LINEAR=cell:rq=18:ro=18:it=128:tol=1e-5:ftol=1e-6:tail=3.8`) on real
Gamma screened-exchange calculations (`omega > 0`) to enable the opt-in
block-sparse linear-scaling RI-RS path. Leaving `RIRS_LINEAR` unset or `0`
preserves the global dense path unchanged.

The linear-scaling path restricts the fitting coefficient tensor `C` to a
disjoint block-diagonal subspace (`atom` for single-atom blocks or `cell` for
primitive-cell clusters) and solves the variational Galerkin equation
`P_S(Q C V) = P_S(Y)` with GPU block-Jacobi / Additive Schwarz PCG using
strictly positive-definite principal submatrices `Q_g` and `V_g`, warm-started
across SCF outer iterations. Both the local-neighborhood real-space grid
contraction and the sparse periodic Fourier metric avoid allocating global
dense `n x n`, `n x p`, or `p x p` matrices, while differentiating the exact
variational functional `2<Y, C> - <Q C V, C>` for analytic forces and stress.
