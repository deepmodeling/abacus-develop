# Real-space resolution of the identity for exact exchange

RI-RS evaluates LCAO exact exchange, its matrix, forces and stress. It is
part of the production `ri` target in CUDA builds with MPI and LibRI. Unit
tests are optional. Install the usual ABACUS executable and its build-time
dependencies. No separate quadrature library is needed.

## Selecting a calculation

The default `exx_rirs off` leaves the standard exchange path active. To
select RI-RS, set a single comma-separated INPUT value without whitespace.
Use a collinear LCAO hybrid calculation with a complete k mesh, symmetry
reduction disabled and one exchange term. Boolean options accept 0 and 1.
The parameter reader broadcasts the input string. The exchange workspace
parses immutable settings at initialization and checks them against the
kernel and the physical mesh. `out_ri_cv` and real-time TDDFT are unsupported.

A dense real Gamma calculation with screened exchange can use

```text
symmetry -1
exx_real_number 1
exx_rirs alpha=6
```

Without an explicit `grid=`, RI-RS uses `48x974:0:1e-12:pruned:becke2:equal`;
explicit `grid=` rules keep their own modifiers. Screened exchange always uses
an extended short-range potential table (default `tail=4.4`) matched to the
reciprocal metric, and automatically splits weak screening (`omega < 0.45`) at
`gamma=0.45` inverse bohr unless `gamma`, `:tail`, `:smooth`, or `linear` is
explicitly specified. For large real Gamma screened cells where a single dense
Gram matrix exceeds 1 GiB, bare `exx_rirs alpha=6` automatically selects
unclustered local domains (`linear=atom`); pass `linear=0` to keep the dense
fit. Converge the radial, angular and interpolation resolutions for the system
being studied. The interpolation count per orbital (`alpha`) must be a positive
integer. `grid` selects the atom-centred radial and Lebedev rules, weight cutoff
and partition. Pruned grids accept 590, 974 or 1202 angular points at peak
resolution. For example, `grid=48x590:0:1e-12:pruned:becke2:equal` changes
only the angular resolution of the default grid. The screened tail and the
interpolation centres move with the geometry.

| Setting | Meaning |
| --- | --- |
| `gamma` | Split at a positive inverse length greater than the physical screening parameter. Evaluate the short-range part in real space and the remainder in reciprocal space. |
| `g_tol` | Reciprocal cutoff tolerance in the open interval (0, 1). |
| `split_gmax` | Explicit reciprocal limit for the split interaction. |
| `compact` | Pack active AO columns for dense Gamma quadrature. |
| `ks_release` | Release the distributed eigensolver workspace before exchange. |
| `q_group_size` | Ranks per Bloch transfer group. Use `auto`, `all`, or a positive integer. |
| `q_reuse` | Reuse transfer workspace across groups of wave vectors. |
| `linear` | Local screened fit at real Gamma. Select `atom` or `cluster` and optional colon-separated controls. |

For PBE0 or HF, use `exx_singularity_correction massidda` and a positive
`gamma`. The zero-mode correction and its strain derivative use the
Born-von Karman supercell. A screened hybrid can use a split as well.
For a fixed geometry the Bloch fit reuses the packed upper triangles of
the real and complex Coulomb whitening factors across electronic iterations
and spin channels. Each rank retains at most 64 MiB of host factors per
scalar type. Transfers that exceed either budget are factored on demand.
Preparing a new geometry discards the factors. Metric derivatives are
evaluated with the current density.

For real densities, the Bloch fit skips translations whose active orbital
images have no support in the contracted density. Compact meshes can project
several transfers with one phase matrix. Each group sizes its batch for the
rank with the least available device memory. When the overlap slabs fit,
the fit reuses them across transfers for one spin density and back-projects
their summed derivatives once. Larger slabs are streamed one translation at
a time.

For example, a split and one transfer group can be requested with

```text
exx_rirs alpha=6,gamma=0.45,q_group_size=all,q_reuse=1,grid=60x974:0:1e-12:becke2:equal:tail=3.8
```

Bloch exchange accepts a complete rectangular mesh given as a regular mesh
or an explicit list. Shifted meshes without conjugate partners require
`exx_real_number 0`. Interpolation, density conversion and real-space
Hamiltonian allocation use the same periods.

A local fit at real Gamma can use

```text
exx_rirs alpha=6,linear=atom:rq=18:ro=18:it=256:tol=1e-7:ftol=1e-8:tail=3.8,grid=60x974:0:1e-12:becke2:equal:tail=3.8
```

Local fitting keeps the required density blocks and converged coefficients
in read-only storage shared by ranks on a node. Each rank holds its own
PCG right-hand side and returns symmetric exchange blocks to the original
density owners. The active density support can still be dense.

Local PCG starts each spin from its last converged coefficients and checks
the true residual with the current density. A new geometry, a change in
spin count or block layout, or a failed solve invalidates the affected
history. The next fit then starts from zero.

Append `:mix=1` to the `linear` value to mix the distributed symmetric
operator across outer iterations. This requires `exx_separate_loop 1` and
`exx_mixing_beta 1`. The default is `:mix=0`. A final physical exchange
update checks convergence after extrapolation.

The `cell` and `cluster` options request spatial blocks, as does `linear=1`.
For a repeating composition the least populous species determines the block
count. Recursive coordinate bisection assigns atoms without requiring exact
translation symmetry. Block membership can differ from the old sublattice
assignment. If there is no repeated grouping, the log reports a fallback to
one block per atom. Use `atom` to select that partition explicitly.

The local auxiliary and orbital neighbourhood radii are `rq` and `ro`.
`ridge` controls regularization, `it` bounds PCG iterations and `tail`
sets the screened extent. PCG checks the true residual against `tol` for
electronic updates and `ftol` for derivatives. Nonpositive curvature or
failure to converge stops the calculation. A local fit requires positive
physical screening and excludes a range split or a Bloch mesh.

The linear fit tabulates the screened two-center metric for each species
pair. It combines the radial spherical Bessel transforms with real Gaunt
coefficients and sums lattice images within the two orbital radii plus a
tail satisfying `erfc(omega*d)/d <= 1e-15` in atomic units. The same table
supplies Cartesian derivatives and the full strain response, including
the virial of periodic self images. Dense and Bloch metrics retain their
reciprocal-space projection.

The example uses tighter tolerances than the defaults (`tol=1e-5`,
`ftol=1e-6`, `it=128`). A solve starts with block Jacobi. If 32 PCG
steps are insufficient, it checks the true residual and restarts with
a fixed Chebyshev preconditioner based on the observed spectrum. Each
subsequent PCG step includes 16 extra applications of the coupled block
operator. This increases work per step and keeps the same local coefficient
space, regularization and stopping criteria. Check the fit against a dense
calculation when selecting a partition and cutoffs for a new system.

In `linear` mode, rank zero writes each of these warnings to `warning.log`
at most once per geometry. They leave the fit and SCF settings unchanged.

* If at least 70% of quadrature centres see every auxiliary block, a dense
  calculation can avoid the cost of iterative fitting.
* A final hybrid occupation strictly between 1% and 99% of the full
  k-point weight can signal metallic behaviour and slow density-matrix decay.
* After the first converged fit across all spins, the code checks centres
  that exclude at least one block. Each retained centre-block pair contributes
  the squared Frobenius norm of its coefficient block. A warning appears
  when at least 15% of that sum comes from blocks whose nearest periodic
  image lies in the outer 15% of `ro`. This fraction measures boundary
  weight. Check the energy with larger `rq` and `ro` or a dense fit to
  estimate the truncation error.

If a truncated energy fit encounters nonpositive PCG curvature, the solver
discards the trial coefficients and reports the relative Frobenius norm
of the density outside the retained block pairs. It retries all spins once
with every Gram coupling, keeping the local coefficient basis and `ro`.
Later fits and derivatives use that complete operator for the geometry.
The fallback can require quadratic block storage. Other failures, including
nonpositive curvature with complete support, remain errors.

## Atomic sampling

`grid_mode=stock` (default) selects pivots in the actual geometry.
`exx_rirs alpha=6,grid_mode=atomic` optimizes one template per species
from its normalized numerical orbitals on a common uniform radial mesh.
A translated s orbital models a neighbour at 0.60 times the orbital cutoff.
Rotated Lebedev shells seed a Coulomb fit with up to 32 L-BFGS steps.
Template generation needs neither point files nor a cell FFT. Copying the
offsets to the atoms costs linear time in the number of sites. The offsets
follow the ions and each site retains `alpha` points per orbital.

This choice affects interpolation for dense and local fits. The integration
rule (`grid`) and the exchange kernel are independent. Check convergence
for the basis and observable of interest.

## Distributed quadrature

Each real Gamma integration centre belongs to one MPI rank. Bounded row
panels exchange sampled densities and return the integrals to their row
owners. Fourier projection uses physical coordinates and shares wave
packets across local auxiliary blocks. No repeated sublattice is assumed.
The former `anchored` grid modifier and `fourier_direct` option are rejected.

## Frozen HSE bands and DOS

Use the occupied-pair fit for the ground state. For accurate empty states
write a real-space restart with a uniform, time-reversal paired k mesh.
For example, keep the same basis, cell, HSE settings and charge cutoff in
both calculations and use these SCF options.

```text
suffix ground
calculation scf
gamma_only 0
symmetry -1
exx_rirs alpha=6
out_dmr 1 14
```

Then use a distinct output suffix and point to the SCF directory. Set
`nbands` to the total number of bands wanted, up to the AO dimension.

```text
suffix bands
calculation nscf
init_chg dmr
read_file_dir OUT.ground/
gamma_only 0
symmetry -1
exx_rirs alpha=6
out_band 1 14
```

Alternatively, use `out_chg 1` alongside `out_dmr` and `init_chg file`
to read the charge from the cube file. The exchange still uses the DMR.
The SCF directory supplies `KPT.info` and `dmrs1_nao.csr` (also
`dmrs2_nao.csr` for two spins). Choose a new `KPT` in Line mode for a
band path or use a regular mesh with `out_dos 1` for DOS. The frozen density
is factored once per source k and spin. For each target k the screened
Fourier quadrature used by the virtual residual acts on complete
occupied-AO pairs before the native eigensolve. This step uses a cell FFT
and dense orbital panels with storage proportional to the number of mesh
points times the AO dimension. Check convergence with `ecutrho`.

## Optional virtual bands after SCF

Set `RIRS_VIRTUAL_BANDS="10 16"` and `out_band 1 8` to print two virtual
spectra using one post-SCF RI-V projection on the larger window. Unset or
`0` disables the projection. Each upper boundary includes adjacent bands
within 10 meV if available. Supply enough unoccupied bands and check window
convergence. The last computed band cannot reveal a missing partner.
Use converged, separate-loop RI-RS CUDA runs with a complete Gamma-centered
mesh per spin and one or two collinear spin channels. The Gamma split is
required for Bloch meshes. Fixed occupations and small smearing tails are
supported when each occupation is within 1e-6 of zero or one after dividing
by its full weight, and occupied and empty states have a positive gap.
Each spin has its own occupied count and virtual window. MPI ranks exchange
only selected wavefunction columns and project their local AO exchange
blocks. Pair integrals are split over ranks, using the distributed metric.
The optional residual FFT runs on rank zero. The calculation uses the original AO exchange
and the generalized eigenvectors, then diagonalizes only the empty block.
The SCF spectrum, density, wavefunctions, energy, forces and stress are kept.

On one rank, an optional `RIRS_VIRTUAL_FIT="0.01 8 1 16"` adds two fits to that same
projection. Each pair specifies a nonnegative weight and a training window.
The training pairs augment the occupied products and their right-hand side.
The robust exchange subtracts the error norm from the RI-V Coulomb product.
Small training windows can give poor extrapolations for higher empty bands.
The implementation computes explicit pair integrals, so this diagnostic
costs more than direct RI-V projection alone.
For real Gamma exchange, `RIRS_VIRTUAL_ALPHA=10` rebuilds the local atomic
sampling grid for these fits without changing the SCF `alpha` setting.
It requires `RIRS_VIRTUAL_FIT`. Set the same projection options on every
rank. A multi-rank request for either fit option exits with an error
before projection. B and B+ remain available on multiple ranks.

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

`RIRS_VIRTUAL_SPIN,spin,occupied,projected` starts each spin channel.
`B` denotes RI-V and `A` the augmented fit. Spin, k and band indices are one-based.
Use the occupied entries in the original `eig_occ.txt` for either spectrum.
`RIRS_VIRTUAL_BEGIN` and `RIRS_VIRTUAL_END` record total and exchange energies
in Ry with a monotonic start time and elapsed seconds, respectively.
`RIRS_VIRTUAL_COST` gives occupied, projected, AO, sample, auxiliary and k
counts followed by the additional seconds for all requested fits.
`RIRS_VIRTUAL_STATE` reports the maximum absolute changes of occupied
eigenvalues in Ry, occupation weights and all projected coefficients.

## Verification

With `BUILD_TESTING=ON`, build `MODULE_RI_rirs_host` for input, mesh,
quadrature, orbital and metric tests (matched by `ctest -R MODULE_RI`). CUDA
builds also provide `rirs_gpu` and `rirs_gpu_mpi`, plus the `08_RI_rirs`
integration test (`tests/08_RI/scf_hse_rirs`, which validates `--check-input`
rejection on CPU builds and runs a full HSE SCF on CUDA builds). Run the GPU
tests with one MPI process and with four processes on four GPUs. The tests
exercise coupled local PCG, distributed fits and adjoints, real and complex
transfers and boundary cases. Check the installed parameter description
with `abacus -h exx_rirs` and the input with `abacus --check-input`.
