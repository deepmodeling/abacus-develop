# PW DFPT symmetry

Build with `-DENABLE_LIBXC=ON` for analytic LDA and GGA response at Gamma
and finite q. A build without Libxc rejects PW DFPT before ground-state setup.

The converged valence and core densities determine a single set of real-space
XC derivatives. The screening potential and all NLCC displacement columns
use the same fields. Each application takes the response basis and Cartesian
q explicitly. The real-space grids must agree even when the two reciprocal
cutoffs differ. A missing kernel, incompatible grid or absent ground-state
XC potential for an NLCC species stops the response before publication.

The response implementation currently supports single-rank, nonmagnetic,
insulating NC-pseudopotential calculations. It rejects an unconverged GS SCF
endpoint and an occupied/empty degeneracy or inversion, including a degenerate
multiplet cut by fixed integer occupations. The gap floor is 1e-10 Ry when
computed empty bands are available; a band set containing only occupied
states remains supported. The symmetry-reduced response
solver described here is activated at Gamma for `symmetry 1` with a
nontrivial analyzed point group (`nrotk > 1`). Gamma assembly also completes
time-reversal-only and trivial space-group sampling. Use `symmetry -1` as the
full-mesh reference. For non-Gamma calculations, use
the per-q response paths described below.

## Finite-q response

All finite-q calculations use the complete response FFT basis on the existing
real-space grid. The ground-state density sphere can omit shifted harmonics.
Both k and k+q states are diagonalized in the final effective potential with
the same NSCF tolerance, `min(1e-10, 0.1 * dfpt_lin_conv_thr)`. Both spectra
must pass the insulating-gap check before any displacement is solved.
This can change previous finite-q results for `symmetry -1`.

- On a uniform Monkhorst-Pack mesh the displacements share one response
  history. With `symmetry 1` the unitary little group can reduce the list
  of k pairs. Incompatible k meshes, FFT grids or harmonic support trigger
  a full-list fallback. Both `symmetry 0` and `symmetry -1` use all pairs.
- An explicit `symmetry -1` list retains its original k coordinates, order
  and weights. Each displacement converges separately. An IBZ list alone
  cannot supply the original mesh required for `symmetry 0` or `1`.

For pseudopotentials with a nonlinear core correction (NLCC), the model
core retains the actual ground-state density cutoff on the complete FFT
grid. The first derivative uses the shifted G+q sphere. The diagonal
second derivative uses the unshifted G sphere because the two wavevectors
cancel. Both include the cutoff shell. Valence and exchange-correlation
operators still use the complete response grid.

The driver restores the ground-state basis, wavefunctions, occupations and
energies after each finite q, including a failed response. Gamma continues
to use the original ground-state projectors.

## Gamma response

DFPT uses the fractional wavevector supplied by `QList` after input processing.
For example, when reading Direct coordinates from `QFILE`, the shared grid
conversion can already have set components smaller than `1e-10` in magnitude
to zero. DFPT classifies the resulting vector as Gamma when its squared
fractional norm is strictly below `1e-20`. The response uses exact zero
for these points before conversion to Cartesian coordinates. All other points
use a shifted basis, even in a cell where the Cartesian shift is very small.
This criterion also applies to the first q point required by `dfpt_compute_q0`.
For shifted harmonics, density, Hartree, Kerker, local perturbation and
Ewald terms test the sum of integer G and fractional q before conversion.
A Cartesian round trip can move a boundary point below the cutoff.

Actual GS sampling facts are passed explicitly during initialization.
For symmetry 0, compare the original and stored MP counts. For symmetry 1,
inspect the appended TR k-star members. Complete omitted conjugate partners
without doubling self-paired points. Density and electric-field solvers
keep their existing real/Hermitian partners. This repair is independent
of finite-q response infrastructure.

The ground-state IBZ k weights count complete stars, but a Cartesian
perturbation breaks the symmetry of each representative response. Multiplying
that response by its star weight alone does not reconstruct the full mesh.

`dfpt_pw_orbit.cpp` solves all 3N Cartesian displacements together, or all three
electric-field directions together. Each self-consistent iteration:

1. Solves the Sternheimer equations in the current screening potentials.
2. Accumulates the representative responses with the existing IBZ weights.
3. Projects the entire density vector using atom images, Cartesian direction
   mixing, reciprocal-grid rotations and fractional-translation phases.
4. Builds the next screening potentials from the projected densities, selecting
   the correct displacement's NLCC core response for each potential.
5. Mixes the joint vector and checks its relative input/output residual.

The joint solver respects `dfpt_mix_type`, `dfpt_mix_beta`, `dfpt_conv_thr` and
`dfpt_max_iter`. An unconverged joint response stops the calculation instead of
being marked converged. The existing full-mesh solver and Gamma ground-state
wavefunction ordering are retained.

The response wavefunctions stay in the ground-state band gauge. Physical
bilinear contractions sum over occupied bands before completing the k stars;
independent phases and unitary rotations inside equally occupied degenerate
subspaces therefore cancel. Averaging individual response wavefunctions from
different k points would require an additional band-gauge transformation.

The driver checks occupations at initialization and verifies the borrowed
basis and wavefunction dimensions before the Gamma projection. The driver
and standalone callers use the same `compute_eps` and `compute_born` entry
points. Each checks basis bounds and tests every band weight for finiteness
while checking the three position responses, even at zero-weight k points.

Both polar tensors require all three position responses for each occupied
band at each k point. The dielectric tensor also needs the three electric
field responses, and Born charges need every Cartesian displacement.
Each contraction borrows one column per direction or displacement through
`DFPT_PW_Data::DpsiView`. Access bands by k point and band index. A missing
band returns a null pointer. An existing band can have zero local plane
waves. Discard the view before changing or clearing the response. The
existing snapshot getters still return copies.

All occupied response lengths must match the local plane-wave count. An incomplete
response or a nonfinite tensor stops the run before tensor symmetrization,
matrix assembly and LO–TO output. Each contraction clears its previous
tensor before retrying.

After electronic and ionic matrix assembly, `reconstruct_gamma_matrix`
completes the weighted Gamma matrix as

```
M_full = Re[ sum_g U_g M_IBZ U_g^T / number_of_operations ].
```

`U_g` acts on both the atom and Cartesian direction of each matrix index.
The real part includes the conjugate time-reversal partners in this
nonmagnetic Gamma setting. The operation restores the full star sum only
when the preceding SCF potential is correct; it cannot repair an incorrect
or unconverged response. This completion precedes the raw matrix snapshot,
ASR and LO-TO correction. Dielectric and Born contractions use the same
projected responses and their existing tensor completion.

## Coordinate conventions

With lattice vectors in rows of `A`, the symmetry module stores direct
fractional operations as `x' = x S + t`. A Cartesian column displacement
transforms with `(A^-1 S A)^T`; a row of Fourier Miller indices transforms
with `S^-T`. These matrices must not be interchanged on a skew lattice.
The atom image, direction matrix, reciprocal rotation and translation must
all represent the same forward operation. Fourier translation phases use
the signed, unwrapped reciprocal image before FFT modulo indexing.

## Verification

For NSCF residual targets below 1e-8, candidate directions are normalized
before the linear-dependence test. An absolute cutoff would otherwise
discard valid small residuals and prevent a tight solve from converging.
The existing 1e-5 requests retain their previous arithmetic. A 200-dimensional
analytic-spectrum test checks a 1e-12 target without a full-space Ritz solve.

`dfpt_symm_q` selects the unitary little group and maps signed Miller
rows as `G' = G*S^-T + (q*S^-T-q)`. The spatial carrier phase and atom
cell-translation phases are paired: density columns transform as
`T_g F U_g^dagger`, while complex bilinears transform as `U_g M U_g^dagger`.
The active harmonic support must be closed under every selected operation;
missing harmonics trigger a complete response list, with no modulo aliasing.
Time reversal is not implicit in this table. Analytic tests cover boundary-q
Gaussian derivatives, fractional translations modulo a lattice vector,
hexagonal K with complex cell phases, and complex matrix cross blocks.

`dfpt_pw_mesh` obtains both k and k+q states from the same per-q NSCF
pipeline. It uses a complete FFT response basis on the existing real grid;
the analytic GGA kernel accepts that basis explicitly while retaining its
GS kernel fields. Gamma continues to use the original GS basis and band
ordering. The `si_q_unitary` regression at the Si L point compares the
four representative response pairs with an independent eight-pair solve
using `symmetry 0`.

Each finite-q NSCF solve retains up to the requested ground-state band
count within the actual basis capacity. All occupied states must fit.
Only computed bands enter the insulating gap check over both k and k+q.
A failed NSCF solve or invalid spectrum stops the calculation through
the same response report used by the Gamma solver.

## Error reporting and output generation

`DFPT_PW::run_report()` returns the first failed solve and its diagnostic
before any dependent response or matrix assembly. The ESolver checks this
result and verifies the data before publication. For a known failure it
asks the active session to mark the run as `Failed`, then reports the
reason through the standard two-argument `ModuleBase::WARNING_QUIT`
(exit status 1). Direct callers of `DFPT_PW::run()` retain the same
fatal behavior on a failed solve.

`DFPT_RunSession` stages the matrices and writes `Complete` last. It
reports I/O errors to the caller and never terminates the process.
Recording `Failed` is best effort. A direct exit elsewhere or an I/O
failure can leave `Running` or `Verified`. Only a successful invocation
with a matching `run_id` and `Complete` qualifies its listed products.

### Governance Exception

Generation directories, product ownership and the status file are local
to DFPT, their only current consumer. If another module needs the same
protocol, move the shared bookkeeping to the OUT.* write layer to avoid
duplicating it. Process termination stays with the existing ABACUS API.
