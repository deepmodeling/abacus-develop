# PW DFPT symmetry

The response implementation currently supports single-rank, nonmagnetic,
insulating NC-pseudopotential calculations. It rejects an unconverged GS SCF
endpoint and an occupied/empty degeneracy or inversion, including a degenerate
multiplet cut by fixed integer occupations. The gap floor is 1e-10 Ry when
computed empty bands are available; a band set containing only occupied
states remains supported. The symmetry-reduced response
solver described here is activated at Gamma for `symmetry 1` with a
nontrivial analyzed point group (`nrotk > 1`). Gamma matrix assembly also
completes actual time-reversal partners for `symmetry 0` and C1 `symmetry 1`.
The decision uses the GS reduction metadata: original/stored MP counts for
symmetry 0, and appended TR members of the GS k stars for symmetry 1.
The density and electric-field contractions already include their real
partners; their solvers and the full-list path are retained. Orbit weights
already count both k points, while self-inverse points are not doubled.
Use `symmetry -1` as the full-mesh reference.

Non-Gamma `symmetry 1` now uses a per-q unitary little-group response list
on an original uniform Monkhorst-Pack mesh. `symmetry 0` uses the same new
NSCF/FFT response pipeline on the full list. `symmetry -1` now uses this
same complete-list pipeline on uniform MP grids, without response symmetry
projection. If the selected operations cannot act on the k mesh, FFT grid
or harmonic support, the response list is rebuilt as the actual full mesh
before NSCF. A supplied IBZ list without its original uniform mesh remains
rejected. Antiunitary k reduction and q-star response rotation are follow-ups.

Every non-Gamma path uses the complete FFT response basis on the existing
real grid, including explicit weighted `symmetry -1` k lists. Such explicit
lists retain their supplied weights, GS states and per-displacement solver.
This fixes missing q-shifted harmonics in the historical smooth-rho sphere;
a controlled low-cutoff Si L case previously differed by 5.03e-5 Ry/bohr².
Non-Gamma `symmetry -1` values can therefore change. Gamma retains its GS
basis, state ordering and existing full-list arithmetic.

## Gamma response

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
ordering. `dfpt_si_q_symm` checks Gamma/L/X/generic/Gamma in one invocation;
the first and last raw Gamma matrices agree exactly. Same-input Si L/X and
generic-q comparisons with the new full-list path differ by at most 1.1e-10
Ry/bohr². P1/NLCC generic q reconstructs 27 response pairs from a 14-point
TR-reduced GS list and agrees to 1e-10. These are small regression cases,
not convergence studies of material properties. Analytic GGA requires libxc;
the existing amplitude finite-difference fallback supports LDA.

`MODULE_DFPT_symm_serial` covers fractional translations, negative-edge
Fourier harmonics, skew-lattice coordinate conventions, an independent
analytic diamond displacement density, atom exchange, and bilinear k-star
completion including time reversal. `dfpt_si_g` remains the full-mesh
regression anchor. `dfpt_si_g_symm` exercises the reduced Gamma solver.

Compare same-input symmetry/full-mesh calculations before ASR as well as
after it. Also examine dielectric and Born tensors and tighten ground-state
and linear-response thresholds. A finite real-space XC grid may break
fractional-translation equivalence even in the full-mesh reference; retain
that residual and test a compatible finer grid instead of hiding it behind
ASR or relaxing an existing reference.

Finite-q response NSCF solves retain up to the requested ground-state band count within each actual k/k+q basis capacity, and require all occupied states to fit. Extra computed empty states are retained for validation; missing empty bands are not represented by padded zero eigenvalues. The insulating gap is checked over the combined k and k+q spectra before the Sternheimer solve, so separately gapped meshes with cross-mesh occupied/empty overlap are rejected.
