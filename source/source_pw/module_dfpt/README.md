# PW DFPT symmetry

The response implementation currently supports single-rank, nonmagnetic,
insulating NC-pseudopotential calculations. It rejects an unconverged GS SCF
endpoint and an occupied/empty degeneracy or inversion, including a degenerate
multiplet cut by fixed integer occupations. The gap floor is 1e-10 Ry when
computed empty bands are available; a band set containing only occupied
states remains supported. The symmetry-reduced response
solver described here is activated at Gamma for `symmetry 1` with a
nontrivial analyzed point group (`nrotk > 1`). Time-reversal-only and trivial
space-group paths remain separate validation work; use `symmetry -1` as their
full-mesh reference. For non-Gamma calculations, use
`symmetry -1` until the per-q k-pair list and the small-group response phases
are connected together. Non-Gamma INPUTs with `symmetry 0` or `symmetry 1`
are rejected explicitly; skipping the projection while retaining an IBZ
list is not a full-mesh fallback.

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

## Error reporting and output generation

Response guards call `ModuleBase::WARNING_QUIT(scope, message, ret)`
directly with the classified exit codes in `dfpt_exit_codes.h`
(ground state 2, inner linear solve 3, outer response loop 4,
missing/unverified data 5, publication integrity 6; contract violations
keep the default exit 1). `grep WARNING_QUIT` lists every termination
point. The quit banner prints the code. Response death tests check
for a normal nonzero exit and a stage diagnostic so a signal or an
unrelated error cannot pass as the expected failure.

### Governance Exception

Output-generation semantics (run identity, staging, publication and the
`dfpt.status` state machine in `DFPT_RunSession`) remain local to this
module as a temporary exception. Reason: DFPT is currently the only
consumer; a shared layer would be speculative. Scope: generation and
publication bookkeeping only — error reporting itself uses the shared
`WARNING_QUIT` mechanism and the top-level quit hook. Risk: a second
feature needing output generations would either duplicate this pattern
or refactor it. Follow-up plan: when a second consumer appears, sink
generation/staging/publication management into the OUT.* write layer as
a generic output-generation manager, out of the esolver and this module.
