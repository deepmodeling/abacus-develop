# PW DFPT symmetry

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
`symmetry -1` until the per-q k-pair list and the small-group response phases
are connected together. Non-Gamma INPUTs with `symmetry 0` or `symmetry 1`
are rejected explicitly; skipping the projection while retaining an IBZ
list is not a full-mesh fallback.

## Gamma response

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
