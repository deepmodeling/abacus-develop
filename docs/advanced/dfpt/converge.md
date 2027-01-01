# Converging DFPT

For `esolver_type dfpt`, configure ABACUS with `-DENABLE_LIBXC=ON`.
The plane-wave response uses the analytic Libxc kernel for both LDA and
GGA at all q points. Without Libxc, the calculation exits with status 1
before ground-state initialization. Ordinary KS calculations can still
use the built-in PZ and PBE functionals.

A converged ground state is followed by separate response calculations.
`dfpt_conv_thr` controls the outer density or screening-potential fixed-point
residual; `dfpt_max_iter` caps that response iteration. The Sternheimer
controls `dfpt_lin_conv_thr` and `dfpt_lin_max_iter` specify the inner linear
solve and should be set explicitly when diagnosing either level separately.

An atomic-displacement or ordinary electric-field response that still fails
its outer criterion at the limit terminates ABACUS with the standard exit status 1
before that incomplete response is cached or used for force constants, dielectric
response or LO-TO results. A response that first satisfies the criterion on
the final allowed iteration succeeds. Failed solves are not restarted as
another identical full displacement pass.

The failure diagnostic records the response stage, q index and fractional
coordinates, direction, atom for displacement responses, actual iterations,
limit, final residual and threshold. It is available in stdout and
`OUT.<suffix>/warning.log`. q indices retain the existing zero-based output
convention; the diagnostic atom index is one-based.

Every required inner solve must also satisfy its effective linear threshold.
The returned projected solution is checked against the true residual
`||P_c(b - A*dpsi)|| / ||P_c b||`. An iteration limit, invalid dimensions or
effective parameters, non-finite numerical data, or operator breakdown stops
the response before consumption. A valid homogeneous projected system may
converge in zero steps. Position responses use the same checks before the
related dielectric tensor and Born charges are computed.

The checks described here concern outer response self-consistency. They do
not establish convergence with respect to basis cutoffs or sampling. A
converged imaginary phonon frequency can describe structural instability and
is not itself a response-convergence failure.

For pseudopotentials with a nonlinear core correction (NLCC), check the
convergence of finite-q phonon frequencies with respect to `ecutwfc` and
the FFT grid. The model core retains the effective cutoff of the
ground-state density basis even when the response uses the full FFT
grid. Increasing `ecutrho` alone may leave this cutoff unchanged.
The first derivative retains G+q vectors within the cutoff sphere.
The same-atom second derivative retains G vectors because the two
displacements carry opposite wavevectors. Both include the cutoff shell.
This can change finite-q force constants and frequencies for systems with NLCC.

Each production invocation establishes a new `run_id` and
`OUT.<suffix>/dfpt.status` before ground-state setup. Only `Complete` for
that invocation qualifies its product list. `Running`, `Verified` and
`Failed` do not establish completed output. For a known ground-state, response
or publication failure, DFPT tries to mark the run as `Failed` before
exiting with status 1. The standard ABACUS logs contain the diagnostic.
A direct exit in another module, an interruption or a failed status write
can leave the session incomplete. Check both the process exit status
and the current run's completion record.

New dyn files are written inside a private `.dfpt-run-*` generation directory
and published to their existing `dyn.q<N>` names only after results have been
verified. The completion marker is committed last. Per-file publication is
not an atomic commit of the entire product set: an interrupted publication
may leave partial files, which must be rejected without a matching `Complete`.

When reusing a suffix, numbered dyn files with the ABACUS DFPT ownership
header are preserved in the new generation's `previous/` directory, together
with the previous status. Other files remain untouched. Unknown or symlinked
numbered dyn paths, and an earlier active/incomplete generation, are rejected;
use a fresh output suffix in those cases. Do not run concurrent calculations
in the same output directory. These records provide output validity, not
checkpoint/restart support. Input or process failures before the DFPT solver
entry still require checking the invocation's exit status; an older run_id
must never be treated as a new invocation.
