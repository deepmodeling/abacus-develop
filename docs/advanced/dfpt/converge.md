# Converging DFPT

A converged ground state is followed by separate response calculations.
`dfpt_conv_thr` controls the outer density or screening-potential fixed-point
residual; `dfpt_max_iter` caps that response iteration. The Sternheimer
controls `dfpt_lin_conv_thr` and `dfpt_lin_max_iter` specify the inner linear
solve and should be set explicitly when diagnosing either level separately.

An atomic-displacement or ordinary electric-field response that still fails
its outer criterion at the limit terminates ABACUS with exit status 1, before
that incomplete response is cached or used for force constants, dielectric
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

Each production invocation establishes a new `run_id` and
`OUT.<suffix>/dfpt.status` before ground-state setup. Only `Complete` for
that invocation qualifies its product list. `Running`, `Verified` and
`Failed` do not establish completed output. The ordinary response failures
record `Failed`; an abrupt exit can leave an incomplete marker.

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

## Exit codes

A DFPT run that fails a response guard terminates through the project's
standard fatal exit (`WARNING_QUIT`) with a classified process exit code
that also appears in the quit banner and the log files:

| Exit code | Failure class |
|---|---|
| 2 | The ground state did not converge before the response phase |
| 3 | An inner linear solve hit its budget, broke down, or produced non-finite data |
| 4 | An outer response mixing loop did not converge |
| 5 | A required response input is missing, unverified or invalid |
| 6 | A publication guard rejected the results |
| 1 | Any other fatal error (default) |

Message text is diagnostics; the exit code and the `dfpt.status` state
(`Failed`, with the reason in the generation's `failure.txt`) are the
machine-readable contract.
