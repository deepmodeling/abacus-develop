# DFPT response convergence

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

Use a fresh output directory when checking failure products. Earlier files
can remain after reusing a suffix; their presence is not evidence that the
latest calculation succeeded. Inspect the current exit status and logs.
