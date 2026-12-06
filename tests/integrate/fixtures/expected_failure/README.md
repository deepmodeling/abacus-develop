# Expected failures

These fixed cases use the same small insulating Si cell and pseudopotential
as the existing Gamma regression. Their GS converges before the response
failure, except `ground_state`, which caps the SCF iteration budget to
stop before the response phase.

`displacement` and `displacement_budget` fail the first Gamma displacement;
`efield` fails the first ordinary electric-field direction; `finite_q` fails
the first displacement at fractional q=(1/2,0,0). The finite-q fixture
specifies its single Gamma k point as an explicit Direct list. The
`inner_*` fixtures instead set one linear step and 60 outer steps.
`session_success` is the passing positive control.

Each case directory carries an `expected.json` contract: the exact process
exit code (the classified WARNING_QUIT codes), whether the standard
ground-state convergence marker is expected, the session status state and
the expected dyn products. The generic expected-failure driver stages the
case in a fresh temporary directory and asserts that contract only —
feature-specific diagnostics stay readable output and are never asserted.

These cases are registered separately because Autotest treats a nonzero
exit as failure. Normal numerical regressions remain Autotest cases.
