# Expected response failures

These fixed fixtures use the same small insulating Si cell and pseudopotential
as the existing Gamma regression. Their GS converges before response failure.
The outer-failure fixtures use an explicit linear budget (120 steps, threshold
1e-10), independent of the
one- or three-step outer budget. The three-step case detects redundant passes.

`displacement` and `displacement_budget` fail the first Gamma displacement;
`efield` fails the first ordinary electric-field direction; `finite_q` fails
the first displacement at fractional q=(1/2,0,0). All use symmetry -1.
The finite-q fixture specifies its single Gamma k point as an explicit Direct
list. This preserves the ordinary displacement path when the uniform-mesh
response planner is enabled, without changing the sampled point or weight.

The expected-failure driver copies each dedicated fixture unchanged into a
fresh temporary directory and stages its named pseudopotential under PP_ORB.
It requires exit 1, converged GS evidence, the exact failure task/budget in
stdout and warning.log, and no newly generated formal tensor/frequency or dyn
output. A crash, timeout or unrelated error is a test failure.

These cases are registered separately because Autotest treats a nonzero exit
as failure. Normal numerical regressions remain Autotest cases. The additional session driver tests reuse of old outputs with the dedicated
`session_success` and `ground_state` fixtures.

The `inner_*` fixtures instead set one linear step and 60 outer steps. They
require an IterationLimit diagnostic from the first occupied band before any
outer iteration finishes. `inner_position` checks the position-response gate
before dielectric or Born consumers; finite q retains the explicit k list.

The session driver first completes the fixed success input, then copies one
of the dedicated failure fixtures unchanged into the same working directory.
It checks a new Failed identity, preserved prior dyn bytes, no current dyn
products, and unchanged unrelated files. A separate mode rejects a foreign
numbered dyn file before GS setup.
