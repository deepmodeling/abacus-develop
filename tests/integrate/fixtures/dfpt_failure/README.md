# Expected response failures

These fixed fixtures use the same small insulating Si cell and pseudopotential
as the existing Gamma regression. Their GS converges before response failure.
The explicit linear budget (120 steps, threshold 1e-10) is independent of the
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
as failure. Normal numerical regressions remain Autotest cases. They do not
test reuse of old outputs; output-generation validation is separate work.
