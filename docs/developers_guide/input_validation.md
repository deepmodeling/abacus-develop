# Shared INPUT validation

Declare scalar parameter constraints on `Input_Item::domain` when registering
an INPUT parameter. Standard scalar readers already check the type. Parameters
with custom input syntax keep their own parsing rules.

| Constraint | Example |
| --- | --- |
| A fixed set of choices | `item.domain.set_choices({"cpu", "gpu"});` |
| A numerical range | `item.domain.set_rule("value>0");` |
| A dependency on another parameter | `item.domain.add_requirement("device_xc==gpu", "device==gpu");` |
| A requirement shared by options | `item.add_choice_requirement({"md", "relax", "cell-relax"}, "cal_force==true");` (in `calculation`) |
| A conditional fixed requirement | `item.add_requirement("of_wt_rho0!=0", "of_hold_rho0==true");` (in `of_wt_rho0`) |

The two `Input_Item` methods fill omitted values from fixed scalar equalities
(including `and`) and reject explicit conflicts. `in`, ranges and `or` only
validate; `domain.add_requirement` is always validation-only.
Register a rule on the parameter that directly triggers it: an MD restart
requirement belongs to `md_restart`, with `calculation==md` as its scope.
For parameters with a staged `default_rule`, all incoming filling requirements
are collected at the target before it is finalized. The declaring item's
registration order does not determine execution order. For `reset_value`
callbacks, keep controlling parameters before defaults that depend on their
requirements.
Use `ReadInput::is_explicit(label)` to query keyword presence, including explicit
`0` and `false`.

Use `item.set_availability(...)` to describe when a parameter applies. Use
`add_requirement(...)` when an incompatible combination should produce an
error. Both use the [same condition syntax](https://github.com/deepmodeling/abacus-develop/blob/develop/docs/developers_guide/input_availability.md).

## Preparation order

Normal runs and `--check-input` use the same validation. The reader checks
supplied values before applying defaults. It then checks dependencies against
the user's requested values and validates the final values and their dependencies.
Keep checks that need the structure, build capabilities or calculation state
where that information is available.

Return input errors to `read_parameters` so all MPI ranks receive the same
diagnostic. Shared validation reports the offending value, the expected values
or rule, and a link to the parameter manual.

## Staged default declarations

Declare a scalar default on `Input_Item::default_rule`, using its typed
`InputDomain` binding to read and assign the field. A staged item must have a
writable binding and no `reset_value` callback. Choose a stage according to the
information the default requires:

| `InputStage` | Meaning |
| --- | --- |
| `Environment` | Choices constrained by compilation, hardware and execution resources |
| `Calculation` | Calculation type and solver family |
| `Algorithm` | Algorithms and their options |
| `Numerical` | Values that depend on the resolved choices and algorithms |

`InputContext` carries MPI/GPU compilation facts, GPU visibility on the
INPUT-reading rank (probed lazily when `device` resolves to `gpu`), and the
process count supplied through `Parameter::set_pal_param`. These facts do not
select a default by themselves.
Declare a typed constant with `InputDefault(stage, value)`. Use a formula for
a scalar reference or arithmetic. The registration supplies the dependency
edges, evaluation order within a formula and the default shown in help, YAML
and the manual. Users still supply scalar values in INPUT.

```cpp
// md_plast
item.default_rule = InputDefault::formula(InputStage::Numerical, "md_pfirst");
// ecutrho
item.default_rule = InputDefault::formula(InputStage::Numerical, "4 * ecutwfc");
```

References preserve their scalar type. Arithmetic on numeric parameters,
decimal literals and `process_count` produces a real value. The operators
`+`, `-`, `*` and `/` follow normal precedence and support parentheses.
Division by zero and non-finite results fail resolution. The separate
`process_count(stage)` policy for `diago_proc` also accepts explicit zero
and checks the process limit. Negative `md_tlast` and nonpositive
`out_freq_elec` and `scf_os_ndim` request their respective defaults.

For `ecutwfc`, the reverse conversion uses only an explicitly supplied
`ecutrho`. Otherwise the requested basis determines the cutoff. This keeps
the graph acyclic even when both cutoffs are omitted.

The reader parses all explicit tokens before resolution. The graph checks its
schema and resolves stages in the order above, visiting dependencies before
consumers within each stage. At the environment boundary it checks the resolved
device against compilation and visibility facts before any later-stage rule
runs. This check does not read a basis choice. Evaluation commits the completed
values and provenance only when the entire graph succeeds; a failure leaves
already parsed requests intact but writes no staged defaults. File writes and
device initialization belong outside default evaluation.

A referenced parameter or filling-requirement condition must itself have a
staged declaration in the same or an earlier stage. Cycles, missing declarations,
reverse-stage dependencies and type mismatches are errors. Filling requirements
for staged targets must be fixed scalar equalities, optionally joined with
`and`; use `domain.add_requirement` for validation-only ranges or disjunctions.
These rules reuse `AvailabilityExpr`, including when the requirement is declared
on a different item. Applicable requirements are gathered before the target is
resolved; conflicting requirements or explicit values produce an error.
For example, `calculation md` with `cal_force 0` fails during resolution, before
the legacy final-value check. Omit `cal_force` or set it to `1`.
Callbacks and alias normalization must not overwrite finalized staged values;
the reader checks these writes.

Use the const `ReadInput::resolutions()` observer on the INPUT-reading rank to
inspect a parameter's raw tokens, typed request, final value, stage, origin and
explanation. Origins distinguish explicit input, equivalent scalar spelling,
default rules, requirement filling and a documented automatic option.
`is_explicit` answers presence, not readiness. `clear()` discards old requests
and provenance.

When adding a declaration, include every referenced default and requirement
condition in its dependency graph. Add real-reader tests for omitted and
explicit values, same-stage dependencies, conflicting requirements and
registration/INPUT-line permutations of the affected declarations.

## Documentation and defaults

Declare values that users may supply. Keep internal markers for missing values
out of the list of choices. Apply defaults only to omitted parameters and
preserve explicit values such as `0` or `false`.

Built-in help and the generated INPUT manual use the same declarations.
The reader derives staged `default_value` text from `default_rule` and incoming
requirements. YAML exposes the stage separately as `resolution_stage`.
Update the C++ declaration when a constraint
or default changes; do not duplicate its description or edit generated files.
Generate and check the manual with:

```sh
cmake --build build --target abacus_input_yaml
build/source/source_io/abacus_input_yaml > docs/parameters.yaml
python docs/generate_input_main.py docs/parameters.yaml
python -m unittest discover -s docs -p 'test_generate_input_main.py'
```
