# Shared INPUT validation

Declare scalar parameter constraints on `Input_Item::domain` when registering
an INPUT parameter. Standard scalar readers already check the type. Parameters
with custom input syntax keep their own parsing rules.

| Constraint | Example |
| --- | --- |
| A fixed set of choices | `item.domain.set_choices({"cpu", "gpu"});` |
| A numerical range | `item.domain.set_rule("value>0");` |
| A prerequisite for selecting an option | `item.add_choice_requirement("gpu", "device==gpu");` (in `device_xc`) |

Register a prerequisite beside the option that introduces it. For example, in
the `basis_type` item:

```cpp
item.add_choice_requirement("pw", "ks_solver in [cg, dav, bpcg, dav_subspace, lobpcg]");
```

This is shorthand for `domain.add_requirement("basis_type==pw", requirement)`.
It reuses the condition parser, validation, and metadata export. Requirements
check the configuration; they do not assign defaults or reset parameters.
The prerequisite is shown under the selecting parameter in help and the manual.

Use the existing expression syntax to describe allowed values. A parameter's
own range uses `value` in `domain.set_rule(...)`; a requirement names the
parameter it constrains:

| Allowed values | Example expression |
| --- | --- |
| One value | `nspin==4` |
| Enumerated choices | `nspin in [1, 2, 4]` |
| Closed interval | `weight>=0 and weight<=1` |
| Open interval | `weight>0 and weight<1` |
| Half-open interval | `weight>=0 and weight<1` |
| Alternative ranges | `weight==-1 or (weight>=0 and weight<1)` |

`weight` is an illustrative numeric parameter. Bounds in this syntax are
literals; expressions such as `weight<other_parameter` are not evaluated as
cross-parameter comparisons. Parenthesize a nested `and`/`or` group and use the
canonical spacing shown above. Integer or real behavior comes from the
parameter's declared type. There is no separate interval or range language.

Unmet requirements use the template `When {condition}, the following is
required: {requirement}`, followed by the referenced values and full HTTPS
manual links. These fields are generated from the rule, without custom reason
strings. Diagnostics display `==` as `=` and preserve logical grouping.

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

## Documentation and defaults

Declare values that users may supply. Keep internal markers for missing values
out of the list of choices. Apply defaults only to omitted parameters and
preserve explicit values such as `0` or `false`.

Built-in help and the generated INPUT manual use the same declarations.
Update the C++ registration when a constraint changes.
