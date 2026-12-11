# Staged INPUT resolution

`ReadInput::read_parameters` now uses a staged resolver for twelve parameters.
This is an incremental architecture slice, not a migration of the entire INPUT
registry. Normal calculations and `--check-input` use this same entry point.

## Reading and resolution

1. On rank zero, capture `InputContext`: MPI/GPU compilation, locally visible
   GPU capability, and the process count already supplied by the caller through
   `Parameter::set_pal_param`. The executable obtains that count through the
   existing parallel wrappers. Discovery does not select a device.
2. Read all explicit INPUT tokens and validate their types. Preserve the original
   tokens separately from their typed values and eventual results.
3. Build the migrated dependency graph from `Input_Item::default_rule` and
   **all** incoming filling requirements, regardless of the declaring item.
   Resolve environment, calculation, algorithm, then numerical stages. Within
   each stage, resolve dependencies before their consumers.
4. Commit the completed values through typed domain bindings. Validate the
   device request and resource limits before running legacy defaults. A failed
   graph never partially commits defaults.
5. Run the remaining legacy callbacks and alias normalization. Check after each
   callback and filling write that every migrated value is unchanged. Finish
   existing domain/requirement validation, structure processing and broadcasts.

The graph rejects missing or unmigrated dependencies, cycles, references to a
later stage, type mismatches, incompatible requirements, explicit conflicts,
and a migrated item that still has a reset callback. Its order uses dependencies
and phases; INPUT line order, source-file ownership and registration order do
not select a migrated default. Legacy callbacks still retain their old order.

The requirement `calculation=nscf -> scf_nmax==1` is collected before resolving
`scf_nmax`. An omitted target becomes 1; an explicit conflicting value is an
error. The existing `out_freq_elec` callback therefore consumes the finalized
value. Likewise, `md_type=npt/msst` can supply `cal_stress` even though those
parameters belong to different source files. Requirements may be owned by an
unmigrated item if their conditions depend only on migrated parameters.

## First migration

| Stage | Parameters | Default and dependency |
| --- | --- | --- |
| Environment (1) | `device` | `cpu`, regardless of GPU visibility |
| Calculation (2) | `calculation`, `esolver_type` | `scf`, `ksdft` |
| Algorithm (3) | `md_type`, `md_pmode`, `md_pcouple` | `nvt`, `iso`, `none`; existing `md_pmode=iso` requirement supplies `md_pcouple=xyz` |
| Numerical (6) | `cal_force`, `cal_stress` | `false`, with existing calculation/solver/MD requirements |
| | `diago_proc` | execution process count; explicit 0 requests the same automatic value |
| | `scf_nmax` | 100, with the existing NSCF requirement of 1 |
| | `md_pfirst`, `md_plast` | -1 kbar; resolved `md_pfirst` when `md_plast` is omitted |

The pressure pair is a real numerical dependency consumed by NPT integration.
Explicit zero and negative pressures are preserved. Explicit Boolean spellings
such as `0` and `FALSE` remain false. Explicit concrete values yield only to
documented equivalent conversions; requirements reject conflicts rather than
silently overwriting them. No new algorithm or scientific default is introduced.

`ReadInput::resolutions()` exposes, on rank zero, raw tokens, parsed request,
final value, stage, origin and explanation. Origins distinguish explicit values,
equivalent scalar spellings, ordinary defaults, requirement filling and the
documented automatic `diago_proc=0` option. This is separate from `is_explicit`:
an explicit request can still need resolution. `clear()` discards provenance.

## Declarations and documentation

The first typed expressions are a literal `InputValue`, a reference to another
parameter, and the process-count fact. For example:

```cpp
item.default_rule = InputDefault::from_parameter(InputStage::Numerical, "md_pfirst");
```

The existing `AvailabilityExpr` parser and evaluator remain the only condition
language. Filling requirements for migrated targets must be fixed scalar
equalities (possibly joined with `and`). Use `domain.add_requirement` for
validation-only ranges, disjunctions and other constraints. No arbitrary reset
callback or string arithmetic evaluator is embedded in the declaration.

The reader constructs `default_value` text from these declarations and incoming
requirements. Built-in help, `abacus_input_yaml`, and the generated INPUT manual
all consume that text, including the resolution stage. Edit the declaration,
not a second default description. Generate and check the manual with:

```sh
cmake --build build --target abacus_input_yaml
build/source/source_io/abacus_input_yaml > docs/parameters.yaml
python docs/generate_input_main.py docs/parameters.yaml
python -m unittest discover -s docs -p 'test_generate_input_main.py'
```

## Transition and capability boundaries

Only these twelve parameters have staged defaults. Constructor initializers
remain for legacy code constructing `Parameter` directly; the real reader
always replaces migrated omitted values from declarations. Remaining reset
callbacks, vector sizing, aliases, coupled MD/TD time steps, STRU-dependent
values and later runtime-derived state are outside this slice. A dependent
migration must include its selectors and incoming requirement conditions; it
cannot read an unfinalized legacy value. Do not claim registry-wide coverage
from the twelve migrated entries.

GPU compilation and visibility are separate facts. Only the INPUT-reading
rank is probed, so this slice does **not** establish capability consistency on
every rank or node. An unavailable requested GPU now returns through the shared
INPUT error broadcast instead of exiting rank zero inside a reset. CPU remains
the default even in a GPU build. Actual device initialization remains after
parameter broadcasts, entered by all ranks requesting GPU. No collective was
added inside root-only discovery or resolution.

Defaults perform no file I/O. Existing legacy side effects, including gamma KPT
generation, retain their current location after staged resolution. STRU reading,
directory creation and device initialization remain explicit reader/workflow
steps. Existing structure/check callbacks that terminate only the root are not
converted by this slice; shared staged errors have all-rank shutdown tests.

Next migrations should close one dependency group at a time: representation and
eigensolver choices, cutoff/SCF chains, coupled MD/TD time steps, then typed
structure and runtime contexts with vector rules. Add typed operations only
when a concrete scientific formula requires them, keeping formula evaluation
separate from validation, file writes and runtime state updates. Each batch
needs real-reader permutation/conflict tests and numerical comparisons.
