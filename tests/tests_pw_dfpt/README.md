# PW DFPT regressions

Build with `-DENABLE_LIBXC=ON` for the analytic XC kernel. The two Si Gamma
anchors `dfpt_si_g` and `dfpt_si_g_symm` check the full and reduced paths
with their original frequency references.

Run `ctest --test-dir build -V -R '^tests_pw_dfpt$'` from the repository root.
For one case, enter `tests/tests_pw_dfpt` and run

```bash
OPENBLAS_NUM_THREADS=1 bash ../integrate/Autotest.sh \
  -a /absolute/path/to/abacus -n 0 -o 1 -j 1 -r '^gamma_si_aniso_reduced$'
```

The executable runs directly as one process. Each case reads only its own
inputs and references and the shared pseudopotential directory.

## Small Gamma cases

| Case | k points before and after reduction | Main checks |
| --- | --- | --- |
| gamma_si_full | Gamma only, full list | Displacements, crystal ASR, raw force constants |
| gamma_si_aniso_full | Two X points, full list | Tetragonal strain splits the optical triplet into a doublet and a singlet |
| gamma_si_aniso_reduced | Same two X points, one representative | Joint response and the same full-list matrix |
| gamma_aln_nlcc_polar | Three X points, one representative | Al NLCC, position and electric-field responses, dielectric and Born tensors, LO–TO splitting |

All four cases use two atoms, six bands, an 8 × 8 × 8 FFT grid and a single
Gamma perturbation. The explicit X lists are complete stars for the respective
cells. Cutoffs are 2.5/10 Ry for cubic Si, 2.25/9 Ry for strained Si and 3/12 Ry
for AlN. These coarse samples exercise code paths. Their frequencies and
effective charges are unsuitable for material predictions. AlN leaves ASR off.

## Reference convention

The static files come from independent full-list calculations with the same
inputs and `symmetry -1`. Both strained Si cases use identical component files.
Autotest checks the process exit code. For cases with component references,
the collector matches the run ID and q points to the complete product list
in `dfpt.status` before reading `dyn.qN`. Reduced cases must have fewer
irreducible k points than input k points. The DFPT unit tests exercise the
report functions and the writer directly. All indices are one-based except
the q and mode numbers in filenames and property keys.

- Geometry records include the lattice parameter in bohr, lattice vectors
  and Cartesian positions in units of that parameter, the writer's species
  masses in Rydberg atomic units, and Cartesian q in units of 2π/alat.
- Force constants use `atom i partner j real imaginary` in Ry/bohr². This is
  the exported raw matrix before ASR and LO–TO corrections. Hermitian and
  symmetry completion can already have occurred.
- Dielectric rows use `i j epsilon` and Born rows use `atom i j Z` in the
  writer's E–U order.

The shared comparator checks each real and imaginary column separately with
absolute and relative tolerances of 2e-7 and 1e-7. For dielectric and Born
values the limits are 2e-6 and 1e-6. The larger of the absolute limit and
the relative limit times the larger magnitude applies. Geometry uses 1e-8.
The standard Autotest energy and frequency tolerances remain unchanged.

When an input changes, recompute the complete k list and verify the reduced
calculation against it before updating the component files. Autotest `-g`
only regenerates `result.ref` and refuses a failed comparison.
