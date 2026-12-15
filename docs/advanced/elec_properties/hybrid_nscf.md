# PW screened hybrid NSCF

Hybrid NSCF reads the charge density, binary `wfk*_pw.dat` wavefunctions and weighted occupations in `eig_occ.txt` from a converged SCF calculation. It keeps that source fixed while solving a new K-point list or additional target bands.

## SCF

Use the full source mesh. For example, use the following settings.

```text
calculation       scf
suffix            hybrid
basis_type        pw
dft_functional    HSE
smearing_method   fixed
symmetry          -1
kpar              1
bndpar            1
exxace            false
exx_gamma_extra   false
out_chg           1
out_wfc_pw        2
out_freq_ion      0
cal_force         0
cal_stress        0
```

## NSCF

Keep the same structure, pseudopotentials, spin settings, cutoffs and `suffix`. Run NSCF in a separate working directory so it can read the binary `<suffix>-CHARGE-DENSITY.restart` from the SCF directory. Replace `KPT` with the target points and change the following settings.

```text
calculation       nscf
read_file_dir     ../scf/OUT.hybrid
init_wfc          random
nbands            20
out_band          1
out_wfc_pw        0
out_chg           0
```

### Source file discovery

NSCF reads the occupations from `eig_occ.txt` or, if absent, the latest numbered `eig_occg{step}.txt` in `read_file_dir`. The wavefunctions must come from the same SCF step.

| SCF output | Wavefunctions |
|---|---|
| `out_app_flag 0` or `1` | Fixed names in `read_file_dir`. Each file must contain a single frame. |
| `out_app_flag 2`, `out_freq_ion 0` | Fixed names in `PSI/`. |
| `out_app_flag 2`, positive `out_freq_ion` | Files in `PSI/` with the ionic step and the final electronic iteration recorded in the occupation file. |

Each exchange update restarts the electronic iteration count. NSCF reads `# Iteration` from the numbered occupation file to identify the final iteration, even if an earlier exchange cycle ran for more iterations.

The source SCF setting `out_freq_ion` in `INPUT.info` determines whether wavefunction filenames in `PSI/` include step numbers. If this setting is unavailable, exactly one of the two filenames must exist for the first source k point. NSCF uses that naming scheme for all source points.

PW screened hybrid NSCF supports `nspin 1`, `2` and `4` on CPU and CUDA. For SOC, set `nspin 4` and `lspinorb 1` in both runs. The source SCF may use ACE and multiple k-point pools. The NSCF run requires `exxace false`, `bndpar 1` and `exx_gamma_extra false`. Keep forces and stress disabled.

Use `kpar` to distribute the target k points across pools independently of the source SCF. Each pool stores a complete copy of the frozen source. With one MPI process per pool, ABACUS can use batched FFTs and a smaller exchange grid.

Set `symmetry -1`: input `0` is accepted but PW EXX resets it to `-1` at runtime.

HSE defaults to `exx_singularity_correction limits`, as in LCAO. Set `gygi` to retain the historical PW correction, which can produce jumps at source K points.

Use matching SCF/NSCF settings for consistent bands. Do not use Methfessel-Paxton smearing (`mp`/`mp2`/`mp3`) for the source: it can write occupations outside `[0, k-point weight]`, which hybrid NSCF rejects; the non-negative schemes (`fixed`, `gauss`, `mv`, `fd`) are accepted.

Configuration differences or missing `INPUT.info` produce warnings; missing or incompatible numerical source data produces an error.

## Verification

With MPI and LibXC enabled, substitute your configured executable/build paths:

```bash
cmake --build build --target MODULE_PW_pw_hybrid_source
OMP_NUM_THREADS=1 ctest --test-dir build -R '^MODULE_PW_pw_hybrid_source$'
# Frozen-source band regressions: tests/tests_pw_ksdft/nscf_hse_same and nscf_hse_path
cd tests/tests_pw_ksdft
OMP_NUM_THREADS=1 bash ../integrate/Autotest.sh -a <abacus> -r '^nscf_hse'
```
