# ABACUS Output File Specification

## 1. Background and Motivation

ABACUS is an integrated software package designed to provide a cohesive user experience. To achieve this goal, **we are establishing unified output file standards** that all developers should follow.

Recent versions of ABACUS have been working on standardizing all output file naming conventions. This work is ongoing, and if there are discrepancies between actual file names and this document, please refer to the latest documentation.

All output file naming conventions can be found in the online documentation (with corresponding 3.10-LTS file names): [ABACUS Input Documentation](https://abacus.deepmodeling.com/en/latest/advanced/input_files/input-main.html)

## 2. File Naming Conventions

### 2.1 Basic Rules

**Rule 1:** All ABACUS output files are stored in the `OUT.{suffix}/` directory.

**Rule 2:** File extensions by category:
| Extension | Description |
|-----------|-------------|
| `.txt` | Text file |
| `.dat` | Binary file |
| `.csr` | Sparse matrix format |
| `.cube` | 3D spatial data format |

**Rule 3:** For special output quantities (e.g., wavefunctions), add `_pw` or `_nao` to distinguish between plane wave basis and numerical atomic orbital basis.

**Rule 4:** File names are lowercase. Physical quantities appear at the beginning:

| Prefix | Physical Quantity |
|--------|-------------------|
| `chg` | Charge density |
| `pot` | Potential |
| `eig` | Eigenvalue / Energy level |
| `wf` | Wavefunction |
| `dm` | Density matrix |
| `h` | Hamiltonian matrix H |
| `s` | Overlap matrix S |
| `t` | Kinetic energy operator |
| `r` | Position operator or Bravais lattice vector R |
| `k` | k-point in Brillouin zone |
| `xyz` | Three spatial directions |
| `ini` | Initial state (before electronic iteration) |

**Rule 5:** Suffixes following the physical quantity:

| Suffix | Meaning |
|--------|---------|
| `s1`, `s2`, `s3`, `s4` | Spin channel (1, 2 for collinear; 1, 2, 3, 4 for non-collinear with SOC) |
| `s12` | Non-collinear spin calculation |
| `k#` | k-point index (e.g., `k1`, `k2`) |
| `i#` | Band index for real-space wavefunction cubes (e.g., `i1`, `i2`) |
| `g#` | Ionic step index for relax/md (e.g., `g1`, `g2`) |
| `e#` | Electronic iteration index when `out_app_flag = 2` (e.g., `e1`, `e2`) |
| `b#` | Band group index for PW stochastic orbitals when `bndpar > 1` |
| `sto` / `sto_ortho` | Stochastic orbital of SDFT / orthogonalized against the KS subspace in MDFT |
| `ini` | Initial state (before electronic iteration), used before or after `g#` |

**Important:**
- All index numbers start from 1 (not 0)
- For Gamma-only algorithm in LCAO, no `k` index is included
- Overlap matrix `s` does not distinguish spin, so only one matrix is output
- `out_app_flag = 0` keeps the fixed cube filenames (chg/tau/pot/elf) and
  truncates and overwrites them at every write. `out_app_flag = 1` also keeps
  the fixed filenames: the first written ionic step truncates them and every
  later written step appends one complete cube frame whose first comment line
  is `Ionic_Step {#}` (one-based). Only `out_app_flag = 2` adds the `g#` suffix
  and writes those suffixed files into the `CHG/`, `POT/` and `ELF/`
  subdirectories
- For initial charge density output (`out_chg = 2`):
  - `nspin=1`: `chg_ini.cube`; `nspin=2/4`: `chgs{#}_ini.cube`
  - `out_freq_ion = 0` writes at every step; `out_freq_ion > 0` writes every `out_freq_ion` steps
  - Only `out_app_flag = 2` inserts `g{#}` (e.g., `chgg1_ini.cube`, `chgs1g1_ini.cube`); modes 0 and 1 keep the fixed name
- For initial potential output (`out_pot = 3`):
  - `nspin=1`: `pot_ini.cube`; `nspin=2/4`: `pots{#}_ini.cube`
  - `out_freq_ion = 0` writes at every step; `out_freq_ion > 0` writes every `out_freq_ion` steps
  - Only `out_app_flag = 2` inserts `g{#}` (e.g., `potg1_ini.cube`, `pots1g1_ini.cube`); modes 0 and 1 keep the fixed name

### 2.2 Examples

| File Name | Interpretation |
|-----------|----------------|
| `chgs1.cube` | Charge density, spin 1 |
| `chgs2.cube` | Charge density, spin 2 |
| `chgs3.cube` | Charge density, spin 3 (non-collinear with SOC) |
| `chg_ini.cube` | Initial charge density (out_freq_ion=0, nspin=1) |
| `chgs1_ini.cube` | Initial charge density (out_freq_ion=0, spin 1, nspin=2/4) |
| `chgg1_ini.cube` | Initial charge density, ionic step 1, out_app_flag=2 (nspin=1) |
| `chgs1g1_ini.cube` | Initial charge density, spin 1, ionic step 1, out_app_flag=2 (nspin=2/4) |
| `pot_ini.cube` | Initial potential (out_freq_ion=0, nspin=1) |
| `pots1_ini.cube` | Initial potential (out_freq_ion=0, spin 1, nspin=2/4) |
| `potg1_ini.cube` | Initial potential, ionic step 1, out_app_flag=2 (nspin=1) |
| `pots1g1_ini.cube` | Initial potential, spin 1, ionic step 1, out_app_flag=2 (nspin=2/4) |
| `pots1.cube` | Local potential, spin 1 |
| `elftot.cube` | ELF, total (nspin=1/4) |
| `elfs1.cube` | ELF, spin 1 (nspin=2) |
| `elfs2.cube` | ELF, spin 2 (nspin=2) |
| `elftot.cube` | ELF, total (nspin=2) |
| `elftotg1.cube` | ELF, total, ionic step 1, out_app_flag=2 (nspin=1/4) |
| `elfs1g1.cube` | ELF, spin 1, ionic step 1, out_app_flag=2 (nspin=2) |
| `elftotg1.cube` | ELF, total, ionic step 1, out_app_flag=2 (nspin=2) |
| `eig_occ.txt` | Eigenvalues and occupations |
| `doss1g1.txt` | DOS, spin 1, ionic step 1, out_app_flag=2 |
| `wfk1_pw.dat` | Wavefunction, plane wave basis (binary; `.txt` for text output) |
| `sr.csr` | Overlap matrix in real space (no spin index) |

### 2.3 Common Output Files

| File Name | Description |
|-----------|-------------|
| `running_scf.log` | SCF iteration log |
| `doss1g1.txt` | Density of states, spin 1, ionic step 1, out_app_flag=2 |
| `eig_occ.txt` | Eigenvalues and occupations |
| `mulliken.txt` | Mulliken population analysis |
| `band.txt` | Band structure (nspin=1/4); `bands1.txt`/`bands2.txt` when nspin=2 |
| `chgs1.cube`, `chgs2.cube` | Charge density (spin 1, spin 2) |
| `chg.cube` | Total charge density |
| Initial charge density (out_chg=2) | |
| `chg_ini.cube` | Initial charge density (out_freq_ion=0, nspin=1) |
| `chgs{#}_ini.cube` | Initial charge density (out_freq_ion=0, spin {#}, nspin=2/4) |
| `chgg{#}_ini.cube` | Initial charge density (ionic step {#}, nspin=1, out_app_flag=2) |
| `chgs{#}g{#}_ini.cube` | Initial charge density (spin {#}, ionic step {#}, nspin=2/4, out_app_flag=2) |
| Initial potential (out_pot=3) | |
| `pot_ini.cube` | Initial potential (out_freq_ion=0, nspin=1) |
| `pots{#}_ini.cube` | Initial potential (out_freq_ion=0, spin {#}, nspin=2/4) |
| `potg{#}_ini.cube` | Initial potential (ionic step {#}, nspin=1, out_app_flag=2) |
| `pots{#}g{#}_ini.cube` | Initial potential (spin {#}, ionic step {#}, nspin=2/4, out_app_flag=2) |
| `taus1.cube`, `taus2.cube` | Kinetic energy density (tau) |
| `pots1.cube`, `pots2.cube` | Local potential |
| ELF (out_elf) | |
| `elftot.cube` | ELF, total (nspin=1/4) |
| `elfs1.cube`, `elfs2.cube` | ELF, spin 1/2 (nspin=2) |
| `elftot.cube` | ELF, total (nspin=2) |
| `elftotg{#}.cube` | ELF, total, ionic step {#}, out_app_flag=2 (nspin=1/4) |
| `elfs{#}g{#}.cube` | ELF, spin {#}, ionic step {#}, out_app_flag=2 (nspin=2) |
| `elftotg{#}.cube` | ELF, total, ionic step {#}, out_app_flag=2 (nspin=2) |
| Partial charge (out_pchg, PW) | |
| `pchgi{band}s{spin}.cube` | k-summed partial charge (modes 0/1) |
| `pchgi{band}s{spin}k{kpoint}.cube` | per-k partial charge (`if_separate_k=True`) |
| `pchgi{band}s{spin}[k{kpoint}]g{ionic_step}.cube` | `out_app_flag=2` adds the one-based ionic-step suffix |
| Real-space wavefunction (out_wfc_norm / out_wfc_re_im, PW) | |
| `wfi{band}k{kpoint}[s{spin}].cube` | wavefunction norm; `s*` appears for `nspin=2/4` |
| `wfi{band}k{kpoint}[s{spin}]_re.cube`, `..._im.cube` | wavefunction real (`_re`) / imaginary (`_im`) part |
| `wfi{band}k{kpoint}[s{spin}]g{ionic_step}[_re\|_im].cube` | `out_app_flag=2` adds the one-based ionic-step suffix |
| Dipole (out_dipole) | |
| `dipole_s{spin}.txt` | fixed name; mode 0 truncates, mode 1 appends one record per written step |
| `dipole_s{spin}g{ionic_step}.txt` | non-RT-TDDFT calculations with `out_app_flag=2` |
| `DIP/dipole_s{spin}.txt` | RT-TDDFT time series; `DIP/` is also used with `out_app_flag=2` |
| SDFT DOS / conductivity (esolver_type=sdft) | |
| `dos_sdft.txt` | final stochastic DOS (modes 0/1) |
| `dosg{ionic_step}_sdft.txt` | final stochastic DOS with `out_app_flag=2` |
| `Chebycoef.txt` | Chebyshev coefficient error report, written once at the end |

`out_pchg`, `out_wfc_norm` and `out_wfc_re_im` are per-step snapshot outputs in
PW calculations: a positive `out_freq_ion` selects the ionic steps (electronic
steps in RT-TDDFT), mode 0 truncates the fixed cube file, mode 1 appends one
complete cube frame per written step, and mode 2 adds the `g{ionic_step}` suffix.

RT-TDDFT time-series files (`current_tot.txt`, `current_s{spin}k{kpoint}.txt`,
`efield_total.txt`, `efield_{index}.txt`, `vector_pot.txt`, and the
spin-current/magnetization files) keep fixed filenames in `OUT.{suffix}/` and
append one record per completed electronic step. They are exempt from
`out_freq_ion` and `out_app_flag`.

**Band structure files (`out_band`):** each ionic step of `band.txt`,
`bands1.txt` and `bands2.txt` is preceded by a provenance comment block, so the
k-point blocks appended by a relax/md run stay distinguishable:

```
# ABACUS version: v3.11.0-beta11
# Written at 2026-10-20 15:40:45
# IONIC STEP 1 (spin up)
   1 0.00000000 -5.36802595 6.70427084 ...
```

`# IONIC STEP` is one-based and carries the collinear spin-channel label only
when `nspin = 2`. Consumers that parse the numeric columns must skip lines
starting with `#`.

## 3. File Format Standards

### 3.1 Header Section with Comments

**Every output file should include `#` comment lines** to explain:
- Data meaning
- Units
- Source module
- Key parameters

```
# <description of file content>
# Module: <source module name>
# Units: <unit information>
<value>    # <description>
# <column headers with units>
```

**Example:**
```
1    # ionic step
8207 # number of points
# Module: DOS calculation
# Units: energy in eV, DOS in states/eV
#        energy    elec_states     sum_states   states_smear     sum_states
```

### 3.2 Data Section

| Requirement | Description |
|-------------|-------------|
| **Separator** | Use spaces for column alignment |
| **Precision** | Controlled by input parameter (see Section 3.4) |
| **Units** | Always specify units in header or column names |
| **Comments** | Use `#` for comment lines |

### 3.3 Compact Data Layout

**Avoid sparse format with single value per line.** Instead, output 6-8 values per line with proper alignment:

**Bad (sparse):**
```
1.234567
2.345678
3.456789
4.567890
```

**Good (compact):**
```
1.234567    2.345678    3.456789    4.567890    5.678901    6.789012
7.890123    8.901234
```

### 3.4 Precision Control via Input Parameters

Output precision should be controllable via input parameters, similar to `out_chg` and `out_pot`:

**Example (from `out_pot`):**
```
out_pot 1 8
```
- First integer: output type (1 = output total local potential)
- Second integer: precision (number of significant digits, default 8)

**Implementation pattern:**
```cpp
// In input parameters
int out_type = 0;    // output type
int out_precision = 8;  // precision

// In output function
ofs << std::setprecision(out_precision) << value;
```

## 4. Output Volume Control

### 4.1 Reduce File Size

Current integration tests have output files with tens of thousands of lines. Recommendations:

| Issue | Solution |
|-------|----------|
| Too many output files | Consolidate related data into fewer files |
| Files too large | Reduce output frequency, use compact format |
| Redundant information | Avoid repeating header information in every block |

### 4.2 Balance Test Coverage and Efficiency

- Output only essential data for integration tests
- Use `out_level` parameter to control verbosity
- Consider binary format for large datasets

## 5. Naming Conventions for Physical Quantities

### 5.1 Standard Names (Keep Short: 3-8 Characters)

| Physical Quantity | Recommended Name | Unit |
|-------------------|------------------|------|
| Total energy | `etot` | eV |
| Kinetic energy | `ekin` | eV |
| Potential energy | `epot` | eV |
| Force | `force` | eV/Angstrom |
| Stress | `stress` | kBar |
| Charge | `chg` | e |
| Magnetization | `mag` | μB |
| Band index | `n` | - |
| k-point | `kpt` | - |
| Spin | `spin` | - |
| Occupation | `occ` | - |
| Energy level | `eig` | eV |

### 5.2 Naming Style

- Use `snake_case` (lowercase with underscores)
- **Keep names short (3-8 characters)**
- Avoid abbreviations unless widely understood

## 6. Developer Checklist

Before adding a new output file or modifying an existing one, verify:

- [ ] **File name is short (3-8 characters)**
- [ ] File name follows naming conventions (Section 2)
- [ ] File is stored in `OUT.{suffix}/` directory
- [ ] File numbering starts from 1 (not 0)
- [ ] No redundant keywords (e.g., `data`) in filename
- [ ] Use correct extension (`.txt`, `.dat`, `.csr`, `.cube`)
- [ ] Add `_pw` or `_nao` for basis-specific outputs
- [ ] Header section includes `#` comment lines with:
  - [ ] Data meaning
  - [ ] Units
  - [ ] Source module
- [ ] Column headers include units
- [ ] Data uses compact format (6-8 values per line, not single value per line)
- [ ] Output precision is controllable via input parameter
- [ ] File size is reasonable (avoid tens of thousands of lines)
- [ ] Physical quantities use standard names (Section 5)
- [ ] Documentation is updated in `docs/` directory

## 7. Code Implementation Guidelines

### 7.1 Output Function Template

```cpp
void OutputMyData::write(const std::string& filename, int precision)
{
    std::ofstream ofs(filename);
    
    // Header section with comments
    ofs << "# Density of states" << std::endl;
    ofs << "# Module: DOS" << std::endl;
    ofs << "# Units: energy in eV, DOS in states/eV" << std::endl;
    ofs << ionic_step << "    # ionic step" << std::endl;
    ofs << num_data << "    # number of data points" << std::endl;
    ofs << "#";
    ofs << std::setw(15) << "energy(eV)";
    ofs << std::setw(15) << "dos";
    ofs << std::endl;
    
    // Data section - compact format (6 values per line)
    ofs << std::setprecision(precision);
    for (int i = 0; i < num_data; ++i)
    {
        ofs << std::setw(15) << energy[i];
        ofs << std::setw(15) << dos[i];
        if ((i + 1) % 3 == 0) ofs << std::endl;  // 3 pairs = 6 values per line
    }
    if (num_data % 3 != 0) ofs << std::endl;
    
    ofs.close();
}
```

### 7.2 Key Points

1. **Keep file names short (3-8 characters)**
2. **Add `#` comment lines for data meaning, units, and source module**
3. **Use compact format: 6-8 values per line**
4. **Make precision controllable via input parameter**
5. **Use `std::setw()` for column alignment**

## 8. Existing Good Examples

| File | Location | Strengths |
|------|----------|-----------|
| `chgs1.cube` | `tests/tests_basic_nao_multik/scf_out_chg_tau/OUT.autotest/` | Short name, spin index convention |
| `doss1.txt` | `tests/tests_basic_nao_multik/scf_out_dos_spin2/OUT.autotest/` | Clear header with metadata |
| `eig_occ.txt` | Same as above | Clear block structure for spin/k-point |
| `mulliken.txt` | `tests/tests_basic_nao_multik/scf_out_mul/OUT.autotest/` | Clear atom separators |

## 9. Review Process

For new output formats:

1. Check if similar output already exists - reuse format if possible
2. Follow this specification
3. Add documentation in `docs/advanced/output_files/`
4. Submit PR with output sample for review

## 10. Summary

| Aspect | Requirement |
|--------|-------------|
| Directory | All outputs in `OUT.{suffix}/` |
| File name | **Short (3-8 chars)**, lowercase, physical quantity prefix |
| Extensions | `.txt`, `.dat`, `.csr`, `.cube` |
| Basis suffix | `_pw` or `_nao` for basis-specific outputs |
| Spin index | `s1`, `s2`, `s3`, `s4` (SOC), `s12` (non-collinear) |
| Numbering | Start from 1, not 0 |
| Header | `#` comments with meaning, units, source module |
| Data | **Compact: 6-8 values per line**, space-separated |
| Precision | Controllable via input parameter |
| Volume | Reasonable file size, avoid excessive output |

**Remember: ABACUS outputs should present a unified, professional interface to users.**
