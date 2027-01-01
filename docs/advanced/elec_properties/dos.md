# Calculating DOS and PDOS

## DOS

ABACUS can calculate the density of states (DOS) of the system, and the examples can be found in [examples/dos](https://github.com/deepmodeling/abacus-develop/tree/develop/examples/13_dos).
We first, do a ground-state energy calculation ***with one additional keyword "[out_chg](https://abacus-rtd.readthedocs.io/en/latest/advanced/input_files/input-main.html#out-chg)" in the INPUT file***:

```
out_chg              1
```

this will produce the converged charge density, which is contained in the file chg.cube.
Then, use the same `STRU` file, pseudopotential file and atomic orbital file (and the local density matrix file occ_mat.txt, or OCC/occ_mat.txt when out_app_flag=2, if DFT+U is used) to do a non-self-consistent calculation. In this example, the potential is constructed from the ground-state charge density from the proceeding calculation. Now the INPUT file is like:

```
INPUT_PARAMETERS
#Parameters (General)
suffix Si2_diamond
ntype 1
nbands 8
calculation nscf
basis_type lcao
read_file_dir   ./

#Parameters (Accuracy)
ecutwfc 60
symmetry 1
scf_nmax 50
scf_thr 1.0e-9
pw_diag_thr 1.0e-7

#Parameters (File)
init_chg file
out_dos 1
dos_sigma 0.07
```

Some parameters in the INPUT file are explained:

- calculation

  choose which kind of calculation: scf calculation, nscf calculation, structure relaxation or Molecular Dynamics. Now we need to do one step of nscf calculation.
  Attention: This is a main variable of ABACUS, and for its more information please see the [here](https://abacus-rtd--1282.org.readthedocs.build/en/1282/advanced/input_files/input-main.html#calculation).
- scf_thr

  the charge density convergence threshold. For plane-wave **nscf** calculations it also sets the diagonalization (eigenvalue) convergence threshold `diag_ethr = 0.1*scf_thr/nelec` (clamped to `[1e-13, 1e-2]`); a loose value can leave the eigenvalues under-converged, so use a tight value (e.g. `1e-9`) for accurate DOS. For its more information please see [here](https://abacus-rtd.readthedocs.io/en/latest/advanced/input_files/input-main.html#scf_thr).
- pw_diag_thr

  threshold for the CG method which diagonalizes the Hamiltonian to get eigenvalues and eigen wave functions. If one wants to do nscf calculation, pw_diag_thr needs to be changed to a smaller account, typically smaller than 1.0e-3. Note that this parameter only apply to plane-wave calculations that employ the CG or Davidson method to diagonalize the Hamiltonian. For its more information please see the [here](https://abacus-rtd--1282.org.readthedocs.build/en/1282/advanced/input_files/input-main.html#pw_diag_thr).

  For LCAO calculations, this parameter will be neglected !
- init_chg

  the type of starting density. When doing scf calculation, this variable can be set ”atomic”. When doing nscf calculation, the charge density already exists(eg. in chg.cube), and the variable should be set as ”file”. It means the density will be read from the existing file chg.cube. For its more information please see the [here](https://abacus-rtd--1282.org.readthedocs.build/en/1282/advanced/input_files/input-main.html#init_chg).
- out_dos

  output density of state(DOS). The unit of DOS is `(number of states)/(eV * unitcell)`. For its more information please see the [here](https://abacus-rtd--1282.org.readthedocs.build/en/1282/advanced/input_files/input-main.html#out_dos).
- dos_sigma

  the gaussian smearing parameter(DOS), in unit of eV. For its more information please see the [here](https://abacus-rtd--1282.org.readthedocs.build/en/1282/advanced/input_files/input-main.html#dos_sigma).
- read_file_dir

  the location of electron density file. For its more information please see the [here](https://abacus-rtd--1282.org.readthedocs.build/en/1282/advanced/input_files/input-main.html#read_file_dir).

To have an accurate DOS, one needs to have a denser k-point mesh. For example, the KPT file can be set as:

```
K_POINTS
0
Gamma
8 8 8 0 0 0
```

Run the program, and you will see a file named doss1.txt in the output directory (with `out_app_flag = 2` the name carries a one-based `g{ionic_step}` index, e.g., `doss1g1.txt`). The columns are: energy(eV), dos (number of states in each energy bin), dos_int (integrated DOS), dos_smear(1/eV) (Gaussian-smeared DOS), dos_smear_int (integrated smeared DOS). Plot the file with graphing software, and you'll get the DOS.

The optional second integer of `out_dos` sets the number of decimal places of the numeric columns in `doss{s}.txt` and `pdoss{s}.txt` (default 6); for example, `out_dos 1 4` writes four decimals.

The `dos` column is a raw per-bin histogram, while `dos_smear` is the physically meaningful density of states in 1/eV. The `abacus-plot` tool plots `dos_smear` by default; set `"smearing": false` in its config.json to plot the raw histogram instead, or apply your own smearing to the raw column with `abacus_plot.utils.gaussian_smearing`. For nspin=2, two files (doss1*/doss2*) are written, one per spin channel; the tool pairs them automatically whether you pass either file, a directory, or a list of both files. For nspin=4, a single spinor-summed file is written.

```
#   energy(eV)           dos        dos_int  dos_smear(1/eV)  dos_smear_int
      -5.49311       0.0518133       0.0518133       0.0518133       0.0518133
      -5.48311       0.0641955        0.116009       0.0641955        0.116009
      -5.47311       0.0779299        0.193939       0.0779299        0.193939
      ...
```

## PDOS

PW and LCAO support Direct, Mulliken and symmetric Löwdin projections.
See [PDOS methods and their shared implementation](pw_pdos.md) for definitions,
QE references, limitations and runnable cases. Use `out_dos 3/4` for Direct,
`5/6` for Mulliken, or `7/8` for Löwdin; odd modes write text and even modes
write NumPy. Modes `1/2` preserve LCAO Mulliken and PW total-DOS-only behavior.
All methods use identical file names and schemas. Direct sums may exceed TDOS;
Mulliken weights can be negative. Compare the same projection definition when
comparing PW and LCAO amplitudes.

Along with the DOS files, we also produce the projected density of states (PDOS) in files named pdoss{spin}.txt; with `out_app_flag = 2` a one-based `g{geom}` index is inserted, e.g., pdoss1g1.txt.

The PDOS file uses a plain-text format. Each row corresponds to one energy point and one atom. Columns: energy(eV), atom (1-based), species, then pdos values ordered as s(1), p(3), d(5), f(7), etc. Zeta components are summed, and values below 1e-6 are zeroed out.

```
# Ionic_Step 1
# npoints: 2736
# energy(eV)  atom  species  pdos(1/eV), columns: s(m=0) p(m=0,+1,-1) d(m=0,+1,-1,+2,-2) f(m=0,+1,-1,+2,-2,+3,-3)
  -55.607730    1     Fe    0.000000    0.000000    0.000000    0.000000    0.000000    0.000000    0.000000    0.000000    0.000000
  ...
```

The `# Ionic_Step` line is only present for geometry-optimization (istep) output. Within each angular momentum `l`, the `2l+1` columns follow the magnetic-quantum-number order `m = 0, +1, -1, +2, -2, ...`.

For nspin=2, two files are written (pdoss1* and pdoss2*), one per spin channel. For nspin=4, the two spinor components are summed into a single file. The unit of PDOS is also `(number of states)/(eV * unitcell)`.

### NumPy output

For a single-point PW or LCAO KSDFT SCF or NSCF calculation, set `out_dos 2`
to write total DOS as a NumPy array, together with Mulliken PDOS for LCAO.
Modes `4`, `6` and `8` write Direct, Mulliken and Löwdin PDOS respectively,
with TDOS, for either basis in the same NumPy schema.
Use `out_dos 1` for legacy text output, `3/5/7` for explicit projection text,
or `out_dos 0` (the default) to disable DOS output.
Older releases used `out_dos 2` to request text PDOS.

Total DOS is in `dos.npy`, with one record per energy point. The shared
`energy_eV` field has shape `(npoints,)`. The four spectrum fields,
`dos`, `dos_int`, `dos_smear` and `dos_smear_int`, each have shape
`(npoints, 2)` for `nspin=2` (spin up, then spin down) or `(npoints, 1)`
for `nspin=1` or `4`. All five fields use binary64 and the same units as
the text columns. Projected DOS is in `pdos.npy`.
With `out_app_flag 2`, these files are in the `DOS/` output subdirectory.
For plotting, set `tdosfile` or `pdosfile` in the `abacus-plot` config.
Use an explicit file path when the directory contains both formats.

```python
import numpy as np

total = np.load("dos.npy", mmap_mode="r")
dos_per_eV = total["dos_smear"]
rows = np.load("pdos.npy", mmap_mode="r")
spectrum = rows["pdos"][0]  # (spin channel, energy point), in 1/eV
energy_eV = rows["energy_min_eV"][0] + np.arange(spectrum.shape[1]) * rows["energy_step_eV"][0]
```

Each PDOS row identifies one channel by `atom_index` (one-based), `species`, `l`
and signed `m`. `nspin` is the input spin mode. Modes 1 and 4 store one
spectrum per row, and mode 2 stores spin-up and spin-down. The array uses
binary64 and the same zeta sums and zero threshold as text.
