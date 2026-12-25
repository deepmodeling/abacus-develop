# Extracting Band Structure

For plane-wave screened hybrid calculations, follow the [hybrid NSCF workflow](hybrid_nscf.md), which additionally requires the frozen SCF orbitals and source q mesh.

In ABACUS, in order to obtain the eigenvalues of Hamiltonian, or generally called band structure, examples can be found in [examples/band](https://github.com/deepmodeling/abacus-develop/tree/develop/examples/12_band).
Similar to the [DOS case](https://abacus-rtd.readthedocs.io/en/latest/advanced/elec_properties/dos.html), one first needs to perform a ground-state energy calculation ***with one additional keyword "[out_chg](https://abacus-rtd.readthedocs.io/en/latest/advanced/input_files/input-main.html#out-chg)" in the INPUT file***:

```
out_chg 1
```

With this input parameter, the converged charge density will be output in the files such as `chgs1.cube`, `chgs2.cube`, etc.
Then, one can use the same `STRU` file, pseudopotential files and atomic orbital files (and the local density matrix file occ_mat.txt, or OCC/occ_mat.txt when out_app_flag=2, if DFT+U is used) to do a non-self-consistent (NSCF) calculation. In this example, the potential is constructed from the ground-state charge density from the proceeding calculation. Now the INPUT file is like:

```
INPUT_PARAMETERS
#Parameters (General)
nbands        8
calculation   nscf
basis_type    lcao
read_file_dir ./

#Parameters (Accuracy)
ecutwfc       60
scf_nmax      50
scf_thr       1.0e-9
pw_diag_thr   1.0e-7

#Parameters (File)
init_chg      file
out_band      1
out_proj_band 1

#Parameters (Smearing)
smearing_method gaussian
smearing_sigma  0.02
```

> **Note:** For plane-wave nscf calculations, `scf_thr` does not only govern charge-density convergence — it also sets the diagonalization (eigenvalue) convergence threshold `diag_ethr = 0.1*scf_thr/nelec` (clamped to `[1e-13, 1e-2]`). A loose `scf_thr` can leave the band eigenvalues under-converged (and even make the result depend on the number of MPI processes), so keep it tight (e.g. `1e-9` or smaller) when accurate band structures are needed.

Here is a relevant k-point file KPT (in LINE mode):

```
K_POINTS # keyword for start
6 # number of high symmetry lines
Line # line-mode
0.5 0.0 0.5 20 # X
0.0 0.0 0.0 20 # G
0.5 0.5 0.5 20 # L
0.5 0.25 0.75 20 # W
0.375 0.375 0.75 20 # K
0.0 0.0 0.0 1 # G
```

This means we are using the following k-points:

- 6 k points, here means 6 k points:
  (0.5, 0.0, 0.5) (0.0, 0.0, 0.0) (0.5, 0.5, 0.5) (0.5, 0.25, 0.75) (0.375, 0.375, 0.75) (0.0, 0.0,
  0.0)
- 20/1 number of k points along the segment line, which is constructed by two adjacent k
  points.

Next, run ABACUS and you will see a file named `eigs1.txt` in the output directory. 
Plot it and you will obtain the energy band structure!

If "out_proj_band" set 1, it will also produce the projected band structure in a file called PBAND_1 in xml format.

## Experimental RI-RS virtual bands on the SCF mesh

For a closed-shell LCAO calculation already using adaptive RI-RS, set
`calculation scf`, `exx_separate_loop 1`, fixed occupations and `out_band 1 8`.
Use one CUDA rank with a full Gamma-centered mesh. To compare two virtual
windows, set the following environment variable before launching ABACUS.

```sh
export RIRS_VIRTUAL_BANDS="10 16"
```

After convergence, ABACUS projects RI-V exchange onto the empty orbitals
and prints separate `RIRS_VIRTUAL,B` records on stdout. The last four
columns give the one-based k-point and band indices, the original energy
and the corrected energy in eV. Occupied energies remain in `eig_occ.txt`.
Both `band.txt` and the SCF wavefunctions retain their original values.
This option is off by default and does not generate a new k-point path.

Increase `nbands` to include the full window and nearby degenerate partners.
Check convergence as the window grows, especially for small splittings.
The optional `RIRS_VIRTUAL_RESIDUAL="56 8 16"` adds `B+` records for real
screened Gamma calculations by integrating the low-frequency residual of
the auxiliary fit. The three values specify the FFT side, cutoff in inverse
bohr and number of virtual bands for this extra correction. Converge these
settings independently.

The PBAND_1 file starts with number of atomic orbitals in the system, the text contents of element `<band structure>` is the same as data in the BANDS_1.dat file, such as:

```
<pband>
<nspin>1</nspin>
<norbitals>153</norbitals>
<band_structure nkpoints="96" nbands="50" units="eV">
...

```

The rest of the files arranged in sections, each section with a header such as below:

```
<orbital
 index="                                   1"
 atom_index="                              1"
 species="Si"
 l="                                       0"
 m="                                       0"
 z="                                       1"
>
<data>
...
</data>

```

The shape of text contents of element `<data>` is (Number of k-points, Number of bands)
