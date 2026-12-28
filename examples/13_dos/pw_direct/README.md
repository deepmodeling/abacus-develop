# Experimental Direct PW PDOS

Run the prototype ABACUS executable here, then:

```sh
OMP_NUM_THREADS=1 /path/to/abacus_pw_omp
python3 plot_pdos.py OUT.Si_pw_pdos --output Si_pw_pdos.png
```

The script checks the native array schemas and energy grid before drawing
species/shell contributions. The Direct sum may exceed TDOS because orbitals overlap. `--atoms 1 2`, `--species Si`, `--window -10 10` and
`--check-only` select atoms, species, the plotted energy range or validation.
For `nspin 2`, spin down is mirrored for display; files contain positive DOS.
NumPy and Matplotlib are required; no other plotting package is used.

The 30 Ry cutoff and 4x4x4 mesh are a demonstration. Converge the PW cutoff,
k mesh, number of empty bands, broadening and atomic projector basis before
interpreting a material's spectrum. See
[the design and limitations](../../../docs/advanced/elec_properties/pw_pdos.md).

The example uses `pdos_method direct` and `out_dos 2`, producing the same
`dos.npy` / `pdos.npy` schemas as LCAO. The plotting script accepts either
basis. Supply `--fermi <eV>` from the running log to shift the energy origin.
For text, use `out_dos 1 [precision]`: outputs are `doss1.txt` and `pdoss1.txt`,
with spin 2 files for a collinear magnetic calculation. Zetas are summed.
The Direct PDOS sum can exceed total DOS; it is not a spilling measure.
