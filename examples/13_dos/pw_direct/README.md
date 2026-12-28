# Experimental Direct PW PDOS

Run the prototype ABACUS executable here, then:

```sh
OMP_NUM_THREADS=1 /path/to/abacus_pw_omp
python3 plot_pdos.py OUT.Si_pw_pdos --output Si_pw_pdos.png
```

The script checks nonnegative orbital spectra and their sum before drawing
species/shell contributions. The Direct sum may exceed TDOS because orbitals overlap. `--atoms 1 2`, `--species Si`, `--window -10 10` and
`--check-only` select atoms, species, the plotted energy range or validation.
For `nspin 2`, spin down is mirrored for display; files contain positive DOS.
NumPy and Matplotlib are required; no other plotting package is used.

The 30 Ry cutoff and 4x4x4 mesh are a demonstration. Converge the PW cutoff,
k mesh, number of empty bands, broadening and atomic projector basis before
interpreting a material's spectrum. See
[the design and limitations](../../../docs/advanced/elec_properties/pw_pdos.md).
