# Fe 3d + U demonstration

This two-atom collinear test uses U(d) = 4 eV, a 30 Ry PW cutoff and a
2x1x1 full k mesh. The `.orb` file supplies all s/p/d/f projection channels.
Use an MPI build of ABACUS because the existing DFT+U implementation requires it.

```sh
OMP_NUM_THREADS=1 mpiexec -n 2 /path/to/abacus_pw_para
python3 ../plot_pdos.py OUT.autotest --output Fe_pw_dftu_pdos.png --window -10 10
```

The plot contains both positive input spin spectra and mirrors spin 2 for display.
Converge the cell, magnetic state, cutoff, k mesh and projector basis for a
material calculation. See the parent example and the PW PDOS design document
for the distinction between Lowdin PDOS and the Hubbard occupation matrix.
