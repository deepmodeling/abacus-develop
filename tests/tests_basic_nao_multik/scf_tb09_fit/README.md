# Si TB-mBJ fit regression
This expanded two-atom Si cell (conventional lattice parameter 7.691 Å) limits the
CSR matrices to 21 lattice vectors and tests automatic c, bands and H(R)/S(R)
on a 2 × 2 × 2 mesh. Use the full Si example for physical comparisons.

The regression uses the matched pair in `tests/PP_ORB/tb09_si_fit`. The UPF
includes weighted-fit projectors with zero ionic coupling. The companion
identifies their order and supplies matching radial data. The existing Si
UPFs in `tests/PP_ORB` lack these channels and cannot use this companion.

To regenerate dmrs1_nao.csr, run INPUT.pbe as INPUT with STRU and KPT in a sibling directory (Libxc 5.2.3, two MPI ranks, one thread each) and copy the matrix from OUT.PBE.
