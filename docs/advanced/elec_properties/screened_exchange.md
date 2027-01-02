# Screened exchange with atomic orbitals

For LCAO calculations, `exx_method libri` is the default. Use `exx_method rirs` for short-range exact exchange on atom-centred grids with MPI. Use `device cpu` for the OpenMP and BLAS/LAPACK implementation or `device gpu` for CUDA. CUDA builds support both devices. RI-RS supports `scf`, `relax` and `cell-relax` with `nspin 1` or collinear `nspin 2` and fractional occupations. The two spin channels share a fit built from their average semilocal density. Each exchange matrix uses only its own spin density.

Use a Gamma-centred grid with `kpar 1` and `bndpar 1`, including for LCAO solvers that use temporary k-point pools during diagonalization. RI-RS defaults to `symmetry 0` to retain time reversal. Use `symmetry -1` for the full grid. With explicit `symmetry 1`, RI-RS stops if crystal symmetry reduces the grid because the orbital density matrices of the omitted k-points are needed. A single Gamma point is supported with either spin setting.

Select a screened hybrid such as `dft_functional hse` or the equivalent Libxc `HYB_GGA_XC_HSE06`. If the pseudopotential specifies HSE, you can omit `dft_functional`. For CWP22, set `dft_functional cwp22` explicitly. RI-RS requires one positive `exx_erfc_alpha` and one positive `exx_erfc_omega` in inverse bohr, with no full-range exchange. For HSE the defaults are 0.25 and 0.11, respectively.

Use `exx_method libri` for `init_exx file`, `out_hsr`, `out_mat_exx`, `out_mat_exxk`, `out_mat_xc`, `out_mat_xc2`, `out_eband`, `out_ri_cv` or `out_unshrinked_v`.

For example, add the following settings to an LCAO input for HSE06.

```text
dft_functional        hse
device                gpu
nspin                 1
exx_method            rirs
exx_separate_loop     0
exx_rirs_alpha        16
exx_rirs_precision    normal
exx_rirs_gpu_cache_mb 128
```

The first semilocal SCF supplies a density metric for local fits of orbital products. A radial Green function and spherical quadrature represent the screened Coulomb interaction. The fits and their supports are rebuilt at each new geometry. Set `exx_separate_loop 0` to update the exchange matrix at each hybrid iteration, or `1` to hold it fixed during an inner SCF.

- `exx_rirs_alpha` sets the number of interpolation points per orbital. Check forces and stress by increasing this positive integer, for example from 16 to 20 or 24.
- `exx_rirs_precision` selects the atomic quadrature and fitting neighbourhood. Start with `normal`, use `fast` for exploratory runs and check accuracy with `tight`.
- `exx_rirs_gpu_cache_mb` limits resident interaction blocks in MiB per GPU. Additional blocks stream from host memory. CPU runs keep all blocks in host memory and ignore this setting. The limit excludes workspaces. A value of 0 keeps all blocks resident.

All presets use the same regularized fitting metric $D + 0.003 I$, where $D$ is the spin-averaged semilocal density matrix. The preset sets a common radial step. Each species has its own angular projection limit, estimated from the maximum orbital product degree $2L_{\max}$ and the root-mean-square radial wave number of its numerical atomic orbitals. Inner shells use fewer multipoles.

Every pair in the normalized Becke partition uses the same inverse length $k=1/W$, with $W=2.5$ bohr. For separation $D$ the transition width is $D/\sqrt{1+D^2/W^2}<W$. The angular orders of distant species therefore leave local pair factors unchanged.

For an orbital cutoff radius R, `fast`, `normal` and `tight` share points within 0.70 R, 0.82 R and 0.84 R, respectively, and use up to 770, 974 and 1454 angular points per shell. The outer eleventh of this support is tapered smoothly. Neighbouring centres retain full weight through 0.33, 0.33 or 0.39 times the sum of the two orbital radii, respectively, with a minimum of $5 + 0.225 n$ bohr. Here $n$ is the number of additional angular orders common to both species, from 0 to 3. The centre weight decays to zero over a further 2% of the full-weight range.

CUDA evaluates and differentiates the partition and the tabulated NAOs through angular momentum 5. Each integration shell feeds its orbital values directly into the GPU projection. MPI ranks on the same node share read-only fitting coefficients for the current geometry.

Analytic derivatives include the derivatives of the smooth support weights while holding the density metric and selected row identities fixed in the rotating atomic frame. Independent SCF runs at displaced geometries rebuild the metric and select the rows again, which can affect finite differences. Check force convergence for each system since increasing the point count can change the interpolation sites and increase individual force errors.

## References

- J. Heyd, G. E. Scuseria and M. Ernzerhof, [Hybrid functionals based on a screened Coulomb potential](https://doi.org/10.1063/1.1564060), J. Chem. Phys. **118**, 8207 (2003), [erratum](https://doi.org/10.1063/1.2204597) (2006).
- P. Lin, X. Ren and L. He, [Accuracy of Localized Resolution of the Identity in Periodic Hybrid Functional Calculations with Numerical Atomic Orbitals](https://doi.org/10.1021/acs.jpclett.0c00481), J. Phys. Chem. Lett. **11**, 3082 (2020).
- I. Duchemin and X. Blase, [Separable resolution-of-the-identity with all-electron Gaussian bases: Application to cubic-scaling RPA](https://doi.org/10.1063/1.5090605), J. Chem. Phys. **150**, 174120 (2019).
- F. A. Delesma, M. Leucke, D. Golze and P. Rinke, [Benchmarking the accuracy of the separable resolution of the identity approach for correlated methods in the numeric atom-centered orbitals framework](https://doi.org/10.1063/5.0184406), J. Chem. Phys. **160**, 024118 (2024).
- R. Tyagi, M. Graml and J. Wilhelm, [Low-Scaling G0W0 with Real-Space Resolution of the Identity for Thousands of Atoms](https://doi.org/10.48550/arXiv.2612.18643), arXiv:2612.18643 (2026).
- A. D. Becke, [A multicenter numerical integration scheme for polyatomic molecules](https://doi.org/10.1063/1.454033), J. Chem. Phys. **88**, 2547 (1988).
- V. I. Lebedev and D. N. Laikov, A quadrature formula for the sphere of the 131st algebraic order of accuracy, Dokl. Math. **59**, 477 (1999).
