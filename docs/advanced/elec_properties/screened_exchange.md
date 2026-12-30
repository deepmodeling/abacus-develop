# Screened exchange with atomic orbitals

For LCAO calculations, `exx_method libri` is the default. Use `exx_method rirs` for short-range exact exchange on atom-centred grids with MPI. Use `device cpu` for the OpenMP and BLAS/LAPACK implementation or `device gpu` for CUDA. CUDA builds support both devices. It supports `scf`, `relax` and `cell-relax` with `nspin 1` or collinear `nspin 2`, fractional occupations, one k-point pool, one band group and a Gamma-centred grid. The two spin channels share a fit built from their average semilocal density. Each exchange matrix uses only its own spin density.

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

For an orbital cutoff radius R, the shared point radius is 0.70 R, 0.82 R or 0.84 R for `fast`, `normal` and `tight`, respectively. The outer eleventh of this support is tapered smoothly. Neighbouring centres retain full weight through 0.33, 0.33 or 0.39 times the sum of the two orbital radii. For a pair of compact, densely occupied species this fraction is at least 0.40. The centre weight decays to zero over a further 2% of the full-weight range. These lengths depend only on the species and orbital files.

CUDA evaluates and differentiates the partition and the tabulated NAOs through angular momentum 5. Each integration shell feeds its orbital values directly into the GPU projection. MPI ranks on the same node share read-only fitting coefficients for the current geometry.

Analytic derivatives hold the density metric and fit support fixed in the rotating atomic frame. Independent SCF runs at displaced geometries rebuild both, which can affect finite differences. Converge forces against the interpolation and quadrature settings for the system of interest.

## References

- J. Heyd, G. E. Scuseria and M. Ernzerhof, [Hybrid functionals based on a screened Coulomb potential](https://doi.org/10.1063/1.1564060), J. Chem. Phys. **118**, 8207 (2003), [erratum](https://doi.org/10.1063/1.2204597) (2006).
- P. Lin, X. Ren and L. He, [Accuracy of Localized Resolution of the Identity in Periodic Hybrid Functional Calculations with Numerical Atomic Orbitals](https://doi.org/10.1021/acs.jpclett.0c00481), J. Phys. Chem. Lett. **11**, 3082 (2020).
- I. Duchemin and X. Blase, [Separable resolution-of-the-identity with all-electron Gaussian bases: Application to cubic-scaling RPA](https://doi.org/10.1063/1.5090605), J. Chem. Phys. **150**, 174120 (2019).
- F. A. Delesma, M. Leucke, D. Golze and P. Rinke, [Benchmarking the accuracy of the separable resolution of the identity approach for correlated methods in the numeric atom-centered orbitals framework](https://doi.org/10.1063/5.0184406), J. Chem. Phys. **160**, 024118 (2024).
- R. Tyagi, M. Graml and J. Wilhelm, [Low-Scaling G0W0 with Real-Space Resolution of the Identity for Thousands of Atoms](https://doi.org/10.48550/arXiv.2612.18643), arXiv:2612.18643 (2026).
- A. D. Becke, [A multicenter numerical integration scheme for polyatomic molecules](https://doi.org/10.1063/1.454033), J. Chem. Phys. **88**, 2547 (1988).
- V. I. Lebedev and D. N. Laikov, A quadrature formula for the sphere of the 131st algebraic order of accuracy, Dokl. Math. **59**, 477 (1999).
