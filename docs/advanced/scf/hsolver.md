# Solving the Hamiltonian

## Explicit Diagonalization

Method of explicit solving KS-equation can be chosen by variable "ks_solver" in INPUT file.

When "basis_type = pw", `ks_solver` can be:
* `dav_subspace` (default): the block Davidson diagonalization method without explicit orthogonalization, the most efficient choice for most cases. The dimension of its workspace is controlled by `pw_diag_ndim` (which can be set to 2 to reduce memory usage), and the subspace diagonalization backend can be selected by `diag_subspace` (0: LAPACK, 1: GenELPA, 2: ScaLAPACK).
* `cg`: the band-by-band conjugate gradient method.
* `dav`: the block Davidson method with explicit orthogonalization.
* `lobpcg`: the locally optimal block preconditioned conjugate gradient method, available on both CPU and GPU.
* `bpcg`: the block-parallel conjugate gradient method supporting band parallelization (`bndpar`), typically exhibiting higher acceleration in a GPU environment; currently under testing and not recommended for production use.
* `ppcg`: the projection preconditioned conjugate-gradient method for CPU and CUDA plane-wave calculations, including SCF and NSCF. Stochastic DFT (`esolver_type = sdft`) and other GPU backends are not supported.

For PPCG, `pw_diag_ndim` sets the block size and `ppcg_rr_step` sets the Rayleigh–Ritz interval (default 1). Larger intervals schedule full Rayleigh–Ritz solves less often, but convergence can take more iterations. Check accuracy and total runtime when tuning this setting. Use `dav_subspace` or `cg` when performance is the priority. PPCG has been slower in the tested cases.

PPCG checks the residual of every returned state and verifies that the states are orthonormal with respect to the overlap operator S. If the states lose orthonormality, PPCG can use up to two remaining iterations to correct them by Cholesky orthogonalization or a new Rayleigh–Ritz solve. The calculation stops if these checks fail or the solver cannot converge within `pw_diag_nmax`.

When "basis_type = lcao", `ks_solver` can be `genelpa`, `elpa`, `scalapack_gvx`, `cusolver`, `cusolvermp`, `pexsi` or `lapack`. The default is chosen automatically according to the compilation options and the `device` setting: `cusolver` on GPU builds, `genelpa` when compiled with ELPA, `scalapack_gvx` for MPI builds without ELPA, and `lapack` for serial builds. The setting of `genelpa` is based on ELPA (EIGENVALUE SOLVERS FOR PETAFLOP APPLICATIONS) (https://elpa.mpcdf.mpg.de/) and the kernel is auto choosed by GENELPA(https://github.com/pplab/GenELPA), usually faster than the setting of "scalapack_gvx", which is based on ScaLAPACK(Scalable Linear Algebra PACKage)

## Stochasic DFT
We support stochastic DFT calculation (SDFT) or mixed stochastic-deterministic DFT (MDFT) with plane-wave basis [[Phys. Rev. B 106, 125132 (2022)](https://doi.org/10.1103/PhysRevB.106.125132)]. Different from traditional KSDFT with the explicit diagonalization method, SDFT and MDFT calculate physical quantities with trace of the corresponding operators. The advantages of SDFT and MDFT compared to the traditional KSDFT are the ability to simulate larger sizes and higher temperatures. In our package, SDFT and MDFT can be used by setting the `esolver_type` parameter to `sdft` for SCF calculations or MD calculations. To start with, you can refer to two [examples](https://github.com/deepmodeling/abacus-develop/tree/develop/examples/23_sdft) and an explanation of the [input variables](../input_files/input-main.md#electronic-structure-sdft).

When we have a hamiltonian, the electronic density can be calculated with:

$\rho(\mathbf{r})={\rm Tr}[f(\hat{H})\ket{\mathbf{r}}\bra{\mathbf{r}}]$,

where the Fermi-Dirac function $f(\hat{H})=\frac{1}{1+\exp(\frac{\hat{H}-\mu}{kT})}$ and it can be calculated with the Chebyshev expansion. Here we only support the "fd" or "fermi-dirac" `smearing_method`, the parameter `smearing_sigma` is equal the temperature $T$ (in Ry) and `nche_sto` represents the order of the expansion.

For physical quantities represented by operator $\hat{O}$, SDFT calculates its trace with:

${\rm Tr}[\hat{O}]=\sum_{i=1}^{N_\chi}{\bra{\chi_i}\hat{O}\ket{\chi_i}}$,

while MDFT calculates the trace as:

${\rm Tr}[\hat{O}]=\sum_{n=1}^{N_\phi}{\bra{\phi_n}\hat{O}\ket{\phi_n}}+\sum_{i=1}^{N_\chi}{\bra{\tilde \chi_i}\hat{O}\ket{\tilde \chi_i}}$,

where $\{\ket{\tilde\chi_i}\}$ are obtaiend by projecting stochastic orbitals onto the subspace orthogonal to KS orbitals $\{\phi_n\}$:

$\ket{\tilde\chi_i}=\ket{\chi_i}-\sum_{n=1}^{N_\phi}\braket{\phi_n|\chi_i}\ket{\phi_n}$.

Here the number of KS orbitals $N_\phi$ is controlled by the parameter `nbands` while the number of stochastic orbitals $N_\chi$ is controlled by `nbands_sto`.

Besides, although SDFT does not diagonalize the hamiltonian, it can also caluclate DOS and electronic conductivities with parameters `out_dos` and `cal_cond` separately.
