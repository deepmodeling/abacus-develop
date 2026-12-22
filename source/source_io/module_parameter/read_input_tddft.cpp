#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/constants.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_xc/general_exx_info.h"

#include <algorithm>
#include <cctype>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>

namespace ModuleIO
{

void ReadInput::item_rt_tddft()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("td_orthonormal");
        item.domain.set_choices({"cholesky", "lowdin", "newton_schulz", "none"});
        item.annotation = "orthonormalization method for PW real-time propagation";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "String";
        item.description = R"(Orthonormalize each propagated wavefunction before constructing its density. With the wavefunctions as columns of $\boldsymbol{\Psi}$, define the Gram matrix $\boldsymbol{S}=\boldsymbol{\Psi}^{\dagger}\boldsymbol{\Psi}$ and apply $\boldsymbol{\Psi}\leftarrow\boldsymbol{\Psi}\boldsymbol{C}$.
* `cholesky`: Cholesky orthonormalization. Factor $\boldsymbol{S}=\boldsymbol{R}^{\dagger}\boldsymbol{R}$ with upper-triangular $\boldsymbol{R}$ and use $\boldsymbol{C}=\boldsymbol{R}^{-1}$.
* `lowdin`: Löwdin symmetric orthonormalization. Compute $\boldsymbol{C}=\boldsymbol{S}^{-1/2}$ by eigendecomposition.
* `newton_schulz`: Newton-Schulz iteration for a Gram matrix close to the identity. Starting from $\boldsymbol{C}_0=\boldsymbol{I}$, approximate $\boldsymbol{S}^{-1/2}$ using $\boldsymbol{C}_{j+1}=\boldsymbol{C}_j(3\boldsymbol{I}-\boldsymbol{S}\boldsymbol{C}_j^2)/2$.
* `none`: Disable orthonormalization.

[NOTE] Orthonormalization is applied after each wavefunction propagation. With orthonormalization enabled, the propagated Gram matrix must differ from the identity by at most `1e-6` (single precision) or `1e-12` (double precision) per element; unsuccessful corrections stop the calculation. Wavefunctions within this tolerance are left unchanged. Nonfinite or nonpositive orbital norms are rejected even with `none`.)";
        item.default_value = "cholesky";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw");
        read_sync_string(input.td_orthonormal);
        this->add_item(item);
    }
    {
        Input_Item item("td_out_stat");
        item.annotation = "output PW real-time conservation diagnostics";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Boolean";
        item.description = R"(Write wavefunction and density electron counts, their changes from the initial state, and orthogonality errors before and after correction to the running log after each electronic evolution step. Orthogonality errors are omitted when `td_orthonormal=none`.

The file `OUT.{suffix}/td_energy.txt` records the electronic step, time in fs, and the following energies in Rydberg:

* `potential`: Energy supplied to MD before adding ionic kinetic energy, $E_{\mathrm{potential}}=F-E_{\mathrm{e,field}}-E_{\mathrm{ion,field}}+E_{\mathrm{vel}}$.
* `total`: Total energy excluding scalar external-field coupling, $E_{\mathrm{total}}=E_{\mathrm{potential}}+K_{\mathrm{ion}}$.
* `total_field`: Total energy including scalar external-field coupling, $E_{\mathrm{total,field}}=E_{\mathrm{total}}+E_{\mathrm{e,field}}+E_{\mathrm{ion,field}}$.
* `ionic_kinetic`: Ionic kinetic energy, $K_{\mathrm{ion}}=\frac12\sum_I M_I|\boldsymbol{v}_I|^2$.
* `velocity_corr`: Energy correction from traveling pseudopotentials, $E_{\mathrm{vel}}=-\sum_I\boldsymbol{v}_I\cdot\boldsymbol{\Pi}_I$.
* `smearing`: Signed smearing contribution, $E_{\mathrm{sm}}$, already included in `potential`, `total`, and `total_field`.
* `electronic_field`: Electronic scalar-field energy, $E_{\mathrm{e,field}}=\int_\Omega\rho(\boldsymbol{r},t)V_{\mathrm{ext}}(\boldsymbol{r},t)\,\mathrm{d}\boldsymbol{r}$.
* `ionic_field`: Ionic scalar-field energy, $E_{\mathrm{ion,field}}=-\sum_I Z_I V_{\mathrm{ext}}(\boldsymbol{R}_I,t)$.

The energies use the generalized Kohn-Sham free-energy functional $F$, including electronic and ionic scalar-field coupling and the smearing contribution. Here $M_I$ and $\boldsymbol{v}_I$ are the ionic mass and velocity, and $\boldsymbol{\Pi}_I=\partial F/\partial\boldsymbol{v}_I$. With `td_nl_motion=false`, `velocity_corr` is zero.

For Fermi-Dirac smearing, $E_{\mathrm{sm}}=-T_{\mathrm{e}}S$ is the electronic entropy term; other smearing methods use their corresponding generalized entropy contribution.

Here $\rho$, $Z_I$, and $\boldsymbol{R}_I$ denote the electron number density, ionic valence charge, and ionic position. The electron's external scalar potential energy is $V_{\mathrm{ext}}(\boldsymbol{r},t)=e\boldsymbol{E}(t)\cdot\boldsymbol{r}$ for a uniform field in the length gauge, where $e$ is the positive elementary charge. In the velocity gauge, $V_{\mathrm{ext}}=0$.)";
        item.default_value = "false";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw");
        read_sync_bool(input.td_out_stat);
        this->add_item(item);
    }
    {
        Input_Item item("td_max_halvings");
        const std::string depth_rule = "value>=0 and value<" + std::to_string(std::numeric_limits<int>::digits);
        item.domain.set_rule(depth_rule);
        item.annotation = "maximum depth of PW real-time half-step retries";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Integer";
        item.description = R"(Maximum number of recursive halvings of an electronic propagation interval when self-consistency fails. Zero disables retries. The smallest internal time step is `td_dt / 2^td_max_halvings`.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw");
        read_sync_int(input.td_max_halvings);
        this->add_item(item);
    }
    {
        Input_Item item("td_scf_nmax");
        item.domain.set_rule("value>=2");
        item.annotation = "SCF iteration limit per real-time propagation attempt";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = "Maximum number of electronic self-consistency iterations per real-time propagation interval in PW and LCAO calculations. This parameter is independent of `scf_nmax`.";
        item.default_value = "100";
        item.unit = "";
        item.set_availability("esolver_type==tddft");
        read_sync_int(input.td_scf_nmax);
        this->add_item(item);
    }
    {
        Input_Item item("td_out_mag");
        item.domain.set_choices({"voronoi", "onsite", "none"});
        item.annotation = "RT-TDDFT spinor magnetic moment output";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "String";
        item.description = R"(Write total and atomic magnetic moments to `mag_tot.txt` and `mag_atom.txt` at every step.
* `voronoi`: Integrate magnetization over periodic nearest-atom regions, including vacuum.
* `onsite`: Project onto the smoothed single-zeta numerical atomic orbitals. `onsite_radius` controls their cutoff.
* `none`: Disable these two files.

Total moments always come from the magnetization density. Atomic onsite moments need not sum to the total. Moments follow the ABACUS Pauli convention in Bohr magnetons.)";
        item.default_value = "voronoi";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and nspin==4");
        read_sync_string(input.td_out_mag);
        this->add_item(item);
    }
    {
        Input_Item item("td_out_torque");
        item.annotation = "output PW spin angular momentum torques";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Boolean";
        item.description = R"(Write total exchange-correlation and SOC torques to `torque_tot.txt` and the atomic SOC contributions to `torque_atom.txt` at every step. In Hartree atomic units,

$$\boldsymbol{\tau}_{\mathrm{xc}}=\mathrm{i}\sum_{n\boldsymbol{k}}f_{n\boldsymbol{k}}\Braket{\psi_{n\boldsymbol{k}}|\left[\hat{V}_{\mathrm{xc}},\hat{\boldsymbol{S}}\right]|\psi_{n\boldsymbol{k}}},$$

$$\boldsymbol{\tau}_{\mathrm{SOC}}=\mathrm{i}\sum_{n\boldsymbol{k}}f_{n\boldsymbol{k}}\Braket{\psi_{n\boldsymbol{k}}|\left[\hat{V}_{\mathrm{SOC}},\hat{\boldsymbol{S}}\right]|\psi_{n\boldsymbol{k}}}.$$

Here $\hat{\boldsymbol{S}}=\boldsymbol{\sigma}/2$, with $\boldsymbol{\sigma}$ the Pauli matrices, and $f_{n\boldsymbol{k}}$ includes occupations and k-point weights. $\hat{V}_{\mathrm{xc}}$ is the spin-dependent exchange-correlation potential, and $\hat{V}_{\mathrm{SOC}}$ is the SOC part of the nonlocal pseudopotential.

The torques describe changes in spin angular momentum $\boldsymbol{S}=\boldsymbol{M}/2$, where $\boldsymbol{M}$ follows the ABACUS Pauli convention. Atomic SOC contributions use the corresponding atomic pseudopotential terms.)";
        item.default_value = "false";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and nspin==4");
        read_sync_bool(input.td_out_torque);
        this->add_item(item);
    }
    {
        Input_Item item("td_out_spincur");
        item.annotation = "output PW spin angular momentum current";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Boolean";
        item.description = R"(Write the nine macroscopic spin angular momentum current components to `spincur_tot.txt` at every step. In Hartree atomic units,

$$J_i^a=\frac{1}{2\Omega}\sum_{n\boldsymbol{k}}f_{n\boldsymbol{k}}\Braket{\psi_{n\boldsymbol{k}}|\left\{\hat{v}_i,\hat{S}_a\right\}|\psi_{n\boldsymbol{k}}},\qquad \hat{S}_a=\frac{\sigma_a}{2}.$$

Here $\Omega$ is the cell volume, $f_{n\boldsymbol{k}}$ includes occupations and k-point weights, $\sigma_a$ is a Pauli matrix, and $\hat{v}_i$ is the velocity operator including the nonlocal pseudopotential contribution.

Components are ordered $xx,xy,xz,yx,yy,yz,zx,zy,zz$, with flow direction first and spin polarization second.)";
        item.default_value = "false";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and nspin==4");
        read_sync_bool(input.td_out_spincur);
        this->add_item(item);
    }
    {
        Input_Item item("lin_solver");
        item.domain.set_choices({"bicgstab", "cgs", "gmres"});
        item.annotation = "linear solver for real-time propagation";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "String";
        item.description = R"(Iterative linear solver used for PW real-time propagation.
* `bicgstab`: Biconjugate gradient stabilized (BiCGSTAB) method.
* `cgs`: Conjugate gradient squared (CGS) method.
* `gmres`: Restarted generalized minimal residual (GMRES) method, controlled by `lin_gmres_restart`.

The initial ground-state diagonalization is controlled by `ks_solver`.)";
        item.default_value = "gmres";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==0");
        read_sync_string(input.lin_solver);
        this->add_item(item);
    }
    {
        Input_Item item("lin_precond");
        item.domain.set_choices({"kinetic", "kinetic_recycle", "kinetic_subspace", "none"});
        item.annotation = "right preconditioner for PW real-time propagation";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "String";
        item.description = R"(Right preconditioner used by PW real-time linear solvers. The Crank-Nicolson operator is $\boldsymbol{L}=\boldsymbol{I}+\mathrm{i}\Delta t\,\boldsymbol{H}/2$, with the propagation Hamiltonian $\boldsymbol{H}$ in Hartree and time step $\Delta t$ in atomic units. Below, $\boldsymbol{M}^{-1}$ denotes the inverse preconditioner and $\boldsymbol{D}$ the kinetic diagonal inverse.
* `kinetic`: Apply $\boldsymbol{M}^{-1}=\boldsymbol{D}$, with diagonal entries $D_{\boldsymbol{G}\boldsymbol{G}}=(1+\mathrm{i}\Delta t\,T_{\boldsymbol{G}}/2)^{-1}$, where $T_{\boldsymbol{G}}=\lVert\boldsymbol{k}+\boldsymbol{G}+\boldsymbol{A}_{\mathrm{mid}}\rVert^2/2$ is the kinetic energy in Hartree. In the velocity gauge, $\boldsymbol{A}_{\mathrm{mid}}=(\boldsymbol{A}_n+\boldsymbol{A}_{n+1})/2$ is the propagation vector potential in Hartree atomic units; in the length gauge, set $\boldsymbol{A}_{\mathrm{mid}}=\boldsymbol{0}$.
* `kinetic_recycle`: Apply $\boldsymbol{M}^{-1}=\boldsymbol{D}+(\boldsymbol{Z}_{\mathrm{hist}}-\boldsymbol{D}\boldsymbol{W}_{\mathrm{hist}})\boldsymbol{W}_{\mathrm{hist}}^{\dagger}$, where $\boldsymbol{Z}_{\mathrm{hist}}$ and $\boldsymbol{W}_{\mathrm{hist}}$ are paired response directions and approximate operator images from the preceding successful solve at the same k point, with $\boldsymbol{W}_{\mathrm{hist}}^{\dagger}\boldsymbol{W}_{\mathrm{hist}}\approx\boldsymbol{I}$. The images belong to the historical solve, not necessarily the current $\boldsymbol{L}$. Falls back to `kinetic` when no reliable history is available.
* `kinetic_subspace`: Apply $\boldsymbol{M}^{-1}=\boldsymbol{D}+(\boldsymbol{U}-\boldsymbol{D}\boldsymbol{L}\boldsymbol{U})(\boldsymbol{U}^{\dagger}\boldsymbol{L}\boldsymbol{U})^{-1}\boldsymbol{U}^{\dagger}$, where the columns of $\boldsymbol{U}$ are the previous-time wavefunctions defining the coarse subspace.
* `none`: Disable preconditioning.

Preconditioning changes the convergence rate, while `lin_thr` still controls the residual of the original equation.)";
        item.default_value = "kinetic_recycle";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==0");
        read_sync_string(input.lin_precond);
        this->add_item(item);
    }
    {
        Input_Item item("lin_thr");
        item.domain.set_rule("value>=0");
        item.annotation = "residual tolerance of the linear solver";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Real";
        item.description = R"(Nonnegative finite residual tolerance for each band in a PW real-time Crank-Nicolson solve $\boldsymbol{L}\boldsymbol{x}=\boldsymbol{b}$, with residual $\boldsymbol{r}=\boldsymbol{b}-\boldsymbol{L}\boldsymbol{x}$. A value of `0` selects $\tau=\max(10^{-10},100\epsilon)$, where $\epsilon$ is machine epsilon for the wavefunction precision. This gives a tolerance of approximately $1.19209\times10^{-5}$ in single precision and $10^{-10}$ in double precision. A positive value specifies $\tau$ directly.
* `bicgstab` and `gmres`: Require $\lVert\boldsymbol{r}\rVert\leqslant\tau\max(1,\lVert\boldsymbol{b}\rVert)$.
* `cgs`: Require $\lVert\boldsymbol{r}\rVert\leqslant\tau\lVert\boldsymbol{b}\rVert$ for nonzero $\boldsymbol{b}$, or $\lVert\boldsymbol{r}\rVert\leqslant\tau$ for zero $\boldsymbol{b}$.

All methods check the residual at the end of the linear solve, before orthonormalization. GMRES can use explicit residual reconstruction with periodic independent checks when `lin_reconstruct` is enabled. Subsequent orthonormalization uses a separate orthogonality tolerance and does not guarantee that the corrected wavefunctions satisfy the same linear residual tolerance.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==0");
        read_sync_double(input.lin_thr);
        this->add_item(item);
    }
    {
        Input_Item item("lin_maxiter");
        item.domain.set_rule("value>0");
        item.annotation = "maximum iterations per linear solve";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Integer";
        item.description = "Positive maximum number of iterations for each PW real-time linear solve. Failure to converge stops the calculation. Initial-state self-consistency uses `scf_nmax`; real-time self-consistency uses `td_scf_nmax`.";
        item.default_value = "500";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==0");
        read_sync_int(input.lin_maxiter);
        this->add_item(item);
    }
    {
        Input_Item item("lin_gmres_restart");
        item.domain.set_rule("value>0");
        item.annotation = "Arnoldi dimension of restarted GMRES";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Integer";
        item.description = "Positive maximum Arnoldi dimension per GMRES cycle. `lin_maxiter` limits the total iterations across all cycles.";
        item.default_value = "20";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==0 and lin_solver==gmres");
        read_sync_int(input.lin_gmres_restart);
        this->add_item(item);
    }
    {
        Input_Item item("td_cn_init");
        item.annotation = "CN subspace initial guess and residual reuse";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Boolean";
        item.description = R"(Project the Crank-Nicolson equation $\boldsymbol{L}\boldsymbol{x}=\boldsymbol{b}$ onto the previous-time wavefunction subspace to initialize the first propagation solve of each time step. With those wavefunctions as the columns of $\boldsymbol{U}$, the projected initial guess is $\boldsymbol{x}_0=\boldsymbol{U}(\boldsymbol{U}^{\dagger}\boldsymbol{L}\boldsymbol{U})^{-1}\boldsymbol{U}^{\dagger}\boldsymbol{b}$. Evaluate and reuse the initial residual $\boldsymbol{r}_0=\boldsymbol{b}-\boldsymbol{L}\boldsymbol{x}_0$ using the stored subspace operator images $\boldsymbol{L}\boldsymbol{U}$, without an additional Hamiltonian application. Available with all linear solvers and preconditioners; later self-consistency iterations retain their current wavefunction guess.)";
        item.default_value = "true";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==0");
        read_sync_bool(input.td_cn_init);
        this->add_item(item);
    }
    {
        Input_Item item("lin_reconstruct");
        item.annotation = "explicit GMRES residual reconstruction";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Boolean";
        item.description = R"(Reconstruct the GMRES residual for $\boldsymbol{L}\boldsymbol{x}=\boldsymbol{b}$ as $\boldsymbol{r}=\boldsymbol{r}_0-(\boldsymbol{L}\boldsymbol{Z})\boldsymbol{y}$ for the update $\boldsymbol{x}=\boldsymbol{x}_0+\boldsymbol{Z}\boldsymbol{y}$, where $\boldsymbol{r}_0=\boldsymbol{b}-\boldsymbol{L}\boldsymbol{x}_0$ is the initial residual, $\boldsymbol{Z}$ contains the current preconditioned search directions, and $\boldsymbol{y}$ contains their update coefficients. Reusing the stored, unmodified operator images $\boldsymbol{L}\boldsymbol{Z}$ reduces Hamiltonian applications.

Use an internal tolerance of 0.8 times the effective `lin_thr` and independently verify the first solve at each k point and every 16 solves thereafter, with additional independent checks when needed. Failed reconstruction checks trigger a true-residual restart within `lin_maxiter`.

Only effective for `lin_solver=gmres`; ignored otherwise.)";
        item.default_value = "true";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==0 and lin_solver==gmres");
        read_sync_bool(input.lin_reconstruct);
        this->add_item(item);
    }
    {
        Input_Item item("estep_per_md");
        item.domain.set_rule("value>0");
        item.annotation = "steps of force change";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = "The number of electronic propagation steps between two ionic steps.";
        item.default_value = "1";
        item.unit = "";
        item.set_availability("esolver_type==tddft");
        read_sync_int(input.estep_per_md);
        this->add_item(item);
    }
    // real time TDDFT
    {
        Input_Item item("td_dt");
        item.domain.set_rule("value>0");
        item.domain.set_active_when("esolver_type==tddft");
        item.annotation = "time step for evolving wavefunction";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Real";
        item.description = R"(The time step used for electronic propagation. If `td_dt` is not specified, it is set to `md_dt / estep_per_md`. If `td_dt` is specified explicitly, `md_dt` is reset to `td_dt * estep_per_md`.)";
        item.default_value = "md_dt / estep_per_md";
        item.unit = "fs";
        item.set_availability("esolver_type==tddft");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.esolver_type == "tddft" && para.input.td_dt == -1.0)
            {
                GlobalV::ofs_running << "td_dt don't exist, set td_dt with md_dt" << std::endl;
                para.input.td_dt = para.input.mdp.md_dt / para.input.estep_per_md;
            }
        };
        read_sync_double(input.td_dt);
        this->add_item(item);
    }
    {
        Input_Item item("td_edm");
        item.domain.set_choices({"0", "1"});
        item.annotation = "the method to calculate the energy density matrix";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Integer";
        item.description = R"(Method used to calculate the energy-density matrix for the overlap contribution to forces in LCAO RT-TDDFT.
* `0`: Use $\mathrm{EDM}_{\boldsymbol{k}}=\frac{1}{2}\left(S_{\boldsymbol{k}}^{-1}H_{\boldsymbol{k}}\rho_{\boldsymbol{k}}+\rho_{\boldsymbol{k}}H_{\boldsymbol{k}}S_{\boldsymbol{k}}^{-1}\right)$.
* `1`: Use the ground-state eigenvalue-weighted expression $\mathrm{EDM}_{\mu\nu,\boldsymbol{k}}=\sum_i w_{i\boldsymbol{k}}\epsilon_{i\boldsymbol{k}}C_{\mu i,\boldsymbol{k}}C_{\nu i,\boldsymbol{k}}^*$. This expression is deprecated for RT-TDDFT and is generally not valid when the propagated wave functions are not Hamiltonian eigenstates.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==lcao");
        read_sync_int(input.td_edm);
        this->add_item(item);
    }
    {
        Input_Item item("td_print_eij");
        item.annotation = "print eij or not";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Real";
        item.description = R"(Controls output of the propagated-state Hamiltonian matrix elements $E_{ij}=\Braket{\psi_i | \hat{H} | \psi_j}$ to the running log. The printed band indices $i$ and $j$ are global indices. Both the threshold and the printed matrix elements are in Ry.
* $\lt 0$: Disable the output.
* $\geqslant 0$: Print an element when either $\left|\operatorname{Re}E_{ij}\right|$ or $\left|\operatorname{Im}E_{ij}\right|$ is greater than or equal to `td_print_eij`.)";
        item.default_value = "-1";
        item.unit = "Ry";
        item.set_availability("esolver_type==tddft");
        read_sync_double(input.td_print_eij);
        this->add_item(item);
    }
    {
        Input_Item item("td_propagator");
        item.domain.set_choices({"0", "1", "2", "3"});
        item.domain.add_requirement("esolver_type==tddft and basis_type==pw", "td_propagator in [0, 2]");
        item.domain.add_requirement("esolver_type==tddft and basis_type==lcao and device==gpu", "td_propagator==0");
        item.annotation = "method of propagator";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(Method used to propagate the electronic states. The formulas below use Hartree atomic units, with $\Delta t$ denoting the electronic propagation time step and $S$ the LCAO overlap matrix. The Hamiltonian $H$ and overlap matrix $S$ are evaluated as required by each approximation.

For a plane-wave (PW) basis:
* `0`: Crank-Nicolson, $\left[I+\mathrm{i}H\Delta t/2\right]\psi(t+\Delta t)=\left[I-\mathrm{i}H\Delta t/2\right]\psi(t)$. The linear system uses the same midpoint Hamiltonian on both sides.
* `2`: Enforced time-reversal symmetry (ETRS), $U(t+\Delta t,t)=\exp\left[-\mathrm{i}H(t+\Delta t)\Delta t/2\right]\exp\left[-\mathrm{i}H(t)\Delta t/2\right]$. Select the exponential algorithm with `td_exp_method`.

For a nonorthogonal LCAO basis:
* `0`: Crank-Nicolson, $U=\left[S+\mathrm{i}H\Delta t/2\right]^{-1}\left[S-\mathrm{i}H\Delta t/2\right]$. The evolution matrix is constructed explicitly and applied to the wavefunctions.
* `1`: Fourth-order Taylor approximation to the exponential. With $\mathcal{A}=-\mathrm{i}S^{-1}H\Delta t$, $U=I+\mathcal{A}+\mathcal{A}^2/2+\mathcal{A}^3/6+\mathcal{A}^4/24$.
* `2`: Enforced time-reversal symmetry (ETRS), $U(t+\Delta t,t)=\exp\left[-\mathrm{i}S^{-1}H(t+\Delta t)\Delta t/2\right]\exp\left[-\mathrm{i}S^{-1}H(t)\Delta t/2\right]$. Each exponential uses the fourth-order Taylor approximation from method `1` with a half time step.
* `3`: Crank-Nicolson, $\left[S+\mathrm{i}H\Delta t/2\right]\psi(t+\Delta t)=\left[S-\mathrm{i}H\Delta t/2\right]\psi(t)$. The linear system is solved directly.

[NOTE] PW supports methods `0` and `2` on CPU and GPU. LCAO supports methods `0` through `3` on CPU and only method `0` on GPU.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==tddft");
        read_sync_int(input.propagator);
        this->add_item(item);
    }
    {
        Input_Item item("td_exp_method");
        item.domain.set_choices({"lanczos", "taylor"});
        item.annotation = "exponential algorithm for PW ETRS";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "String";
        item.description = R"(Algorithm used to evaluate $\exp(-\mathrm{i}\tau\boldsymbol{H})\boldsymbol{\psi}$ for Enforced time-reversal symmetry (ETRS) propagation with a plane-wave basis. The Hamiltonian $\boldsymbol{H}$ is held fixed over the evolution interval $\tau$. The formulas below use Hartree atomic units.
* `lanczos`: Adaptive Lanczos approximation with automatic reorthogonalization when needed. The estimated error relative to the input wavefunction norm is controlled by `td_exp_thr`, and the maximum Krylov dimension by `td_exp_krylov_dim`. The half-step and full-step predictor share a Krylov basis. If the error target cannot be met within the maximum dimension, the frozen-Hamiltonian interval is subdivided internally.
* `taylor`: Fixed-order Taylor approximation, $\exp(-\mathrm{i}\tau\boldsymbol{H})\boldsymbol{\psi}\approx\sum_{k=0}^{p}(-\mathrm{i}\tau\boldsymbol{H})^k\boldsymbol{\psi}/k!$, where the order $p$ is specified by `td_exp_order`.)";
        item.default_value = "lanczos";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==2");
        read_sync_string(input.td_exp_method);
        this->add_item(item);
    }
    {
        Input_Item item("td_exp_order");
        item.domain.set_rule("value>=2");
        item.annotation = "Taylor polynomial order for PW ETRS";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Integer";
        item.description = "Taylor polynomial order $p$ used by `td_exp_method=taylor`. Must be an integer of at least 2.";
        item.default_value = "4";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==2 and td_exp_method==taylor");
        read_sync_int(input.td_exp_order);
        this->add_item(item);
    }
    {
        Input_Item item("td_exp_thr");
        item.domain.set_rule("value>=0");
        item.annotation = "relative exponential error target for PW Lanczos";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Real";
        item.description = R"(Target for the estimated error in each Lanczos exponential calculation, relative to the input wavefunction norm. Must be nonnegative and finite. Zero selects $\max(10^{-10},100\epsilon)$, where $\epsilon$ is machine epsilon for the wavefunction precision, giving `1e-10` in double precision and approximately `1.19209e-5` in single precision. A positive value specifies the target directly.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==2 and td_exp_method==lanczos");
        read_sync_double(input.td_exp_thr);
        this->add_item(item);
    }
    {
        Input_Item item("td_exp_krylov_dim");
        item.domain.set_rule("value>=2");
        item.annotation = "maximum Lanczos dimension for PW ETRS";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Integer";
        item.description = "Maximum number of Krylov basis vectors used in each Lanczos exponential calculation. Must be an integer of at least 2. Larger values increase wavefunction storage and orthogonalization work.";
        item.default_value = "32";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_propagator==2 and td_exp_method==lanczos");
        read_sync_int(input.td_exp_krylov_dim);
        this->add_item(item);
    }
    {
        Input_Item item("td_nl_motion");
        item.annotation = "atomic velocity dependence of PW nonlocal pseudopotentials";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Boolean";
        item.description = R"(Controls traveling pseudopotentials, which introduce nuclear velocity dependence into norm-conserving nonlocal pseudopotentials in PW RT-TDDFT.

* `True`: Include the nuclear velocity phase in electronic propagation, the nuclear velocity derivative force and effective inertia in instantaneous ionic acceleration, and the corresponding material-energy correction.
* `False`: Use position-dependent pseudopotentials without nuclear velocity dependence.

This setting applies in both length and velocity gauges, as well as without an external field. In velocity gauge, `td_vg_nl` controls the electromagnetic coupling separately.

See M. Stengel, M. Royo, and E. Artacho, Phys. Rev. Lett. 136, 196401 (2026), for more information.)";
        item.default_value = "True";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw");
        read_sync_bool(input.td_nl_motion);
        this->add_item(item);
    }
    {
        Input_Item item("td_vg_nl");
        item.annotation = "nonlocal electromagnetic coupling in PW velocity gauge";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Integer";
        item.domain.set_choices({"0", "1", "2"});
        item.description = R"(Controls the vector-potential coupling of the nonlocal pseudopotential in PW RT-TDDFT, $\hat{V}_{\mathrm{NL}}^{\boldsymbol{A}}(t)=\mathrm{e}^{-\mathrm{i}\boldsymbol{A}(t)\cdot\boldsymbol{r}}\hat{V}_{\mathrm{NL}}\mathrm{e}^{\mathrm{i}\boldsymbol{A}(t)\cdot\boldsymbol{r}}$, which shifts the projector momentum argument by $\boldsymbol{A}(t)$.

* `0`: Omit the shift in both the Hamiltonian and the ionic position force.
* `1`: Include the shift in the Hamiltonian and omit it in the ionic position force.
* `2`: Include the shift in both, giving the complete electromagnetic coupling.)";
        item.default_value = "2";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_stype==1");
        read_sync_int(input.td_vg_nl);
        this->add_item(item);
    }
    {
        Input_Item item("td_vext");
        item.set_availability("esolver_type==tddft and init_vecpot==false");
        item.annotation = "add extern potential or not";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Controls the analytic time-dependent electric field or periodic dipole sources. With `init_vecpot=True`, the external field is supplied through the vector-potential file, independently of `td_vext`.
* `True`: Enable the analytic electric field or dipole sources.
* `False`: Disable the analytic electric field or dipole sources.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.td_vext);
        this->add_item(item);
    }
    {
        Input_Item item("td_vext_dire");
        item.set_availability("esolver_type==tddft and init_vecpot==false");
        item.annotation = "extern potential direction";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Integer";
        item.description = R"(Specifies the Cartesian electric-field direction for `td_stype=0`, `1`, or `2`, and the source dipole-moment direction for `td_stype=3`, when `td_vext` is enabled. Supply one direction per `td_ttype` entry, in input order. Repeated directions are allowed, and source contributions are added. For example, `td_vext_dire 1 2` assigns the first electric field or dipole moment to Cartesian x and the second to Cartesian y.
* `1`: Cartesian x.
* `2`: Cartesian y.
* `3`: Cartesian z.)";
        item.default_value = "1";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_vext_dire);
        };
        sync_intvec(input.td_vext_dire, para.input.td_vext_dire.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("td_stype");
        item.domain.set_choices({"0", "1", "2", "3"});
        item.domain.add_requirement("esolver_type==tddft and basis_type==pw", "td_stype in [0, 1, 3]");
        item.set_availability("esolver_type==tddft");
        item.annotation = "type of electric field in space domain";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(Spatial coupling of the external field, including the gauge used with a vector-potential file.
* `0`: Length gauge, available for PW and LCAO.
* `1`: Velocity gauge, available for PW and LCAO.
* `2`: Hybrid gauge, available only for LCAO. See J. Chem. Theory Comput. 2025, 21, 3335-3341 for more information.
* `3`: Three-dimensionally periodic Gaussian dipoles, available for PW and LCAO. Supply one Cartesian position triplet and one width per `td_ttype` entry. `td_dipole_moment` supplies the signed moment in e*Bohr for each component along `td_vext_dire`.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.td_stype);
        this->add_item(item);
    }
    {
        Input_Item item("td_dipole_position");
        item.annotation = "periodic dipole positions";
        item.description = R"(One Cartesian x y z position triplet in Bohr per entry in the full `td_ttype` list, in input order. Translating a source by a lattice vector gives the same potential.)";
        sync_doublevec(input.td_dipole_position, para.input.td_dipole_position.size(), 0.0);
        add_td_real_item(item, &Input_para::td_dipole_position, "empty", "Bohr", "esolver_type==tddft and td_stype==3");
    }
    {
        Input_Item item("td_dipole_width");
        item.annotation = "periodic dipole widths";
        item.description = R"(One finite, strictly positive Gaussian standard deviation in Bohr per entry in the full `td_ttype` list, in input order.)";
        sync_doublevec(input.td_dipole_width, para.input.td_dipole_width.size(), 0.0);
        add_td_real_item(item, &Input_para::td_dipole_width, "empty", "Bohr", "esolver_type==tddft and td_stype==3");
    }
    {
        Input_Item item("td_efield_amp");
        item.annotation = "electric-field amplitude of each component";
        item.description = "For analytic fields (`init_vecpot=false`), supply one signed electric-field coefficient per entry in the full `td_ttype` list, in input order. "
                           "If omitted, every component uses `0.25` V/Angstrom.";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.inp.td_stype == 3 || para.inp.init_vecpot)
            {
                para.input.td_efield_amp.clear();
            }
            else if (!item.is_read())
            {
                para.input.td_efield_amp.assign(para.inp.td_ttype.size(), 0.25);
            }
        };
        sync_doublevec(input.td_efield_amp, para.input.td_efield_amp.size(), 0.0);
        add_td_real_item(item, &Input_para::td_efield_amp, "0.25", "V/Angstrom",
                         "esolver_type==tddft and init_vecpot==false and td_stype in [0, 1, 2]");
    }
    {
        Input_Item item("td_dipole_moment");
        item.annotation = "source dipole moment of each component";
        item.description = "For `td_stype=3`, supply one signed source dipole-moment coefficient per entry in the full `td_ttype` list, in input order. "
                           "Multiply this coefficient by the dimensionless time waveform to obtain the instantaneous moment.";
        item.reset_value = [](const Input_Item&, Parameter& para) {
            if (para.inp.td_stype != 3)
            {
                para.input.td_dipole_moment.clear();
            }
        };
        sync_doublevec(input.td_dipole_moment, para.input.td_dipole_moment.size(), 0.0);
        add_td_real_item(item, &Input_para::td_dipole_moment, "empty", "e*Bohr", "esolver_type==tddft and td_stype==3");
    }
    {
        Input_Item item("td_ttype");
        item.set_availability("esolver_type==tddft and init_vecpot==false");
        item.annotation = "time waveform of each external source";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Integer";
        item.description = R"(Select one time waveform per component, in the same order as `td_vext_dire`. Waveform-specific parameters follow the occurrence order of that waveform type. For example, `td_ttype 0 4 0` uses three amplitude coefficients, two Gaussian frequencies, and one supersine frequency.

For component $s$, let $w_s(t)$ be its dimensionless waveform. For `td_stype=0`, `1`, or `2`, the electric field is $E_s(t)=E_{s,0}w_s(t)$, where `td_efield_amp` supplies $E_{s,0}$ in V/Angstrom. For `td_stype=3`, the source dipole moment is $p_s(t)=p_{s,0}w_s(t)$, where `td_dipole_moment` supplies $p_{s,0}$ in e*Bohr along `td_vext_dire`.

The formulas below omit the component index $s$. An ordinary frequency $f$ gives $\omega=2\pi f$; $\Delta t$ is the electronic time step, and a step index $n$ gives the time $n\Delta t$.
* `0`: Gaussian. $w(t)=\cos[\omega(t-t_0)+\varphi]\exp[-(t-t_0)^2/(2\sigma^2)]$, with $t_0=\mathtt{td\_gauss\_t0}\Delta t$.
* `1`: Trapezoid. $w(t)=g(t)\cos(\omega t+\varphi)$, with $t_1,t_2,t_3$ given by `td_trape_t1`, `td_trape_t2`, `td_trape_t3` times $\Delta t$. The envelope is $t/t_1$ for $0\leqslant t\lt t_1$, one for $t_1\leqslant t\lt t_2$, $(t_3-t)/(t_3-t_2)$ for $t_2\leqslant t\lt t_3$, and zero otherwise.
* `2`: Trigonometric. $w(t)=\cos(\omega_1t+\varphi_1)\sin^2(\omega_2t+\varphi_2)$.
* `3`: Heaviside. At electronic step $n$, $w=1$ for $n\lt \mathtt{td\_heavi\_t0}$ and $w=0$ otherwise.
* `4`: Supersine. The pulse boundaries are $t_{\mathrm{s}}=\mathtt{td\_supsine\_tstart}\Delta t$ and $t_{\mathrm{e}}=\mathtt{td\_supsine\_tend}\Delta t$; `default` inherits `td_tstart` and `td_tend`, respectively. Define $u=(t-t_{\mathrm{s}})/(t_{\mathrm{e}}-t_{\mathrm{s}})$ and $\theta=\omega[t-(t_{\mathrm{s}}+t_{\mathrm{e}})/2]+\varphi$. Inside the pulse, $g(t)=[\sin(\pi u)]^{(\pi/\sigma)|u-1/2|}$ and $w(t)=g(t)\cos\theta+\dot g(t)\sin\theta/\omega$, where $\dot g$ is the time derivative of $g$. The waveform is zero at both boundaries and outside the pulse.

For an electric field with supersine shape, the analytic vector potential along the selected direction is $A(t)=-E_0g(t)\sin\theta/\omega$ in Hartree atomic units, with $E=-\partial A/\partial t$.)";
        item.default_value = "0";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_ttype);
        };
        sync_intvec(input.td_ttype, para.input.td_ttype.size(), 0);
        item.check_value = [](const Input_Item&, const Parameter& para) { check_td_efield_parameters(para.inp); };
        this->add_item(item);
    }
    {
        Input_Item item("td_tstart");
        item.set_availability("esolver_type==tddft and init_vecpot==false");
        item.annotation = " number of steps where electric field starts";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(First active electronic-step index of the analytic electric-field or dipole-source waveforms. Index $n$ corresponds to time $n\Delta t$, where $\Delta t=\mathtt{td\_dt}$. The interval from `td_tstart` through `td_tend` includes both endpoints. In velocity and hybrid gauges, each active index $n$ selects the integration interval $[n\Delta t,(n+1)\Delta t]$; its result is used at the next endpoint. Applies when `init_vecpot=False`.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.td_tstart);
        this->add_item(item);
    }
    {
        Input_Item item("td_tend");
        item.set_availability("esolver_type==tddft and init_vecpot==false");
        item.annotation = "number of steps where electric field ends";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(Last active electronic-step index of the analytic electric-field or dipole-source waveforms, using the time convention defined by `td_tstart`. The interval includes both endpoints. In velocity and hybrid gauges, the last selected integration interval is $[\mathtt{td\_tend}\Delta t,(\mathtt{td\_tend}+1)\Delta t]$. Applies when `init_vecpot=False`.)";
        item.default_value = "1000";
        item.unit = "";
        read_sync_int(input.td_tend);
        this->add_item(item);
    }
    {
        Input_Item item("td_lcut1");
        item.annotation = "cut1 of interval in length gauge";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Real";
        item.description = R"(Lower fractional-coordinate cutoff for the spatial modulation used in the length gauge. The default pair `td_lcut1=0.0`, `td_lcut2=1.0` gives a linear potential throughout the cell, with a jump at the periodic boundary. Let $c_1=\mathtt{td\_lcut1}$, $c_2=\mathtt{td\_lcut2}$, $D=c_2-c_1$, and $G=c_1+1-c_2$. For $G\gt 0$, the field factor is $\eta(x)=1$ when $c_1\leqslant x\lt c_2$ and $\eta(x)=-D/G$ elsewhere.)";
        item.default_value = "0.0";
        item.unit = "";
        read_sync_double(input.td_lcut1);
        this->add_item(item);
    }
    {
        Input_Item item("td_lcut2");
        item.annotation = "cut2 of interval in length gauge";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Real";
        item.description = R"(Upper fractional-coordinate cutoff for the spatial modulation used in the length gauge. See `td_lcut1` for the field profile.)";
        item.default_value = "1.0";
        item.unit = "";
        read_sync_double(input.td_lcut2);
        this->add_item(item);
    }
    {
        Input_Item item("td_gauss_freq");
        item.annotation = "frequency (freq) of Gauss type electric field";
        item.description = R"(Ordinary frequency $f$ in the Gaussian-pulse formula, with $\omega=2\pi f$. Supply exactly one value for each `td_ttype 0` occurrence, in occurrence order.)";
        sync_doublevec(input.td_gauss_freq, para.input.td_gauss_freq.size(), 0.0);
        add_td_real_item(item, &Input_para::td_gauss_freq, "22.13", "1/fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 0");
    }
    {
        Input_Item item("td_gauss_phase");
        item.annotation = "phase of Gauss type electric field";
        item.description = R"(Carrier phase $\varphi$ in the Gaussian-pulse formula. Supply exactly one value for each `td_ttype 0` occurrence, in occurrence order.)";
        sync_doublevec(input.td_gauss_phase, para.input.td_gauss_phase.size(), 0.0);
        add_td_real_item(item, &Input_para::td_gauss_phase, "0.0", "rad",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 0");
    }
    {
        Input_Item item("td_gauss_sigma");
        item.annotation = "sigma of Gauss type electric field";
        item.description = R"(Nonzero standard deviation $\sigma$ of the Gaussian envelope. Supply exactly one value for each `td_ttype 0` occurrence, in occurrence order.)";
        sync_doublevec(input.td_gauss_sigma, para.input.td_gauss_sigma.size(), 0.0);
        add_td_real_item(item, &Input_para::td_gauss_sigma, "30.0", "fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 0");
    }
    {
        Input_Item item("td_gauss_t0");
        item.annotation = "step number of time center (t0) of Gauss type electric field";
        item.description = R"(Electronic-step position of the Gaussian center, which defines $t_0=\mathtt{td\_gauss\_t0}\Delta t$. Supply exactly one value for each `td_ttype 0` occurrence, in occurrence order.)";
        sync_doublevec(input.td_gauss_t0, para.input.td_gauss_t0.size(), 0.0);
        add_td_real_item(item, &Input_para::td_gauss_t0, "100", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 0");
    }
    {
        Input_Item item("td_trape_freq");
        item.annotation = "frequency of Trapezoid type electric field";
        item.description = R"(Ordinary carrier frequency $f$ in the trapezoid-pulse formula, with $\omega=2\pi f$. Supply exactly one value for each `td_ttype 1` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trape_freq, para.input.td_trape_freq.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trape_freq, "1.60", "1/fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 1");
    }
    {
        Input_Item item("td_trape_phase");
        item.annotation = "phase of Trapezoid type electric field";
        item.description = R"(Carrier phase $\varphi$ in the trapezoid-pulse formula. Supply exactly one value for each `td_ttype 1` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trape_phase, para.input.td_trape_phase.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trape_phase, "0.0", "rad",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 1");
    }
    {
        Input_Item item("td_trape_t1");
        item.annotation = "t1 of Trapezoid type electric field";
        item.description = R"(Electronic step defining the end of the linear rise, $t_1=\mathtt{td\_trape\_t1}\Delta t$. The value must be a nonnegative integer; integer-valued real inputs such as `2.0` are accepted. Each field must satisfy $\mathtt{td\_trape\_t1}\leqslant\mathtt{td\_trape\_t2}\leqslant\mathtt{td\_trape\_t3}$. Supply exactly one value for each `td_ttype 1` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trape_t1, para.input.td_trape_t1.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trape_t1, "1875", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 1");
    }
    {
        Input_Item item("td_trape_t2");
        item.annotation = "t2 of Trapezoid type electric field";
        item.description = R"(Electronic step defining the end of the plateau, $t_2=\mathtt{td\_trape\_t2}\Delta t$. The value must be a nonnegative integer; integer-valued real inputs such as `2.0` are accepted. Each field must satisfy $\mathtt{td\_trape\_t1}\leqslant\mathtt{td\_trape\_t2}\leqslant\mathtt{td\_trape\_t3}$. Supply exactly one value for each `td_ttype 1` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trape_t2, para.input.td_trape_t2.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trape_t2, "5625", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 1");
    }
    {
        Input_Item item("td_trape_t3");
        item.annotation = "t3 of Trapezoid type electric field";
        item.description = R"(Electronic step defining the end of the linear fall, $t_3=\mathtt{td\_trape\_t3}\Delta t$. The value must be a nonnegative integer; integer-valued real inputs such as `2.0` are accepted. Each field must satisfy $\mathtt{td\_trape\_t1}\leqslant\mathtt{td\_trape\_t2}\leqslant\mathtt{td\_trape\_t3}$. Supply exactly one value for each `td_ttype 1` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trape_t3, para.input.td_trape_t3.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trape_t3, "7500", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 1");
    }
    {
        Input_Item item("td_trigo_freq1");
        item.annotation = "frequency 1 of Trigonometric type electric field";
        item.description = R"(First ordinary frequency $f_1$ in the trigonometric-pulse formula, with $\omega_1=2\pi f_1$. Supply exactly one value for each `td_ttype 2` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trigo_freq1, para.input.td_trigo_freq1.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trigo_freq1, "1.164656", "1/fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 2");
    }
    {
        Input_Item item("td_trigo_freq2");
        item.annotation = "frequency 2 of Trigonometric type electric field";
        item.description = R"(Second ordinary frequency $f_2$ in the trigonometric-pulse formula, with $\omega_2=2\pi f_2$. Supply exactly one value for each `td_ttype 2` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trigo_freq2, para.input.td_trigo_freq2.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trigo_freq2, "0.029116", "1/fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 2");
    }
    {
        Input_Item item("td_trigo_phase1");
        item.annotation = "phase 1 of Trigonometric type electric field";
        item.description = R"(Carrier phase $\varphi_1$ in the cosine factor of the trigonometric-pulse formula. Supply exactly one value for each `td_ttype 2` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trigo_phase1, para.input.td_trigo_phase1.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trigo_phase1, "0.0", "rad",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 2");
    }
    {
        Input_Item item("td_trigo_phase2");
        item.annotation = "phase 2 of Trigonometric type electric field";
        item.description = R"(Envelope phase $\varphi_2$ in the sine-squared factor of the trigonometric-pulse formula. Supply exactly one value for each `td_ttype 2` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trigo_phase2, para.input.td_trigo_phase2.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trigo_phase2, "0.0", "rad",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 2");
    }
    {
        Input_Item item("td_heavi_t0");
        item.annotation = "t0 of Heaviside type electric field";
        item.description = R"(Electronic switch step $n_0$ in the Heaviside-pulse definition. The dimensionless waveform is $w=1$ for $n\lt n_0$ and $w=0$ for $n\geqslant n_0$. The active interval is bounded by `td_tstart` and `td_tend`. Supply exactly one value for each `td_ttype 3` occurrence, in occurrence order.)";
        sync_doublevec(input.td_heavi_t0, para.input.td_heavi_t0.size(), 0.0);
        add_td_real_item(item, &Input_para::td_heavi_t0, "100", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 3");
    }
    {
        Input_Item item("td_supsine_freq");
        item.annotation = "carrier frequency of the supersine pulse";
        item.description = R"(Nonzero ordinary carrier frequency $f$ of each supersine pulse, with $\omega=2\pi f$. Supply exactly one value for each `td_ttype 4` occurrence, in occurrence order.)";
        sync_doublevec(input.td_supsine_freq, para.input.td_supsine_freq.size(), 0.0);
        add_td_real_item(item, &Input_para::td_supsine_freq, "0.18737028625", "1/fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 4");
    }
    {
        Input_Item item("td_supsine_phase");
        item.annotation = "carrier phase at the center of the supersine pulse";
        item.description = R"(Waveform carrier phase $\varphi$ at the center of each supersine envelope. A value of `0` places a cosine carrier maximum at the envelope center. Supply exactly one value for each `td_ttype 4` occurrence, in occurrence order.)";
        sync_doublevec(input.td_supsine_phase, para.input.td_supsine_phase.size(), 0.0);
        add_td_real_item(item, &Input_para::td_supsine_phase, "0.0", "rad",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 4");
    }
    {
        Input_Item item("td_supsine_sigma");
        item.annotation = "shape parameter of the supersine envelope";
        item.description = R"(Dimensionless shape parameter $\sigma$ of each supersine envelope. It must satisfy $0\lt\sigma\lt\pi/2$ so that the waveform approaches zero at the pulse boundaries. Supply exactly one value for each `td_ttype 4` occurrence, in occurrence order.)";
        sync_doublevec(input.td_supsine_sigma, para.input.td_supsine_sigma.size(), 0.0);
        add_td_real_item(item, &Input_para::td_supsine_sigma, "0.75", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 4");
    }
    {
        Input_Item item("td_supsine_tstart");
        item.annotation = "start boundary step of the supersine pulse";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of String";
        item.description = R"(Integer electronic step at the left, exactly zero boundary of each supersine pulse, defining $t_{\mathrm{s}}=\mathtt{td\_supsine\_tstart}\Delta t$. Supply exactly one integer or `default` token for each `td_ttype 4` occurrence, in occurrence order; each `default` token inherits `td_tstart`. The complete pulse support must lie inside the inclusive global `td_tstart` to `td_tend` interval.)";
        item.default_value = "default";
        item.unit = "";
        item.set_availability("esolver_type==tddft and init_vecpot==false and td_ttype contains 4");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            std::vector<std::string> tokens = item.is_read() ? item.str_values : std::vector<std::string>(1, "default");
            const std::string default_token = "default";
            const std::string start_step = std::to_string(para.input.td_tstart);
            std::replace(tokens.begin(), tokens.end(), default_token, start_step);
            parse_expression(tokens, para.input.td_supsine_tstart);
        };
        item.get_final_value = [](Input_Item& item, const Parameter&) {
            item.final_value << (item.is_read() ? longstring(item.str_values) : "default");
        };
        add_intvec_bcast(input.td_supsine_tstart, para.input.td_supsine_tstart.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("td_supsine_tend");
        item.annotation = "end boundary step of the supersine pulse";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of String";
        item.description = R"(Integer electronic step at the right, exactly zero boundary of each supersine pulse, defining $t_{\mathrm{e}}=\mathtt{td\_supsine\_tend}\Delta t$. Supply exactly one integer or `default` token for each `td_ttype 4` occurrence, in occurrence order; each `default` token inherits `td_tend`. The complete pulse support must lie inside the inclusive global `td_tstart` to `td_tend` interval.)";
        item.default_value = "default";
        item.unit = "";
        item.set_availability("esolver_type==tddft and init_vecpot==false and td_ttype contains 4");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            std::vector<std::string> tokens = item.is_read() ? item.str_values : std::vector<std::string>(1, "default");
            const std::string default_token = "default";
            const std::string end_step = std::to_string(para.input.td_tend);
            std::replace(tokens.begin(), tokens.end(), default_token, end_step);
            parse_expression(tokens, para.input.td_supsine_tend);
        };
        item.get_final_value = [](Input_Item& item, const Parameter&) {
            item.final_value << (item.is_read() ? longstring(item.str_values) : "default");
        };
        add_intvec_bcast(input.td_supsine_tend, para.input.td_supsine_tend.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("init_vecpot");
        item.domain.add_requirement("init_vecpot==true",
                                    "esolver_type==tddft and td_stype in [1, 2]");
        item.annotation = "read endpoint vector potentials from file";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Selects the source of the vector potential $\boldsymbol{A}$. The input file `vector_pot.txt` is read from the calculation working directory. Each non-comment line contains four columns: an integer label followed by $A_x$, $A_y$, and $A_z$ in Hartree atomic units. Rows are read in order; labels are not used for lookup. The first row corresponds to time zero, and subsequent rows are separated by `td_dt`. After the last row, $\boldsymbol{A}$ remains constant.

The file takes precedence over analytic waveforms, independently of `td_vext`, `td_tstart`, and `td_tend`.
* `True`: Read the vector potential from file.
* `False`: Obtain the vector potential from the configured analytic electric field.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==tddft");
        read_sync_bool(input.init_vecpot);
        this->add_item(item);
    }
    {
        Input_Item item("ocp");
        item.annotation = "change occupation or not";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Controls fixed band occupations. In PW RT-TDDFT and calculations other than LCAO RT-TDDFT, fixed values from `ocp_set` are applied during electronic-state setup. PW real-time propagation preserves these initial occupations. In LCAO RT-TDDFT, the initial ground-state SCF determines occupations normally, and fixed values are applied during the subsequent real-time propagation steps.
* `True`: Use the fixed occupations specified by `ocp_set` at the stage described above.
* `False`: Determine occupations normally; real-time propagation preserves the initial SCF occupations.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.ocp);
        this->add_item(item);
    }
    {
        Input_Item item("ocp_set");
        item.set_availability("ocp==true");
        item.annotation = "set occupation";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "String";
        item.description = R"(Fixed occupation weights used when `ocp` is `true`. Values are assigned in band order for each k-point, following k-point order. In PW RT-TDDFT and other calculations outside LCAO RT-TDDFT, this array is applied during electronic-state setup. PW propagation preserves these occupations. In LCAO RT-TDDFT, the initial ground-state SCF uses its normally determined occupations, and this array is applied only during subsequent real-time propagation steps. The repetition syntax `N*x` expands to `N` copies of `x`.
* Example: `1 10*1 0 1` expands to 13 values, with the 12th value equal to `0` and all other values equal to `1`.
* After expansion, provide one block of `nbands` values for each k-point. If `nspin` is `2`, provide all k-point blocks for spin up followed by all k-point blocks for spin down; otherwise, provide one block per k-point.
* The sum of all weights must equal `nelec`; otherwise the calculation terminates with an error.)";
        item.default_value = "None";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.ocp_kb);
        };
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            if(item.is_read())
            {
                item.final_value.str(longstring(item.str_values));
            }
        };
        add_doublevec_bcast(input.ocp_kb, para.input.ocp_kb.size(), 0.0);
        this->add_item(item);
    }
}
} // namespace ModuleIO
