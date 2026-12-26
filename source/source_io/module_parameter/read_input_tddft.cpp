#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/tool_quit.h"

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
        item.domain.set_choices({"cholesky", "lowdin", "newton_schulz", "none", "normalize"});
        item.domain.add_requirement("esolver_type==tddft and basis_type==pw",
                                    "td_orthonormal in [cholesky, lowdin, newton_schulz, none]");
        item.domain.add_requirement("esolver_type==tddft and basis_type==lcao",
                                    "td_orthonormal in [normalize, lowdin]");
        item.domain.add_requirement("basis_type==lcao and td_orthonormal==lowdin",
                                    "esolver_type==tddft and device==cpu");
        item.annotation = "orthonormalization method for real-time propagation";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "String";
        item.description = R"(LCAO propagation:
* `normalize` (default) normalizes each band separately in the endpoint overlap metric.
* `lowdin` (CPU, MPI) orthonormalizes the fixed occupied set at each k point in that metric, minimizing the occupation-weighted squared change. Equal occupations give symmetric Löwdin orthonormalization. Only occupied columns propagate unless full wavefunctions, band-resolved results or Eij are requested. In that case the remaining columns propagate and are normalized individually. In occupied-only mode excluded bands have zero energy placeholders in the eigenvalue output. Negative occupations are unsupported.

PW propagation (default `cholesky`): Orthonormalize each propagated wavefunction before constructing its density. With the wavefunctions as columns of $\boldsymbol{\Psi}$, define the Gram matrix $\boldsymbol{S}=\boldsymbol{\Psi}^{\dagger}\boldsymbol{\Psi}$ and apply $\boldsymbol{\Psi}\leftarrow\boldsymbol{\Psi}\boldsymbol{C}$.
* `cholesky`: Cholesky orthonormalization. Factor $\boldsymbol{S}=\boldsymbol{R}^{\dagger}\boldsymbol{R}$ with upper-triangular $\boldsymbol{R}$ and use $\boldsymbol{C}=\boldsymbol{R}^{-1}$.
* `lowdin`: Löwdin symmetric orthonormalization. Compute $\boldsymbol{C}=\boldsymbol{S}^{-1/2}$ by eigendecomposition.
* `newton_schulz`: Newton-Schulz iteration for a Gram matrix close to the identity. Starting from $\boldsymbol{C}_0=\boldsymbol{I}$, approximate $\boldsymbol{S}^{-1/2}$ using $\boldsymbol{C}_{j+1}=\boldsymbol{C}_j(3\boldsymbol{I}-\boldsymbol{S}\boldsymbol{C}_j^2)/2$.
* `none`: Disable orthonormalization.

[NOTE] In PW calculations, orthonormalization is applied after each wavefunction propagation. With orthonormalization enabled, the propagated Gram matrix must differ from the identity by at most `1e-6` (single precision) or `1e-12` (double precision) per element; unsuccessful corrections stop the calculation. Wavefunctions within this tolerance are left unchanged. Nonfinite or nonpositive orbital norms are rejected even with `none`.)";
        item.default_value = "cholesky (PW), normalize (LCAO)";
        item.unit = "";
        item.set_availability("esolver_type==tddft");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (!item.is_read() && para.input.esolver_type == "tddft" && para.input.basis_type == "lcao")
            {
                para.input.td_orthonormal = "normalize";
            }
        };
        read_sync_string(input.td_orthonormal);
        this->add_item(item);
    }
    {
        Input_Item item("td_occ_thr");
        item.domain.set_rule("value>=0 and value<1");
        item.annotation = "occupation fraction cutoff for weighted LCAO orthonormalization";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Real";
        item.description = "At the start of RT propagation, set automatic occupations at or below this fraction "
                           "of the k-point weight to zero, without rescaling. Zero keeps all positive occupations. "
                           "Explicit ocp weights are preserved. Use the same setting when restarting.";
        item.default_value = "1e-12";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==lcao and td_orthonormal==lowdin");
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            // INPUT.info includes inactive defaults and must remain readable.
            if (item.is_read() && para.input.td_occ_thr != 1e-12
                && (para.input.basis_type != "lcao" || para.input.td_orthonormal != "lowdin"))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_occ_thr requires LCAO and td_orthonormal lowdin");
            }
        };
        read_sync_double(input.td_occ_thr);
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
}
} // namespace ModuleIO
