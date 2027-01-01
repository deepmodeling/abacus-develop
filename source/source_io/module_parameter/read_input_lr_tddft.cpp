#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_xc/general_exx_info.h"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <functional>

namespace ModuleIO
{

void ReadInput::item_lr_tddft()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("xc_kernel");
        item.annotation = "exchange correlation (XC) kernel for LR-TDDFT";
        item.category = "Linear Response TDDFT";
        item.type = "String";
        item.description = "The exchange-correlation kernel used in the calculation. Currently supported: RPA, LDA, PWLDA, PBE, and the hybrids HF, PBE0, HSE, B3LYP, CAM_PBEH, LC_PBE, LC_WPBE, LRC_WPBE, LRC_WPBEH. A hybrid kernel needs the ground state to use the same functional: the exact-exchange operator $[\\alpha+\\beta\\,\\mathrm{erfc}(\\mu r)]/r$ is built from exx_fock_alpha ($\\alpha$), exx_erfc_alpha ($\\beta$) and exx_erfc_omega ($\\mu$), which are keyed off dft_functional, not off this parameter.";
        item.default_value = "LDA";
        item.unit = "";
        read_sync_string(input.xc_kernel);
        this->add_item(item);
    }
    {
        Input_Item item("lr_init_xc_kernel");
        item.annotation = "The method to initalize the xc kernel";
        item.category = "Linear Response TDDFT";
        item.type = "Vector of String (>=1 values)";
        item.description = R"(The method to initalize the xc kernel.
* "default": Calculate xc kernel from the ground-state charge density.
* "file": Read the xc kernel on grid from the provided files. The following words should be the paths of ".cube" files, where the first 1 (nspin==1) or 3 (nspin==2, namely spin-aa, spin-ab and spin-bb) will be read in. For `nspin=1, lr_target_spin=triplet`, provide three spin-resolved files (aa, ab, bb) as well. The parameter xc_kernel will be invalid. Now only LDA-type kernel is supported as the potential will be calculated by directly multiplying the transition density.
[NOTE] The "file" and "from_charge_file" modes support spectra only. Excited-state forces and relaxation require the consistent ground-state density and its response; externally supplied kernels or frozen densities do not provide these derivatives.
* "from_charge_file": Calculate fxc from the charge density read from the provided files. The following words should be the paths of ".cube" files, where the first nspin files will be read in.)";
        item.default_value = "\"default\"";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            std::vector<std::string>& ifxc = para.input.lr_init_xc_kernel;
            for (int i = 0; i < count; i++) { ifxc.push_back(item.str_values[i]); }
            };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.lr_init_xc_kernel.empty()) { para.input.lr_init_xc_kernel.push_back("default"); }
            };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const Input_para& input = para.input;
            const bool lr = input.esolver_type == "lr" || input.esolver_type == "ks-lr";
            const bool forces = input.cal_force || input.calculation == "relax";
            const bool external_kernel = !input.lr_init_xc_kernel.empty()
                && (input.lr_init_xc_kernel[0] == "file" || input.lr_init_xc_kernel[0] == "from_charge_file");
            if (lr && forces && external_kernel)
            {
                const std::string message = "lr_init_xc_kernel=" + input.lr_init_xc_kernel[0]
                    + " supports spectra only; excited-state forces and relaxation are not supported";
                ModuleBase::WARNING_QUIT("ReadInput", message);
            }
        };
        sync_stringvec(input.lr_init_xc_kernel, para.input.lr_init_xc_kernel.size(), "default");
        this->add_item(item);
    }
    {
        Input_Item item("lr_solver");
        item.annotation = "the eigensolver for LR-TDDFT";
        item.category = "Linear Response TDDFT";
        item.type = "String";
        item.description = R"(The method to solve the Casida equation in LR-TDDFT under Tamm-Dancoff approximation (TDA).
* dav/dav_subspace/cg: Use Davidson, nonorthogonal Davidson or conjugate gradients. For LCAO dav_subspace, pw_diag_nmax limits iterations per attempt on both CPU and GPU. With device=gpu, subspace iterations run on the GPU and LR Hamiltonian applications use host buffers.
* lapack: Construct the full matrix and directly diagonalize with LAPACK.
* spectrum: Calculate absorption spectrum only without solving Casida equation.)";
        item.default_value = "dav";
        item.unit = "";
        read_sync_string(input.lr_solver);
        this->add_item(item);
    }
    {
        Input_Item item("lr_thr");
        item.annotation = "convergence threshold of the LR-TDDFT eigensolver";
        item.category = "Linear Response TDDFT";
        item.type = "Real";
        item.description = "The convergence threshold of iterative diagonalization solver for LR-TDDFT. It is a pure-math number with the same meaning as pw_diag_thr, but since the Casida equation is a one-shot eigenvalue problem, it is also the convergence threshold of LR-TDDFT.";
        item.default_value = "1e-2";
        item.unit = "";
        read_sync_double(input.lr_thr);
        this->add_item(item);
    }
    {
        Input_Item item("nocc");
        item.annotation = "the occupied orbital window ending at HOMO for LR-TDDFT";
        item.category = "Linear Response TDDFT";
        item.type = "Integer";
        item.description = R"(The number of occupied orbitals (up to HOMO) retained in the majority-spin LR-TDDFT window. A positive value selects a shared core prefix to discard from both spin channels; it does not change the ground-state occupations.
* If omitted, non-positive, or larger than the occupied majority-spin channel, all occupied orbitals are used.
* The full occupied window is determined by the effective electron number (including nelec_delta once) and the ground-state spin populations. For nspin=2, the minority-spin window has abs(N_up-N_down) fewer occupied orbitals.

[NOTE] Retain all occupied orbitals for reliable excited-state forces and relaxation: response from omitted occupied orbitals is not restored. For real-Gamma calculations, the force includes the response of a truncated virtual window within the available KS bands, provided the retained/discarded virtual boundary is nondegenerate. This correction does not recover uncomputed KS bands (nbands < NLOCAL) or converge the excitation model with respect to its orbital window. Check window convergence.)";
        item.default_value = "all occupied orbitals";
        item.unit = "";
        read_sync_int(input.nocc);
        // Resolve the occupied window only after effective nelec and KS spin populations are known.
        this->add_item(item);
    }
    {
        Input_Item item("nvirt");
        item.annotation = "the number of virtual orbitals to form the 2-particle basis (nocc + nvirt <= nbands)";
        item.category = "Linear Response TDDFT";
        item.type = "Integer";
        item.description = R"(The number of virtual orbitals (starting from LUMO) used in the LR-TDDFT calculation.

[NOTE] For real-Gamma calculations with all occupied orbitals, analytic forces include the retained/discarded virtual-subspace response without changing the selected truncated excitation energy. The Z equation spans the available KS virtuals. The orbital-energy gap across the retained/discarded virtual boundary must be nonzero: a degenerate boundary is rejected; increase nvirt to include the complete multiplet. The correction does not recover omitted occupied orbitals or uncomputed KS bands. Use nbands = NLOCAL (the AO basis size) to make every AO-supported virtual available. Complex/multi-k force requests with a truncated virtual window are rejected; use the full available virtual window to avoid this restriction. Changing nvirt generally changes energies and forces, so convergence of the excitation window remains necessary, especially before optimization.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.nvirt);
        this->add_item(item);
    }
    // Linear Responce TDDFT
    {
        Input_Item item("lr_nstates");
        item.annotation = "the number of 2-particle states to be solved";
        item.category = "Linear Response TDDFT";
        item.type = "Integer";
        item.description = "The number of 2-particle states to be solved.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.lr_nstates);
        this->add_item(item);
    }
    this->item_lr_nacv();
    {
        Input_Item item("lr_target_state");
        item.annotation = "the initial excited state for geometry relaxation (0-based)";
        item.category = "Linear Response TDDFT";
        item.type = "Integer";
        item.description
            = R"(Initial excited-state index for `calculation = relax`, counted from 0 within the spin channel selected by `lr_target_spin`.

The gradient of the followed state (or its degenerate multiplet selected by `lr_degen_mode`) is computed, since solving the Z-vector equation dominates the cost of an excited-state gradient. It also selects the state whose excitation energy is added to the ground-state total energy, which is the quantity the energy-based relaxation algorithms (`cg`, `bfgs`, `lbfgs`) line-search on.

Ignored outside `calculation = relax`: a single-point run solves and reports the gradients of every state.

[NOTE] This index seeds the first ionic step. Subsequent steps compute cross-geometry AO overlaps and transform them with the saved and current KS orbitals to compare excitation amplitudes in a common occupied/virtual basis. Orbital sign changes and rotations within those subspaces do not change the overlap criterion. Index changes and low overlaps are reported. In JT mode the selected normalized multiplet mixture and its orbital basis become the reference. The projection is not renormalized, so window leakage remains visible. Tracking currently requires a fixed cell and unchanged orbital windows; degeneracy and a state leaving the solved window still limit state identification. Increase `lr_nstates` or reduce the ionic step when the overlap is low.)";
        item.default_value = "0";
        item.unit = "";
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            // The state index only selects a relaxation target; single points report every state.
            if (para.input.calculation != "relax")
            {
                return;
            }
            if (para.input.lr_target_state < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lr_target_state must be >= 0");
            }
            // lr_nstates <= 0 means "all particle-hole pairs"; that count is only known once the
            // ground state has been read, so ESolver_LR::setup_relax_target_() re-checks there
            if (para.input.lr_nstates > 0 && para.input.lr_target_state >= para.input.lr_nstates)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lr_target_state must be < lr_nstates");
            }
        };
        read_sync_int(input.lr_target_state);
        this->add_item(item);
    }
    {
        Input_Item item("lr_degen_thr");
        item.annotation
            = "max excitation-energy spread of a degenerate multiplet whose gradient matrix is computed (Ry); 0 disables";
        item.category = "Linear Response TDDFT";
        item.type = "Real";
        item.description = R"(Excited states whose excitation energies lie within this threshold of each other are treated as one degenerate multiplet, and the full gradient matrix $G^{(A\alpha)}_{kl}=\langle X_k|\partial A/\partial R_{A\alpha}|X_l\rangle$ is computed for it in addition to the per-state gradients. Zero (the default) disables this and leaves the per-state gradients as the only output.

At a $d$-fold degeneracy no single state has a gradient vector: the branch slopes along a displacement $u$ are the eigenvalues of $\sum_{A\alpha}u_{A\alpha}G^{(A\alpha)}$, and the eigenvectors that diagonalise it depend on $u$. The per-state gradients are the diagonal of $G$ in whichever basis the eigensolver happened to return, so only their sum (the trace) is basis-independent, while $G$ itself is the complete first-order information -- it is the linear vibronic coupling Hamiltonian of the multiplet. The extra cost is $d(d-1)/2$ further Z-vector solves per multiplet.

The threshold proposes candidates; it cannot tell a true degeneracy from an accidental near-degeneracy, where the states have genuinely different excitation energies and the construction does not apply. Each multiplet's actual energy spread and the orthonormality of its eigenvectors are reported in the running log so the distinction can be made there.

[NOTE] In `lr_degen_mode = jt`, all members of a threshold-defined group are approximated as sharing one energy: relaxation reports their mean excitation energy but uses the selected JT mixed-state force. At an exact degeneracy this force gives the first-order branch slope; no additional mixing-coefficient response is required. With a finite energy spread below this threshold, however, the mean energy and JT force are generally not derivatives of the same surface. Energy-based line searches can therefore be inconsistent within this grouping interval, even if the spread is small. The ordinary single-root energy and force resume when the tracked group becomes a singleton after threshold-based splitting. This threshold does not bound the resulting force error. Check the reported spreads against numerical accuracy and test sensitivity to the grouping threshold before relying on JT relaxation convergence.

[NOTE] A sensible value is a few times the eigensolver threshold `lr_thr`, so that states split by real physics are not merged.)";
        item.default_value = "0";
        item.unit = "Ry";
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.lr_degen_thr < 0.0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lr_degen_thr must be >= 0");
            }
        };
        read_sync_double(input.lr_degen_thr);
        this->add_item(item);
    }
    {
        Input_Item item("lr_degen_mode");
        item.annotation = "what a relaxation follows when the target state is degenerate: state or average";
        item.category = "Linear Response TDDFT";
        item.type = "String";
        item.description
            = R"(What `calculation = relax` follows when `lr_target_state` sits inside a degenerate multiplet, as identified by `lr_degen_thr`. It has no effect when the target state is non-degenerate.

* state: follow the gradient of that one state, as returned by the eigensolver. This is the historical behaviour and is what reproduces earlier results, but inside a multiplet it is not a well-defined quantity: the per-state gradients are the diagonal of the subspace gradient matrix in whichever basis the eigensolver happened to return, so they depend on numerical details of the diagonalisation rather than on physics.
* average: follow the multiplet average $\bar\Omega=\frac{1}{d}\sum_k\Omega_k$, whose gradient is $\operatorname{Tr}G/d$. For a fixed complete multiplet the average is basis-independent and its gradient respects the multiplet symmetry. Tracking allows groups to split or merge: split groups are not recombined to enforce symmetry, so changing group membership can change the average surface and lose geometric symmetry. Groups larger than three are tracked but use the selected single-state energy and force with a warning. Both the reported energy and the reported gradient switch to the average together, which the energy-based optimisers (`cg`, `bfgs`, `lbfgs`) require -- a gradient of one surface line-searched against the energy of another does not converge. This mode deliberately does NOT find the Jahn-Teller distortion, which is orthogonal to the totally symmetric average gradient.
* jt: descend the Jahn-Teller branch for a two- or three-state multiplet; larger JT force groups are rejected before gradient construction. Solves $\min_{\|u\|=1}\lambda_{\min}(\sum_{A\alpha}u_{A\alpha}G^{(A\alpha)})$ -- a joint optimisation over the displacement and the mixing inside the multiplet, since the two are determined together -- and follows the force of the resulting branch. This needs the off-diagonal part of the gradient matrix, so it costs $d(d-1)/2$ further Z-vector solves per step on top of the $d$ diagonal ones. The running log reports the branch's force, its mixing coefficients, and its split into the part common to the multiplet and the part that actually breaks the degeneracy.

[NOTE] Groups have no tracking dimension cap. `average` ranks groups by total cross-geometry subspace overlap; `jt` instead ranks by the projection weight of the previous actual JT mixture in each current group. The running log records both dimensions, coverage and singular values. Lost coverage is diagnosed and tracking continues; this does not guarantee a continuous energy surface. For `average`, ties use the previous selected-state projection weight; for `jt`, ties use total subspace overlap.

[NOTE] The usual sequence is `average` first, to reach the symmetric stationary point, then `jt` from there: at a stationary point of the average surface the common part vanishes and the whole force is Jahn-Teller. `jt` returns to the ordinary single-state energy and force once threshold-based splitting leaves the tracked group with one member; smaller splittings remain subject to the approximation described under `lr_degen_thr`.

[NOTE] `jt` gives the first-order DIRECTION. The distortion amplitude also needs the harmonic term, and the step norm is Cartesian rather than mass-weighted. A linear molecule has no first-order term at all (the effect is second-order Renner-Teller) and the log says so.)";
        item.default_value = "state";
        item.unit = "";
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::vector<std::string> modes = { "state", "average", "jt" };
            if (std::find(modes.begin(), modes.end(), para.input.lr_degen_mode) == modes.end())
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "lr_degen_mode must be state, average or jt");
            }
            // Both non-default modes need to know which states form the multiplet, and that
            // grouping is what lr_degen_thr defines; without it there is nothing to act on.
            if (para.input.lr_degen_mode != "state" && para.input.lr_degen_thr <= 0.0)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "lr_degen_mode=" + para.input.lr_degen_mode
                    + " requires lr_degen_thr > 0 to define the multiplet");
            }
        };
        read_sync_string(input.lr_degen_mode);
        this->add_item(item);
    }
    {
        Input_Item item("lr_grad_solver");
        item.annotation = "the linear solver of the Z-vector equation for LR-TDDFT gradients";
        item.category = "Linear Response TDDFT";
        item.type = "String";
        item.description
            = R"(The method to solve the Z-vector (relaxed-density) equation $(A+B)Z=R$ in LR-TDDFT force and relaxation calculations, the linear-equation counterpart of `lr_solver`. Its dimension is $n_k n_{occ} n_{virt}$ summed over spin, where $n_{virt}$ counts every virtual band of the ground state, not only the `nvirt` window of the excitation.
* cg: Solve iteratively with the conjugate-gradient method, applying the orbital Hessian $A+B$ to a vector at each step. The matrix is never built.
* lapack: Construct the full matrix and solve directly with LAPACK (LU). Every MPI process holds the whole matrix and solves the same system.
* scalapack: Construct the matrix distributed over the MPI processes (2D block-cyclic) and solve with ScaLAPACK (LU).
* scalapack_chol: Construct the matrix distributed as for scalapack and solve by a ScaLAPACK Cholesky factorization, about half the flops of the LU and in place.

[NOTE] The direct solvers build the matrix column by column, at the cost of one application of $A+B$ per column, which usually dominates the cost of the solve itself; scalapack and scalapack_chol need an MPI build.

[NOTE] scalapack_chol requires $A+B$ to be positive definite. A non-positive-definite matrix causes an error on every MPI rank; use lr_grad_solver=scalapack (LU) instead. The LU solver does not require positive definiteness, but still requires a nonsingular matrix. The former elpa option has been removed; use scalapack_chol for distributed Cholesky.)";
        item.default_value = "cg";
        item.unit = "";
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::string& solver = para.input.lr_grad_solver;
            const std::vector<std::string> solvers = { "cg", "lapack", "scalapack", "scalapack_chol" };
            if (std::find(solvers.begin(), solvers.end(), solver) == solvers.end())
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput",
                    "lr_grad_solver must be cg, lapack, scalapack or scalapack_chol; elpa has been removed");
            }
#ifndef __MPI
            if (solver == "scalapack" || solver == "scalapack_chol")
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "lr_grad_solver = " + solver + " needs an MPI build; use cg or lapack");
            }
#endif

        };
        read_sync_string(input.lr_grad_solver);
        this->add_item(item);
    }
    this->item_lr_nacv_response();
    {
        Input_Item item("lr_target_spin");
        item.annotation = "nspin=1 LR channel, or nspin=2 relaxation target: singlet, triplet or updown";
        item.category = "Linear Response TDDFT";
        item.type = "String";
        item.description = R"(Which spin channel `lr_target_state` indexes.

* singlet / triplet: the two closed-shell channels solved at `nspin = 2`. At `nspin = 1`, only the channel selected here is solved (default: `singlet`).
* updown: the single spin-conserving channel of an open-shell calculation (`lr_unrestricted`, or a spin-polarised ground state with a non-zero moment).

An open-shell calculation has only one channel, so any value is accepted there and relaxes that channel; an explicit `triplet` is reported as ignored. A closed-shell calculation rejects `updown`, since singlet and triplet are separate states with separate gradients.

At `nspin = 2` this selects only the relaxation target; single-point runs still solve both closed-shell channels.)";
        item.default_value = "singlet";
        item.unit = "";
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const std::string& spin = para.input.lr_target_spin;
            if (spin != "singlet" && spin != "triplet" && spin != "updown")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lr_target_spin must be singlet, triplet or updown");
            }
            if (para.input.nspin == 1 && spin == "updown")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lr_target_spin=updown requires nspin=2");
            }
        };
        read_sync_string(input.lr_target_spin);
        this->add_item(item);
    }
    {
        Input_Item item("lr_unrestricted");
        item.annotation = "Whether to use unrestricted construction for LR-TDDFT";
        item.category = "Linear Response TDDFT";
        item.type = "Boolean";
        item.description = R"(Whether to use unrestricted construction for LR-TDDFT (the matrix size will be doubled).
* True: Always use unrestricted LR-TDDFT.
* False: Use unrestricted LR-TDDFT only when the system is open-shell.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.lr_unrestricted);
        this->add_item(item);
    }
    {
        Input_Item item("abs_wavelen_range");
        item.annotation = "the range of wavelength(nm) to output the absorption spectrum ";
        item.category = "Linear Response TDDFT";
        item.type = "Real Real";
        item.description = "The range of the wavelength for the absorption spectrum calculation.";
        item.default_value = "0.0 0.0";
        item.unit = "nm";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            for (int i = 0; i < count; i++)
            {
                para.input.abs_wavelen_range.push_back(std::stod(item.str_values[i]));
            }
            };
        sync_doublevec(input.abs_wavelen_range, 2, 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("out_wfc_lr");
        item.annotation = "whether to output the eigenvectors (excitation amplitudes) in the particle-hole basis";
        item.category = "Linear Response TDDFT";
        item.type = "Boolean";
        item.description = "Whether to output the eigenstates (excitation energy) and eigenvectors (excitation amplitude) of the LR-TDDFT calculation. The output files are OUT.{suffix}/Excitation_Amplitude_${processor_rank}.dat.";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.out_wfc_lr);
        this->add_item(item);
    }
    {
        Input_Item item("abs_gauge");
        item.annotation = "optical gauge for transition dipoles and absorption";
        item.category = "Linear Response TDDFT";
        item.type = "String";
        item.description = R"(Optical gauge for LR-TDDFT and BSE.

* `velocity`: integrate the momentum and nonlocal pseudopotential commutator directly. Recommended for local and semilocal functionals without exact exchange, since direct integration avoids inserting a finite AO resolution of the identity between the operators. For HSE and other functionals with exact exchange, this omits the commutator of the nonlocal Fock operator with position.
* `velocity_comm`: build the velocity from the full ground-state Hamiltonian in the nonorthogonal AO basis, including the Fock commutator when exact exchange is present. Available for MPI LCAO LR-TDDFT with [gamma_only](#gamma_only) set to `0`.
* `length`: use position matrix elements.
* `none`: skip transition dipoles, oscillator strengths, transition analysis and absorption spectra. Excitation energies, requested charge output, and LR forces or relaxation are still available.

If this keyword is omitted, supported LR-TDDFT calculations whose ground-state [dft_functional](#dft_functional) includes exact exchange automatically select `velocity_comm`. BSE, gamma-only and non-MPI builds use the `velocity` default. Explicit selections take precedence over the automatic selection. [RI Hartree benchmarks](#ri_hartree_benchmark) skip spectrum output, automatic optical gauge selection and optical CSR file checks.

With `esolver_type ks-lr`, the commutator uses the ground-state matrices already in memory. For standalone `esolver_type lr`, enable text CSR with [out_hsr](#out_hsr) set to `1` in the SCF or NSCF calculation supplying the orbitals. For example, `out_hsr 1 12` uses 12-digit precision. Use [out_app_flag](#out_app_flag) set to `0` to write one frame with the standard filenames. Use `gamma_only 0` there as well. Place the text CSR files `hrs1_nao.csr` and `sr_nao.csr` in [read_file_dir](#read_file_dir) alongside the wavefunctions. Add `hrs2_nao.csr` for `nspin 2`. Use matrices from the same geometry, basis, spin setting and Hamiltonian as the wavefunctions. ABACUS computes the position integrals internally.

For `nspin 1`, ABACUS uses the single Hamiltonian block as written. Spin degeneracy enters the singlet transition amplitude through a factor of $\sqrt{2}$.)";
        item.default_value = "velocity (velocity_comm for supported LR-TDDFT with exact exchange)";
        item.unit = "";
        item.domain.set_choices({"length", "velocity", "velocity_comm", "none"});
        read_sync_string(input.abs_gauge);
        const std::function<bool(const Input_para&)> supports_commutator = [](const Input_para& input) {
#ifdef __MPI
            const bool is_lr = input.esolver_type == "lr" || input.esolver_type == "ks-lr";
            return is_lr && input.xc_kernel != "bse" && input.basis_type == "lcao" && !input.gamma_only;
#else
            (void)input;
            return false;
#endif
        };
        item.reset_value = [supports_commutator](const Input_Item& item, Parameter& para) {
            if (!item.is_read() && para.inp.ri_hartree_benchmark == "none" && supports_commutator(para.inp))
            {
                std::string functional = para.input.dft_functional;
                std::transform(functional.begin(), functional.end(), functional.begin(),
                               [](unsigned char c) { return std::tolower(c); });
                if (xc_uses_exact_exchange(functional))
                {
                    para.input.abs_gauge = "velocity_comm";
                }
            }
        };
        item.check_value = [supports_commutator](const Input_Item&, const Parameter& para) {
            if (para.inp.abs_gauge != "velocity_comm")
            {
                return;
            }
            if (!supports_commutator(para.inp))
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "abs_gauge velocity_comm requires MPI LCAO LR-TDDFT with gamma_only 0.");
            }
            if (para.inp.esolver_type == "lr" && para.inp.ri_hartree_benchmark == "none")
            {
                const std::vector<std::string> files = para.inp.nspin == 2
                    ? std::vector<std::string>{"hrs1_nao.csr", "sr_nao.csr", "hrs2_nao.csr"}
                    : std::vector<std::string>{"hrs1_nao.csr", "sr_nao.csr"};
                for (const std::string& file : files)
                {
                    const std::string path = para.globalv.global_readin_dir + file;
                    if (!std::ifstream(path))
                    {
                        const std::string message =
                            "abs_gauge velocity_comm requires " + path +
                            ". Export matching text CSR matrices with out_hsr 1 "
                            "in the SCF or NSCF calculation, or select abs_gauge velocity explicitly.";
                        ModuleBase::WARNING_QUIT("ReadInput", message);
                    }
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("abs_broadening");
        item.annotation = "the broadening (eta) for LR-TDDFT absorption spectrum";
        item.category = "Linear Response TDDFT";
        item.type = "Real";
        item.description = "The broadening factor for the absorption spectrum calculation.";
        item.default_value = "0.01";
        item.unit = "";
        read_sync_double(input.abs_broadening);
        this->add_item(item);
    }
}

} // namespace ModuleIO
