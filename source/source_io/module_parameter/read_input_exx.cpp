#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include <cmath>
#include <sstream>

namespace ModuleIO
{
static ExxFunctionalDefaults exx_defaults(const Input_para& inp)
{
    std::string xc = inp.dft_functional;
    if (inp.exx_method == "rirs")
    {
        xc = rirs_xc_name(xc);
        // The pseudopotential functional is checked once the cell is available.
        if (xc == "default") xc = "hse";
    }
    return exx_functional_defaults(xc, inp.basis_type);
}

static void reject_rirs(const std::string& reason)
{
    const std::string message = "RI-RS " + reason + ". Use exx_method libri for other configurations.";
    ModuleBase::WARNING_QUIT("ReadInput", message);
}

static double exx_number(const std::string& token)
{
    std::istringstream term(token);
    double value;
    if (!(term >> value) || !term.eof()) reject_rirs("requires numeric exchange parameters");
    if (!std::isfinite(value)) reject_rirs("requires finite exchange parameters");
    return value;
}

static void check_rirs(const Input_para& inp, int kpar_lcao)
{
    if (inp.exx_method != "rirs") return;

    // Calculation model
    const bool lcao_ks = inp.basis_type == "lcao" && inp.esolver_type == "ksdft";
    if (!lcao_ks) reject_rirs("requires LCAO Kohn-Sham DFT");
    const bool relax = inp.calculation == "relax" || inp.calculation == "cell-relax";
    if (!relax && inp.calculation != "scf") reject_rirs("requires scf, relax or cell-relax");
    if (inp.nspin != 1 && inp.nspin != 2) reject_rirs("requires nspin=1 or 2");

    // Parallel execution
    const bool one_pool = inp.kpar == 1 && kpar_lcao == 1;
    if (!one_pool) reject_rirs("requires kpar=1");
    if (inp.bndpar != 1) reject_rirs("requires bndpar=1");

    // Unsupported output and restart modes
    if (inp.out_hsr[0]) reject_rirs("does not support out_hsr");
    if (inp.out_mat_xc[0] || inp.out_mat_xc2[0]) reject_rirs("does not support out_mat_xc or out_mat_xc2");
    if (inp.out_eband) reject_rirs("does not support out_eband");
    if (inp.init_exx == "file") reject_rirs("does not support init_exx file");
    if (inp.out_mat_exx[0] || inp.out_mat_exxk[0]) reject_rirs("does not support out_mat_exx or out_mat_exxk");
    if (inp.out_ri_cv || inp.out_unshrinked_v) reject_rirs("does not support out_ri_cv or out_unshrinked_v");

    // Screened hybrid parameters
    if (inp.dft_functional != "default")
    {
        if (!rirs_screened(inp.dft_functional)) reject_rirs("requires a screened hybrid dft_functional such as hse");
    }
    for (const std::string& fraction : inp.exx_fock_alpha)
        if (exx_number(fraction) != 0.) reject_rirs("requires zero unscreened exchange");
    const bool one_erfc_term = inp.exx_erfc_alpha.size() == 1 && inp.exx_erfc_omega.size() == 1;
    if (!one_erfc_term) reject_rirs("requires one screened exchange term");
    const std::string& fraction = inp.exx_erfc_alpha.front();
    const std::string& omega = inp.exx_erfc_omega.front();
    if (exx_number(fraction) <= 0.) reject_rirs("requires positive exx_erfc_alpha");
    if (exx_number(omega) <= 0.) reject_rirs("requires positive exx_erfc_omega");
#ifndef __MPI
    reject_rirs("requires an MPI build");
#elif !defined(__CUDA)
    if (inp.device != "cpu") reject_rirs("on device gpu requires CUDA and MPI. Use device cpu instead");
#endif
}

void ReadInput::item_exx()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    // EXX
    {
        Input_Item item("exx_method");
        item.annotation = "LCAO exact exchange engine";
        item.category = "Exact Exchange (LCAO)";
        item.type = "String";
        item.description = "Select LibRI or atom-centred real-space resolution of the identity (rirs). RI-RS requires a "
                           "screened hybrid, MPI, nspin=1 or 2, kpar=1, bndpar=1 and a Gamma-centred mesh. The default "
                           "symmetry 0 retains time reversal. Use device cpu or device gpu (requires CUDA). Both "
                           "exx_separate_loop schedules are supported.";
        item.default_value = "libri";
        item.unit = "";
        item.set_availability("");
        read_sync_string(input.exx_method);
        item.domain.set_choices({"libri", "rirs"});
        item.check_value = [](const Input_Item&, const Parameter& para) {
            check_rirs(para.inp, para.sys.kpar_lcao);
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_rirs_alpha");
        item.annotation = "local interpolation points per atomic orbital";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Integer";
        item.description = "Positive interpolation point multiplier. Typical values are 12, 16, 20 and 24. Increase it to "
                           "check convergence of forces.";
        item.default_value = "16";
        item.unit = "";
        item.set_availability("exx_method==rirs");
        read_sync_int(input.exx_rirs_alpha);
        item.domain.set_rule("value>0");
        this->add_item(item);
    }
    {
        Input_Item item("exx_rirs_precision");
        item.annotation = "atomic quadrature and fitting support";
        item.category = "Exact Exchange (LCAO)";
        item.type = "String";
        item.description = "Choose fast for exploratory calculations, normal for routine use or tight for denser shells and "
                           "a larger fitting neighbourhood.";
        item.default_value = "normal";
        item.unit = "";
        item.set_availability("exx_method==rirs");
        read_sync_string(input.exx_rirs_precision);
        item.domain.set_choices({"fast", "normal", "tight"});
        this->add_item(item);
    }
    {
        Input_Item item("exx_rirs_gpu_cache_mb");
        item.annotation = "GPU memory budget for resident interaction blocks";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Integer";
        item.description = "Blocks beyond the budget are streamed from the host. Zero keeps all blocks on the GPU. This "
                           "setting does not limit other workspaces and is ignored on the CPU.";
        item.default_value = "128";
        item.unit = "MiB";
        item.set_availability("exx_method==rirs");
        read_sync_int(input.exx_rirs_gpu_cache_mb);
        item.domain.set_rule("value>=0");
        this->add_item(item);
    }
    {
        Input_Item item("exx_fock_alpha");
        item.annotation = "fraction of Fock exchange 1/r in hybrid functionals";
        item.category = "Exact Exchange (Common)";
        item.type = "Real";
        item.description = R"(Fraction of full-ranged Fock exchange $1/r$ in range-separated hybrid functionals.)";
        item.default_value = "see hybrid_func_params";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para)
        {
            para.input.exx_fock_alpha = item.str_values;
        };
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.exx_fock_alpha.size() == 1 && para.input.exx_fock_alpha[0] == "default")
            {
                const ExxFunctionalDefaults defaults = exx_defaults(para.inp);
                para.input.exx_fock_alpha = defaults.fock_alpha;
            }
        };
        sync_stringvec(input.exx_fock_alpha, para.input.exx_fock_alpha.size(), "");
        this->add_item(item);
    }
    {
        Input_Item item("init_exx");
        item.annotation = "read the EXX Hamiltonian Hexx(R) and E_exx from a CSR file";
        item.category = "Exact Exchange (Common)";
        item.type = "String";
        item.description = R"(This variable controls whether the exact-exchange Hamiltonian matrix Hexx(R) and the corresponding EXX energy are read back from a previously written CSR file, so that a new SCF run can skip rebuilding Hexx(R) in the first outer loop.

* none: do not read Hexx(R) from file.
* file: read hrs{is}_exx.csr (one file per spin channel, is = 1, 2, ...) from the directory specified by read_file_dir, together with the E_exx value embedded in the CSR header. The calculation stops with an error if the file or the E_exx field is missing. Only available for LCAO calculations with exact exchange, and it is the read counterpart of out_mat_exx = 1.
  * out_app_flag = 0: the fixed file name is written and holds a single frame, so it can be read directly.
  * out_app_flag = 1: the fixed file name is kept, but later ionic steps are appended to it, so init_exx = file rejects a multi-frame file; provide a single-frame copy instead.
  * out_app_flag = 2: a numbered hrs{is}g{step}_exx.csr is written and the fixed file name is absent; copy or rename the desired frame to hrs{is}_exx.csr.)";
        item.default_value = "none";
        read_sync_string(input.init_exx);
        item.domain.set_choices({"none", "file"});
        this->add_item(item);
    }
    {
        Input_Item item("exx_erfc_alpha");
        item.annotation = "fraction of exchange erfc(wr)/r in hybrid functionals";
        item.category = "Exact Exchange (Common)";
        item.type = "Real";
        item.description = R"(Fraction of short-ranged Fock exchange $\mathrm{erfc}(\omega r)/r$ in range-separated hybrid functionals.)";
        item.default_value = "see hybrid_func_params";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para)
        {
            para.input.exx_erfc_alpha = item.str_values;
        };
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.exx_erfc_alpha.size() == 1 && para.input.exx_erfc_alpha[0] == "default")
            {
                const ExxFunctionalDefaults defaults = exx_defaults(para.inp);
                para.input.exx_erfc_alpha = defaults.erfc_alpha;
            }
        };
        sync_stringvec(input.exx_erfc_alpha, para.input.exx_erfc_alpha.size(), "");
        this->add_item(item);
    }
    {
        Input_Item item("exx_erfc_omega");
        item.annotation = "range-separation parameter erfc(wr)/r in hybrid functionals";
        item.category = "Exact Exchange (Common)";
        item.type = "Real";
        item.description = R"(Range-separation parameter $\omega$ in the short-ranged Fock term $\mathrm{erfc}(\omega r)/r$.)";
        item.default_value = "see hybrid_func_params";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para)
        {
            para.input.exx_erfc_omega = item.str_values;
        };
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.exx_erfc_omega.size() == 1 && para.input.exx_erfc_omega[0] == "default")
            {
                const ExxFunctionalDefaults defaults = exx_defaults(para.inp);
                para.input.exx_erfc_omega = defaults.erfc_omega;
            }
        };
        sync_stringvec(input.exx_erfc_omega, para.input.exx_erfc_omega.size(), "");
        this->add_item(item);
    }
    {
        Input_Item item("exx_separate_loop");
        item.annotation = "whether to update exact exchange in a separate outer self-consistency loop";
        item.category = "Exact Exchange (Common)";
        item.type = "Boolean";
        item.description = R"(Controls when the exact-exchange operator is updated during self-consistency.
* False: Update exact exchange with each electronic iteration. PW uses the initial orbitals and available occupations, then updates the source orbitals and occupations after every SCF iteration.
* True: Use separate inner and outer loops. The inner loop converges the electronic state with a fixed exchange operator. The outer loop updates exchange from the converged electronic state.

In both modes, LCAO normally starts with a semilocal SCF loop. It skips this loop when it can initialize exact exchange from a saved exchange matrix, an input DM(k) or input wavefunctions.)";
        item.default_value = "True";
        item.unit = "";
        read_sync_bool(input.exx_separate_loop);
        this->add_item(item);
    }
    {
        Input_Item item("exx_hybrid_step");
        item.annotation = "the maximal electronic iteration number in the "
                          "evaluation of Fock exchange";
        item.category = "Exact Exchange (Common)";
        item.type = "Integer";
        item.description = "The maximal iteration number of the outer-loop, where the Fock exchange is calculated";
        item.default_value = "100";
        item.unit = "";
        item.set_availability("exx_separate_loop==1");
        read_sync_int(input.exx_hybrid_step);
        item.check_value = [](const Input_Item& item, const Parameter& para) 
        {
            if (para.input.exx_hybrid_step <= 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "exx_hybrid_step must > 0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_mixing_beta");
        item.annotation = "mixing_beta for outer-loop when exx_separate_loop=1";
        item.category = "Exact Exchange (Common)";
        item.type = "Real";
        item.description = "Mixing parameter for densty matrix in each iteration of the outer-loop";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("exx_separate_loop==1");
        read_sync_double(input.exx_mixing_beta);
        this->add_item(item);
    }
    {
        Input_Item item("exx_fock_lambda");
        item.annotation = "used to compensate for divergence points at G=0 in "
                          "the evaluation of Fock exchange using "
                          "lcao_in_pw method";
        item.category = "Exact Exchange (LCAO in PW)";
        item.type = "Real";
        item.description = "It is used to compensate for divergence points at G=0 in the evaluation of Fock exchange using lcao_in_pw method.";
        item.default_value = "0.3";
        item.unit = "";
        item.set_availability("basis_type==lcao_in_pw");
        item.read_value = [](const Input_Item& item, Parameter& para)
        {
            para.input.exx_fock_lambda = item.str_values;
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) 
        {
            if (para.input.exx_fock_lambda.size()==1 &&  para.input.exx_fock_lambda[0]=="default")
            {
                para.input.exx_fock_lambda = std::vector<std::string>(para.input.exx_fock_alpha.size(), "0.3");
            }
        };
        sync_stringvec(input.exx_fock_lambda, para.input.exx_fock_lambda.size(), "");
        this->add_item(item);
    }
    {
        Input_Item item("device_exx");
        item.annotation = "computing device for LCAO EXX tensor contractions";
        item.category = "Exact Exchange (LCAO)";
        item.type = "String";
        item.description = R"(Selects the LibRI tensor-contraction device for LCAO Kohn-Sham exact exchange.
* cpu: retain CPU contractions, including when device=gpu.
* gpu: use the experimental GPU backend; requires ENABLE_LIBRI_GPU=ON and device=gpu.
LR and RDMFT exchange engines retain CPU contractions, including when LR reuses
Kohn-Sham exchange geometry.
For GPU contractions, all MPI ranks on a node must see the same allocated GPU
list, with at least as many visible GPUs as local ranks; per-rank single-GPU
masking is unsupported.)";
        item.default_value = "cpu";
        item.set_availability("basis_type==lcao");
        read_sync_string(input.device_exx);
        item.domain.set_choices({"cpu", "gpu"});
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.device_exx == "gpu")
            {
                if (para.input.basis_type != "lcao" || para.input.device != "gpu")
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "device_exx=gpu requires basis_type=lcao and device=gpu");
                }
#ifndef __GPU_RI
                ModuleBase::WARNING_QUIT("ReadInput", "device_exx=gpu requires a build with ENABLE_LIBRI_GPU=ON");
#endif
            }
        };
        this->add_item(item);
    }
    this->item_exx_advanced();
    {
        Input_Item item("exx_opt_orb_lmax");
        item.annotation = "the maximum l of the spherical Bessel functions for opt ABFs";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Integer";
        item.description = "The maximum l of the spherical Bessel functions, when the radial part of opt-ABFs are generated as linear combinations of spherical Bessel functions. A reasonable choice is 2.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("calculation==gen_opt_abfs");
        read_sync_int(input.exx_opt_orb_lmax);
        this->add_item(item);
    }
    {
        Input_Item item("exx_opt_orb_ecut");
        item.annotation = "the cut-off of plane wave expansion for opt ABFs";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "The cut-off of plane wave expansion, when the plane wave basis is used to optimize the radial ABFs. A reasonable choice is 60.";
        item.default_value = "0";
        item.unit = "Ry";
        item.set_availability("calculation==gen_opt_abfs");
        read_sync_double(input.exx_opt_orb_ecut);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.exx_opt_orb_ecut < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "exx_opt_orb_ecut must >= 0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_opt_orb_tolerence");
        item.annotation = "the threshold when solving for the zeros of "
                          "spherical Bessel functions for opt ABFs";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "The threshold when solving for the zeros of spherical Bessel functions. A reasonable choice is 1e-12.";
        item.default_value = "1E-12";
        item.unit = "";
        item.set_availability("calculation==gen_opt_abfs");
        read_sync_double(input.exx_opt_orb_tolerence);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.exx_opt_orb_tolerence < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "exx_opt_orb_tolerence must >= 0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_real_number");
        item.annotation = "exx calculated in real or complex";
        item.category = "Exact Exchange (LCAO)";
        item.type = "String";
        item.description = R"(* True: Enforce LibRI to use double data type.
* False: Enforce LibRI to use complex data type. Setting it to True can effectively improve the speed of self-consistent calculations with hybrid functionals.
* LCAO RT-TDDFT exact exchange with td_stype=2 requires exx_real_number=0 to represent the input density phase.)";
        item.default_value = "depends on the gamma_only option";
        item.unit = "";
        read_sync_string(input.exx_real_number);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.exx_real_number == "default")
            {  // to run through here, the default value of para.input.exx_real_number should be "default"
                if (para.input.gamma_only)
                {
                    para.input.exx_real_number = "1";
                }
                else
                {
                    para.input.exx_real_number = "0";
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_singularity_correction");
        item.add_requirement("exx_singularity_correction==limits and basis_type==pw", "exx_gamma_extra==false");
        item.annotation = "set the scheme of Coulomb singularity correction";
        item.category = "Exact Exchange (Common)";
        item.type = "String";
        item.description = R"(Scheme for Coulomb singularity / zero-transfer treatment in exact exchange.
* limits: use the finite screened Coulomb-kernel limit, without an auxiliary correction. Default for HSE and cwp22 in both PW and LCAO. PW requires screened exchange and exx_gamma_extra=false; the latter defaults to false for this scheme.
* gygi: retain the historical PW Gygi-Baldereschi auxiliary-function correction. PW only; default for unscreened PW hybrids. For independent-k screened hybrid NSCF this can cause discontinuities at source k points.
* spencer: LCAO spherical truncation, Phys. Rev. B 77, 193110 (2008).
* revised_spencer: LCAO spherical truncation at half the shortest nonzero Born-von Karman supercell translation (Wigner-Seitz inradius), following Phys. Rev. Mater. 5, 013807 (2021). For skewed cells this can be smaller than half the shortest supercell edge. Up to v3.11.0-beta15 the radius missed the factor LATTICE_CONSTANT, so results change for structures where LATTICE_CONSTANT is not 1.
* massidda / carrier: LCAO auxiliary singularity corrections.
Use the same scheme for consistent SCF and NSCF bands. A source configuration mismatch produces a warning and does not prevent reading the existing SCF files.)";
        item.default_value = "default";
        item.unit = "";
        read_sync_string(input.exx_singularity_correction);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.exx_singularity_correction == "default")
            {
                const ExxFunctionalDefaults defaults = exx_defaults(para.inp);
                para.input.exx_singularity_correction = defaults.singularity_correction;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::string& scheme = para.input.exx_singularity_correction;
            if (para.input.basis_type == "pw" && scheme != "default")
            {
                if (scheme != "limits" && scheme != "gygi")
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "PW exx_singularity_correction must be limits or gygi");
                }
                if (scheme == "limits")
                {
                    bool has_fock = false;
                    for (const std::string& alpha : para.input.exx_fock_alpha)
                    {
                        has_fock = has_fock || std::stod(alpha) != 0.0;
                    }
                    if (has_fock)
                    {
                        ModuleBase::WARNING_QUIT("ReadInput",
                            "PW limits requires screened exchange");
                    }
                }
            }
            else if (para.input.basis_type != "pw" && scheme == "gygi")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "exx_singularity_correction gygi is only supported for PW");
            }
        };
        this->add_item(item);
    }
    this->item_rpa();
    {
        Input_Item item("exx_symmetry_realspace");
        item.annotation = "whether to reduce real-space sector in Hexx calculation";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Boolean";
        item.description =
            R"(* False: only rotate k-space density matrix D(k) from irreducible k-points to accelerate diagonalization
* True: rotate both D(k) and Hexx(R) to accelerate both diagonalization and EXX calculation
For multi-k calculations, D(k) is averaged over the unitary little group of each irreducible k point before star expansion, for either setting.)";
        item.default_value = "True";
        item.unit = "";
        item.set_availability("symmetry==1 and (dft_functional in [hse, hf, pbe0, scan0] or (basis_type==lcao and rpa==true))");
        read_sync_bool(input.exx_symmetry_realspace);
        this->add_item(item);
    }
    {
        Input_Item item("out_ri_cv");
        item.annotation = "Whether to output the coefficient tensor C and ABFs-representation Coulomb matrix V";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Boolean";
        item.description = "Whether to output the coefficient tensor C(R) and ABFs-representation Coulomb matrix V(R) for each atom pair and cell in real space.";
        item.default_value = "false";
        item.unit = "";
        read_sync_bool(input.out_ri_cv);
        this->add_item(item);
    }
    {
        Input_Item item("out_unshrinked_v");
        item.annotation = "whether to output the large Vq matrix in unshrinked auxiliary basis";
        read_sync_bool(input.out_unshrinked_v);
        this->add_item(item);
    }
}
} // namespace ModuleIO
