#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/constants.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include <iomanip>
#include <limits>
namespace ModuleIO
{
void ReadInput::item_exx()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    // EXX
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
                const ExxFunctionalDefaults defaults =
                    exx_functional_defaults(para.input.dft_functional, para.input.basis_type);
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
                const ExxFunctionalDefaults defaults =
                    exx_functional_defaults(para.input.dft_functional, para.input.basis_type);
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
                const ExxFunctionalDefaults defaults =
                    exx_functional_defaults(para.input.dft_functional, para.input.basis_type);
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
* False: Update exact exchange with each electronic iteration. PW uses the initial orbitals and available occupations, then updates the source orbitals and occupations after every SCF iteration. LCAO starts with a semilocal SCF loop before entering the hybrid SCF loop.
* True: Start with a semilocal SCF loop, then use separate inner and outer loops. The inner loop converges the electronic state with a fixed exchange operator, the outer loop updates exchange from the converged electronic state.)";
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
    {
        Input_Item item("exx_pca_threshold");
        item.annotation = "threshold to screen on-site ABFs in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "To accelerate the evaluation of four-center integrals (), the product of atomic orbitals are expanded in the basis of auxiliary basis functions (ABF): . The size of the ABF (i.e. number of ) is reduced using principal component analysis. When a large PCA threshold is used, the number of ABF will be reduced, hence the calculation becomes faster. However, this comes at the cost of computational accuracy. A relatively safe choice of the value is 1e-4.";
        item.default_value = "1E-4";
        item.unit = "";
        read_sync_double(input.exx_pca_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_c_threshold");
        item.annotation = "threshold to screen C matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. Smaller components (less than exx_c_threshold) of the matrix are neglected to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 1e-4.";
        item.default_value = "1E-4";
        item.unit = "";
        read_sync_double(input.exx_c_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_cs_inv_thr");
        item.annotation = "threshold to inverse Vq in abfs for generating Cs";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "By default, the Coulomb matrix inversion required for obtaining LRI coefficients is performed using Cholesky factorization. However, this approach may suffer from numerical instabilities when a large set of auxiliary basis functions (ABFs) is employed. When exx_cs_inv_thr > 0, the inversion is instead carried out via matrix diagonalization. Eigenvalues at or below exx_cs_inv_thr times the largest eigenvalue are discarded to improve numerical stability. A relatively safe and commonly recommended value is 1e-5. Force derivatives assume that modes remain on the same side of the cutoff. Eigenvalue crossings can make the truncated model nonsmooth during relaxation or molecular dynamics.";
        item.default_value = "-1";
        item.unit = "";
        read_sync_double(input.exx_cs_inv_thr);
        this->add_item(item);
    }
    {
        Input_Item item("exx_v_threshold");
        item.annotation = "threshold to screen C matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. With the approximation , the four-center integral in Fock exchange is expressed as , where is a double-center integral. Smaller values of the V matrix can be truncated to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 0, i.e. no truncation.";
        item.default_value = "1E-1";
        item.unit = "";
        read_sync_double(input.exx_v_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_dm_threshold");
        item.annotation = "threshold to screen density matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "The Fock exchange can be expressed as where D is the density matrix. Smaller values of the density matrix can be truncated to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 1e-4. LR-TDDFT exchange operators and excited-state force contractions retain all density blocks to preserve linearity; this threshold still applies to the ground-state SCF.";
        item.default_value = "1E-4";
        item.unit = "";
        read_sync_double(input.exx_dm_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_c_grad_threshold");
        item.annotation = "threshold to screen nabla C matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. is used in force. Smaller components (less than exx_c_grad_threshold) of the matrix are neglected to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 1e-4.";
        item.default_value = "1E-4";
        item.unit = "";
        read_sync_double(input.exx_c_grad_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_v_grad_threshold");
        item.annotation = "threshold to screen nabla V matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. With the approximation , the four-center integral in Fock exchange is expressed as , where is a double-center integral. is used in force. Smaller values of the V matrix can be truncated to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 0, i.e. no truncation.";
        item.default_value = "1E-1";
        item.unit = "";
        read_sync_double(input.exx_v_grad_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_c_grad_r_threshold");
        item.annotation = "threshold to screen nabla C * R matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. is used in stress. Smaller components (less than exx_c_grad_r_threshold) of the matrix are neglected to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 1e-4.";
        item.default_value = "1E-4";
        item.unit = "";
        read_sync_double(input.exx_c_grad_r_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_v_grad_r_threshold");
        item.annotation = "threshold to screen nabla V * R matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. With the approximation , the four-center integral in Fock exchange is expressed as , where is a double-center integral. is used in force and stress. Smaller values of the V matrix can be truncated to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 0, i.e. no truncation.";
        item.default_value = "1E-1";
        item.unit = "";
        read_sync_double(input.exx_v_grad_r_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_ccp_rmesh_times");
        item.annotation = "how many times larger the radial mesh required for "
                          "calculating Columb potential is to that "
                          "of atomic orbitals";
        item.category = "Exact Exchange (LCAO)";
        item.type = "String";
        item.description = "This parameter determines how many times larger the radial mesh required for calculating Columb potential is to that of atomic orbitals. The value should be larger than 0. Reducing this value can effectively increase the speed of self-consistent calculations using hybrid functionals.";
        item.default_value = "";
        item.unit = "";
        read_sync_string(input.exx_ccp_rmesh_times);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.exx_ccp_rmesh_times == "default")
            {
                const ExxFunctionalDefaults defaults =
                    exx_functional_defaults(para.input.dft_functional, para.input.basis_type);
                para.input.exx_ccp_rmesh_times = defaults.radial_extent;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (std::stod(para.input.exx_ccp_rmesh_times) <=0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "exx_ccp_rmesh_times must > 0");
            }
        };
        this->add_item(item);
    }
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
* revised_spencer: LCAO, Phys. Rev. Mater. 5, 013807 (2021).
* massidda / carrier: LCAO auxiliary singularity corrections.
Use the same scheme for consistent SCF and NSCF bands. A source configuration mismatch produces a warning and does not prevent reading the existing SCF files.)";
        item.default_value = "default";
        item.unit = "";
        read_sync_string(input.exx_singularity_correction);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.exx_singularity_correction == "default")
            {
                const ExxFunctionalDefaults defaults =
                    exx_functional_defaults(para.input.dft_functional, para.input.basis_type);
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
    {
        Input_Item item("rpa_ccp_rmesh_times");
        item.annotation = "how many times larger the radial mesh required for "
                          "calculating Columb potential is to that "
                          "of atomic orbitals";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "How many times larger the radial mesh required is to that of atomic orbitals in the postprocess calculation of the bare Coulomb matrix for RPA, GW, etc.";
        item.default_value = "10";
        item.unit = "";
        read_sync_double(input.rpa_ccp_rmesh_times);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.rpa_ccp_rmesh_times < 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "rpa_ccp_rmesh_times must >= 1");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("rpa_cut_coulomb");
        item.annotation = "post-SCF truncated Coulomb kernel for RPA/GW export";
        item.category = "Exact Exchange (LCAO)";
        item.type = "String";
        item.description = "Post-SCF cut-Coulomb kernel: hard preserves Spencer truncation; log_erfc uses erfc(log(r/Rc)/log(rpa_cut_width))/2r. Applies to Fock components in compressed and uncompressed cut exports; Erfc components retain their existing kernel. Non-default kernel/radius requests require a Fock component. Full Coulomb is unchanged. Forces and stresses for log_erfc are not validated.";
        item.default_value = "hard";
        item.unit = "";
        read_sync_string(input.rpa_cut_coulomb);
        item.domain.set_choices({"hard", "log_erfc"});
        this->add_item(item);
    }
    {
        Input_Item item("rpa_cut_radius");
        item.annotation = "radius convention for post-SCF cut Coulomb";
        item.category = "Exact Exchange (LCAO)";
        item.type = "String";
        item.description = "legacy preserves the existing cutoff radius. inscribed uses half the shortest nonzero BvK superlattice vector, including the lattice scale in Bohr. Applies only to Fock components; inscribed is rejected if the RPA Coulomb configuration has no Fock component. Independent of rpa_cut_coulomb; intended for controlled radius-versus-smoothing comparisons.";
        item.default_value = "legacy";
        item.unit = "";
        read_sync_string(input.rpa_cut_radius);
        item.domain.set_choices({"legacy", "inscribed"});
        this->add_item(item);
    }
    {
        Input_Item item("rpa_cut_width");
        item.annotation = "multiplicative width of the log-erfc cutoff";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "Width factor for log_erfc. Must be finite and greater than 1 and at most 1.25. The default matches the logged Si FHI-aims width; it is not a universal FHI-aims constant. The finite radial integration range must resolve the smooth tail.";
        item.default_value = "1.091868692359";
        item.unit = "";
        read_sync_double(input.rpa_cut_width);
        item.domain.set_rule("value>1 and value<=1.25");
        this->add_item(item);
    }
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
    {
        Input_Item item("exx_coul_moment");
        item.annotation = "whether to use moment method for Coulomb calculation";
        read_sync_bool(input.exx_coul_moment);
        this->add_item(item);
    }
    {
        Input_Item item("exx_rotate_abfs");
        item.annotation = "whether to rotate auxiliary basis for Coulomb calculation";
        read_sync_bool(input.exx_rotate_abfs);
        this->add_item(item);
    }
    {
        Input_Item item("exx_multip_moments_threshold");
        item.annotation = "threshold to screen multipole moments in Coulomb calculation";
        read_sync_double(input.exx_multip_moments_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("shrink_abfs_pca_thr");
        item.annotation = "threshold to shrink auxiliary basis for GW/RPA";
        read_sync_double(input.shrink_abfs_pca_thr);
        this->add_item(item);
    }
    {
        Input_Item item("shrink_lu_inv_thr");
        item.annotation = "threshold to get inverse of overlap matrix by LU decomposition in auxiliary basis representation";
        read_sync_double(input.shrink_LU_inv_thr);
        this->add_item(item);
    }
}
} // namespace ModuleIO
