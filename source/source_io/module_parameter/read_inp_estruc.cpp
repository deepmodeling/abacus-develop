#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/formatter.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "source_io/module_parameter/tb09_augmentation_mode.h"

#include <cmath>
#include <vector>

namespace ModuleIO
{
void ReadInput::item_elec_stru()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("basis_type");
        item.domain.set_choices({"pw", "lcao", "lcao_in_pw"});
        item.add_choice_requirement({"pw", "lcao_in_pw"}, "bx==1 and by==1 and bz==1");
        item.annotation = "PW; LCAO in pw; LCAO";
        item.category = "Electronic structure";
        item.type = "String";
        item.description = R"(Choose the basis set.
* pw: Using plane-wave basis set only.
* lcao: Using localized atomic orbital sets.
* lcao_in_pw: Expand the localized atomic set in plane-wave basis, non-self-consistent field calculation not tested.)";
        item.default_value = "pw";
        item.unit = "";
        read_sync_string(input.basis_type);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.towannier90)
            {
                if (para.input.basis_type == "lcao_in_pw")
                {
                    para.input.basis_type = "lcao";
                }
            }
        };
        this->add_item(item);
    }
    // Electronic Structure
    {
        Input_Item item("ks_solver");
        item.domain.set_choices(
            {"cg", "dav", "bpcg", "dav_subspace", "lobpcg", "genelpa", "elpa", "lapack", "scalapack_gvx", "cusolver",
                "cusolvermp", "pexsi"});
        item.domain.add_requirement("basis_type==pw", "ks_solver in [cg, dav, bpcg, dav_subspace, lobpcg]");
        item.domain.add_requirement(
            "basis_type==lcao", "ks_solver in [genelpa, elpa, lapack, scalapack_gvx, cusolver, cusolvermp, pexsi]");
        item.domain.add_requirement("ks_solver==genelpa", "device==cpu");
        item.annotation =
            "cg; dav; dav_subspace; bpcg; lobpcg; lapack; genelpa; elpa; scalapack_gvx; cusolver; cusolvermp; pexsi";
        item.category = "Electronic structure";
        item.type = "String";
        item.description =
            R"(Choose the diagonalization methods for the Hamiltonian matrix expanded in a certain basis set.

For plane-wave basis,

* cg: The conjugate-gradient (CG) method.
* dav: The Davidson algorithm.
* dav_subspace: The Davidson algorithm without orthogonalization operation, this method is the most recommended for efficiency. `pw_diag_ndim` can be set to 2 for this method.
* bpcg: The BPCG method, which is a block-parallel Conjugate Gradient (CG) method, typically exhibits higher acceleration in a GPU environment. The BPCG method is currently under testing and is not recommended for use.
* lobpcg: The locally optimal block preconditioned conjugate gradient method for CPU and GPU.

For numerical atomic orbitals basis,

* lapack: Use LAPACK to diagonalize the Hamiltonian, only used for serial version
* genelpa: Use the CPU-only GEN-ELPA interface to diagonalize the Hamiltonian.
* scalapack_gvx: Use Scalapack to diagonalize the Hamiltonian.
* cusolver: Use CUSOLVER to diagonalize the Hamiltonian, at least one GPU is needed.
* cusolvermp: Use CUSOLVER to diagonalize the Hamiltonian, supporting multi-GPU devices. Note that you should set the number of MPI processes equal to the number of GPUs.
* elpa: The ELPA solver supports both CPU and GPU. By setting the `device` to GPU, you can launch the ELPA solver with GPU acceleration (provided that you have installed a GPU-supported version of ELPA, which requires you to manually compile and install ELPA, and the ABACUS should be compiled with -DENABLE_ELPA=ON and -DUSE_CUDA=ON). The ELPA solver also supports multi-GPU acceleration.

If you set ks_solver=`genelpa` for basis_type=`pw`, the program will stop with an error message:

``text genelpa can not be used with plane wave basis. ``

Then the user has to correct the input file and restart the calculation.)";
        item.default_value = R"(
    - PW basis: dav_subspace.
    - LCAO basis:
        - genelpa (if compiling option `ENABLE_ELPA` has been set)
        - lapack (if compiling option `ENABLE_MPI` has not been set)
        - scalapack_gvx (if compiling option `ENABLE_ELPA` has not been set and compiling option `ENABLE_MPI` has been set)
        - cusolver (if compiling option `USE_CUDA` has been set))";
        item.unit = "";
        read_sync_string(input.ks_solver);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.ks_solver == "default")
            {
                if (para.input.basis_type == "pw")
                {
                    para.input.ks_solver = "dav_subspace";
                    ModuleBase::GlobalFunc::AUTO_SET("ks_solver", "dav_subspace");
                }
                else if (para.input.basis_type == "lcao")
                {
                    if (para.input.device == "gpu")
                    {
                        para.input.ks_solver = "cusolver";
                        ModuleBase::GlobalFunc::AUTO_SET("ks_solver", "cusolver");
                    }
                    else
                    {
#ifdef __ELPA
                        para.input.ks_solver = "genelpa";
                        ModuleBase::GlobalFunc::AUTO_SET("ks_solver", "genelpa");
#else
#ifdef __MPI
                        para.input.ks_solver = "scalapack_gvx";
                        ModuleBase::GlobalFunc::AUTO_SET("ks_solver", "scalapack_gvx");
#else
                        para.input.ks_solver = "lapack";
                        ModuleBase::GlobalFunc::AUTO_SET("ks_solver", "lapack");
#endif
#endif
                    }
                }
            }
            if (para.input.towannier90)
            {
                if (para.input.basis_type == "lcao_in_pw")
                {
#ifdef __ELPA
                    para.input.ks_solver = "genelpa";
#else
#ifdef __MPI
                    para.input.ks_solver = "scalapack_gvx";
#else
                    para.input.ks_solver = "lapack";
#endif
#endif
                }
            };
        };
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            const std::string &ks_solver = para.input.ks_solver;
            if (para.input.basis_type == "lcao")
            {
                if (ks_solver == "genelpa")
                {
#ifndef __ELPA
                    ModuleBase::WARNING_QUIT(
                        "Input", "Can not use genelpa if abacus is not compiled with "
                                 "ELPA. Please change "
                                 "ks_solver to scalapack_gvx.");
#endif
                }
                else if (ks_solver == "elpa")
                {
#ifndef __ELPA
                    ModuleBase::WARNING_QUIT(
                        "Input", "Can not use elpa if abacus is not compiled with "
                                 "ELPA. Please change "
                                 "ks_solver to scalapack_gvx.");
#endif
                }

                else if (ks_solver == "scalapack_gvx")
                {
#ifdef __MPI
                    GlobalV::ofs_warning << "scalapack_gvx is under testing" << std::endl;
#else
                    ModuleBase::WARNING_QUIT("ReadInput", "scalapack_gvx can not be used for series version.");
#endif
                }
                else if (ks_solver == "cusolver" || ks_solver == "cusolvermp")
                {
                    std::string warningstr;
#ifndef __MPI
                    ModuleBase::WARNING_QUIT("ReadInput", "Cusolver can not be used for series version.");
#endif
#ifndef __CUDA
                    warningstr = "ks_solver is set to " + ks_solver + " but ABACUS is built with CPU only!\n" +
                                 " Please rebuild ABACUS with GPU support or change the ks_solver.";
                    ModuleBase::WARNING_QUIT("ReadInput", warningstr);
#endif
                    if (ks_solver == "cusolvermp")
                    {
#ifndef __CUSOLVERMP
                        warningstr = "ks_solver is set to cusolvermp, but ABACUS is not built with cusolvermp support\n"
                                     " Please rebuild ABACUS with cusolvermp support or change the ks_solver.";
                        ModuleBase::WARNING_QUIT("ReadInput", warningstr);
#endif
                    }
                }
                else if (ks_solver == "pexsi")
                {
#ifdef __PEXSI
                    GlobalV::ofs_warning << " It's ok to use pexsi." << std::endl;
#else
                    ModuleBase::WARNING_QUIT(
                        "ReadInput", "Can not use PEXSI if abacus is not compiled with "
                                     "PEXSI. Please change "
                                     "ks_solver to scalapack_gvx.");
#endif
                }
            }
            else if (para.input.basis_type == "lcao_in_pw")
            {
                if (ks_solver != "lapack")
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "LCAO in plane wave can only done with lapack.");
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("lcao_sk_cut");
        item.domain.set_rule("value>=0 and value<1");
        item.set_availability("basis_type==lcao and ks_solver!=pexsi");
        item.annotation = "relative threshold for canonical orthogonalization of the AO overlap";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description =
            R"(At zero, use the original generalized eigensolver. For a positive threshold, at each k point discard overlap eigenvalues at or below the threshold times the largest eigenvalue at that k point. Solve in the retained subspace and express the wavefunctions in the original AO basis. The retained rank at each k point must be at least nbands. This setting applies to Hamiltonian diagonalization. Force, stress, and response equations do not include derivatives of the retained subspace.)";
        item.default_value = "0.0";
        read_sync_double(input.lcao_sk_cut);
        item.check_value = [](const Input_Item &, const Parameter &para)
        {
            const double cutoff = para.input.lcao_sk_cut;
            if (!(cutoff >= 0.0 && cutoff < 1.0))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lcao_sk_cut must be in [0, 1).");
            }
            if (cutoff > 0.0 && (para.input.basis_type != "lcao" || para.input.ks_solver == "pexsi"))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lcao_sk_cut requires an LCAO diagonalization solver.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("nbands");
        item.domain.set_rule("value>=0");
        item.annotation = "number of bands";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = "The number of Kohn-Sham orbitals to calculate. It is recommended to setup this value, "
                           "especially when smearing techniques are utilized, more bands should be included.";
        item.default_value = "";
        item.unit = "";
        read_sync_int(input.nbands);
        this->add_item(item);
    }
    {
        Input_Item item("nelec");
        item.domain.set_rule("value>=0");
        item.annotation = "input number of electrons";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description =
            R"(* 0.0: The total number of electrons will be calculated by the sum of valence electrons (i.e. assuming neutral system).
* >0.0: this denotes the total number of electrons in the system. Must be less than 2*nbands.)";
        item.default_value = "0.0";
        item.unit = "";
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            if (para.input.nelec < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "nelec should be greater than 0.");
            }
            if (para.input.nelec > 0 && para.input.nbands > 0 && para.input.nelec > 2 * para.input.nbands)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "nelec > 2*nbnd , bands not enough!");
            }
        };
        read_sync_double(input.nelec);
        this->add_item(item);
    }
    {
        Input_Item item("nelec_delta");
        item.annotation = "change in the number of total electrons";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "The total number of electrons will be calculated by nelec+nelec_delta.";
        item.default_value = "0.0";
        item.unit = "";
        read_sync_double(input.nelec_delta);
        this->add_item(item);
    }
    {
        Input_Item item("nupdown");
        item.domain.add_requirement("nspin==1", "nupdown==0");
        item.annotation = "the difference number of electrons between spin-up "
                          "and spin-down";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(* 0.0: no constrain apply to system.
* >0.0: The different number of electrons between spin-up and spin-down channels. The range of value must be in [-nelec ~ nelec]. It is one type of constrainted DFT method, two Fermi energies will be calculated.)";
        item.default_value = "0.0";
        item.unit = "";
        item.read_value = [](const Input_Item &item, Parameter &para)
        {
            para.input.nupdown = doublevalue;
            para.sys.two_fermi = (doublevalue != 0.0);
        };
        item.reset_value = [](const Input_Item &, Parameter &para)
        {
            if (para.input.nspin == 1)
            {
                para.sys.two_fermi = false;
            }
        };
        sync_double(input.nupdown);
        add_bool_bcast(sys.two_fermi);
        this->add_item(item);
    }
    {
        Input_Item item("dft_functional");
        item.add_choice_requirement({"hf", "pbe0"}, "rdmft_power_alpha==1");
        item.add_choice_requirement({"muller"}, "rdmft_power_alpha==0.5");
        item.annotation = "exchange correlation functional";
        item.category = "Electronic structure";
        item.type = "String";
        item.description =
            R"(In our package, the XC functional can either be set explicitly using the dft_functional keyword in INPUT file. If dft_functional is not specified, ABACUS will use the xc functional indicated in the pseudopotential file. On the other hand, if dft_functional is specified, it will overwrite the functional from pseudopotentials and performs calculation with whichever functional the user prefers. We further offer two ways of supplying exchange-correlation functional. The first is using 'short-hand' names. A complete list of 'short-hand' expressions can be found in the source code. Supported density functionals are:
* LDA functionals
  * LDA (equivalent with PZ and SLAPZNOGXNOGC), PWLDA
* GGA functionals
  * PBE (equivalent with SLAPWPBXPBC), PBESOL, REVPBE, WC, BLYP, BP(referred to BP86), PW91, HCTH, OLYP, BLYP_LR
* meta-GGA functionals
  * SCAN (require LIBXC)
* Model exchange-correlation potentials
  * mBJ (case-insensitive) selects the same Tran-Blaha model potential as TB09.
  * TB09: Tran-Blaha exchange with PW92 LDA correlation (requires LIBXC). Use LCAO SCF or NSCF with `init_chg dm` or with `init_chg file` and matching binary charge and kinetic-energy density restarts. Use restart data from the same structure, basis and spin representation. Supported spin settings are `nspin 1`, `nspin 2`, and spinors (`nspin 4`, `gamma_only 0`) with or without SOC. For spinors, TB09 uses a local spin projection along the magnetization. The default is a global c obtained from the cell average of the relative total-density gradient. Use `xc_exch_ext 208 <c> 0` to fix c. In SCF both charge and kinetic-energy density are converged. The output includes eigenvalues and supports Hamiltonian and overlap matrix export.
    The collinear Gamma-only PEXSI path (`ks_solver pexsi`, `gamma_only 1`, `nspin 2`) is unavailable with TB09.
* Hybrid functionals
  * PBE0, HF
  * If LIBXC is available, additional short-hand names of hybrid functionals are supported: HSE(referred to HSE06), B3LYP, LC_PBE, LC_WPBE, LRC_WPBE, LRC_WPBEH, CAM_PBEH, WP22, CWP22, MULLER (equivalent with POWER)
* Hybrid meta-GGA functionals
  * SCAN0 (require LIBXC)

The other way is only available when compiling with LIBXC, and it allows for supplying exchange-correlation functionals as combinations of LIBXC keywords for functional components, joined by a plus sign, for example, dft_functional='LDA_X_1D_EXPONENTIAL+LDA_C_1D_CSC'.)";
        item.default_value = "Used the same as DFT functional as specified in the pseudopotential files.";
        item.unit = "";
        item.domain.scalar();
        item.read_value = [](const Input_Item &item, Parameter &para)
        {
            const std::string value = strvalue;
            para.input.dft_functional = FmtCore::upper(value) == "MBJ" ? "TB09" : value;
        };
        sync_string(input.dft_functional);
        item.check_value = [](const Input_Item &, const Parameter &para)
        {
            const Input_para &inp = para.input;
            const std::string functional = FmtCore::upper(inp.dft_functional);
            if (functional.find("MGGA_X_TB09") != std::string::npos)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "Use dft_functional TB09 for the Tran-Blaha model potential.");
            }
            if (functional != "TB09")
            {
                return;
            }
#ifndef __LIBXC
            ModuleBase::WARNING_QUIT("ReadInput", "TB09 requires ABACUS built with Libxc.");
#else
            const bool static_electronic_run = inp.calculation == "scf" || inp.calculation == "nscf";
            if (inp.basis_type != "lcao" || inp.esolver_type != "ksdft" || !static_electronic_run || inp.cal_force ||
                inp.cal_stress || inp.dft_plus_u != 0 || inp.deepks_scf || inp.deepks_out_labels > 0 || inp.rdmft ||
                inp.rpa || inp.socket_driver || !inp.vl_in_h)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "TB09 requires LCAO SCF or NSCF with the local potential "
                                 "enabled, without forces, stress, DFT+U, DeePKS, RDMFT, RPA, or a socket driver.");
            }
            if (inp.nspin != 1 && inp.nspin != 2 && inp.nspin != 4)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "TB09 supports nspin 1, 2, or 4.");
            }
            if (inp.nspin == 4 && inp.gamma_only)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "Spinor TB09 requires gamma_only 0.");
            }
            const bool restart_density = inp.init_chg == "dm" || inp.init_chg == "file";
            if (!restart_density || inp.init_wfc == "file")
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "TB09 requires init_chg dm with a compatible LCAO density matrix, or init_chg file "
                                 "with matching charge and kinetic-energy density restarts. Omit init_wfc file.");
            }
            if (inp.scf_ene_thr > 0.0)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "TB09 SCF uses density convergence only. Set scf_ene_thr to a non-positive value.");
            }
            if (inp.out_xc_r[0] >= 0)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "The energy-derivative output out_xc_r is unavailable for TB09. Use out_pot for the "
                                 "local potential.");
            }
            const std::vector<double> &exchange = inp.xc_exch_ext;
            const bool fixed_c = !exchange.empty();
            if (fixed_c &&
                (exchange.size() != 3 || exchange[0] != 208.0 || !std::isfinite(exchange[1]) || exchange[2] != 0.0))
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "Use xc_exch_ext 208 <c> 0 for fixed-c TB09, or omit xc_exch_ext for automatic c.");
            }
            if (!inp.xc_corr_ext.empty())
            {
                ModuleBase::WARNING_QUIT("ReadInput", "TB09 uses PW92 correlation with its standard parameters.");
            }
#endif
        };
        this->add_item(item);
    }
    {
        Input_Item item("tb09_augmentation");
        item.domain.set_choices({"off", "core", "full", "atom", "fit"});
        item.annotation = "norm-conserving TB09 core and one-center XC corrections";
        item.category = "Electronic structure";
        item.type = "String";
        item.default_value = "off";
        item.description =
            R"(Use off for standard mBJ or core for the smooth core correction. Full, atom and fit also add the nonspherical one-center XC potential. On dual-map data, atom uses the original atomic projectors and fit uses a weighted fit of the crystal orbitals inside each atom. Full uses the original projector map on dual-map data and the declared map on legacy data. Each augmented mode requires a matched UPF and .tb09 file. All three one-center modes require LCAO, the full k-point mesh, the nonlocal potential and init_chg dm. Use symmetry -1 or, for nspin 2 or 4, symmetry 1 to impose the initial magnetic group's real-space symmetry. Automatic c uses the total smooth density. In all one-center modes it includes the AE minus pseudo integral of the relative total-density gradient in each sphere.)";
        item.description += " One-center XC is included in out_hsr. Individual XC exports (out_mat_xc, out_mat_xc2, "
                            "out_mat_vxck) and band-term decomposition (out_eband) are unavailable in these modes.";
        read_sync_string(input.tb09_augmentation);
        item.check_value = [](const Input_Item &, const Parameter &para)
        {
            const Input_para &inp = para.input;
            const std::string &mode = inp.tb09_augmentation;
            if (mode == "off")
            {
                return;
            }
            if (FmtCore::upper(inp.dft_functional) != "TB09" || (inp.nspin != 1 && inp.nspin != 2 && inp.nspin != 4) ||
                !inp.vnl_in_h)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "TB09 NC augmentation requires TB09, nspin 1, 2, or 4, and vnl_in_h.");
            }
            if (inp.lspinorb && std::abs(inp.soc_lambda - 1.0) > 1.e-8)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "Use the SOC scale of the paired UPF with TB09 augmentation.");
            }
            const bool valid_symmetry = inp.symmetry == "-1" || (inp.nspin > 1 && inp.symmetry == "1");
            if (TB09::has_one_center(mode) && (!valid_symmetry || inp.init_chg != "dm" || inp.basis_type != "lcao"))
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "One-center TB09 needs basis_type lcao, init_chg dm and symmetry -1, or symmetry 1 "
                                 "with nspin 2 or 4 on the full k mesh.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("device_xc");
        item.domain.set_choices({"cpu", "gpu"});
        item.domain.add_requirement("device_xc==gpu", "device==gpu");
        item.annotation = "device for Libxc LDA/GGA potential evaluation";
        item.category = "Electronic structure";
        item.type = "String";
        item.description = "Selects CPU or CUDA evaluation of the Libxc LDA/GGA potential, including the "
                           "semilocal part of HSE. GPU evaluation requires ABACUS built with ENABLE_LIBXC_CUDA=ON "
                           "and CUDA-enabled Libxc >= 7.1.0. Built-in functionals (except noncollinear PBE "
                           "potential evaluation when the density PW basis runs on CUDA), meta-GGA, response "
                           "kernels and separate force/stress evaluations retain their CPU implementation.";
        item.default_value = "cpu";
        read_sync_string(input.device_xc);
        this->add_item(item);
    }
    {
        Input_Item item("xc_temperature");
        item.annotation = "temperature for finite temperature functionals";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "Specifies temperature when using temperature-dependent XC functionals (KSDT and so on).";
        item.default_value = "0.0";
        item.unit = "Ry";
        read_sync_double(input.xc_temperature);
        this->add_item(item);
    }
    {
        Input_Item item("xc_exch_ext");
        item.annotation = "customize Libxc exchange functional parameters";
        item.category = "Electronic structure";
        item.type = "Integer followed by Real values";
        item.description =
            "Customized parameterization of the exchange part of an XC functional. The first value should be the Libxc "
            "ID of the original functional, followed by the complete list of external parameters required by the "
            "linked Libxc version. If unset, Libxc's own default parameters are used. For functional IDs and parameter "
            "definitions, refer to the Libxc documentation and source code."
            "\n\n[NOTE] Solely setting this keyword will take no effect on XC functionals. One should also set "
            "dft_functional to the corresponding functional to apply the customized parameterization. "
            "Presently this feature can only support parameterization on one exchange functional.";
        item.default_value = "";
        item.unit = "";
        item.read_value = [](const Input_Item &item, Parameter &para)
        {
            para.input.xc_exch_ext.resize(item.get_size());
            std::transform(
                item.str_values.begin(), item.str_values.end(), para.input.xc_exch_ext.begin(),
                [](const std::string &str) { return std::stod(str); });
        };
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            if (!item.is_read())
            {
                return;
            }
            if (para.input.xc_exch_ext.size() < 2)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "xc_exch_ext requires a Libxc ID followed by external parameters.");
            }
            // the first value is actually an integer, not a double
            const double libxc_id_dbl = para.input.xc_exch_ext[0];
            if (std::abs(libxc_id_dbl - std::round(libxc_id_dbl)) > 1.0e-6)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "The first parameter (libxc id) can never be a float number");
            }
            // the first value is a positive integer
            if (libxc_id_dbl < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "The first parameter (libxc id) should be a positive integer");
            }
        };
        sync_doublevec(input.xc_exch_ext, para.input.xc_exch_ext.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("xc_corr_ext");
        item.annotation = "customize Libxc correlation functional parameters";
        item.category = "Electronic structure";
        item.type = "Integer followed by Real values";
        item.description =
            "Customized parameterization of the correlation part of an XC functional. The first value should be the "
            "Libxc ID of the original functional, followed by the complete list of external parameters required by the "
            "linked Libxc version. If unset, Libxc's own default parameters are used. For functional IDs and parameter "
            "definitions, refer to the Libxc documentation and source code."
            "\n\n[NOTE] Solely setting this keyword will take no effect on XC functionals. One should also set "
            "dft_functional to the corresponding functional to apply the customized parameterization. "
            "Presently this feature can only support parameterization on one correlation functional.";
        item.default_value = "";
        item.unit = "";
        item.read_value = [](const Input_Item &item, Parameter &para)
        {
            para.input.xc_corr_ext.resize(item.get_size());
            std::transform(
                item.str_values.begin(), item.str_values.end(), para.input.xc_corr_ext.begin(),
                [](const std::string &str) { return std::stod(str); });
        };
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            if (!item.is_read())
            {
                return;
            }
            if (para.input.xc_corr_ext.size() < 2)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "xc_corr_ext requires a Libxc ID followed by external parameters.");
            }
            // the first value is actually an integer, not a double
            const double libxc_id_dbl = para.input.xc_corr_ext[0];
            if (std::abs(libxc_id_dbl - std::round(libxc_id_dbl)) > 1.0e-6)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "The first parameter (libxc id) can never be a float number");
            }
            // the first value is a positive integer
            if (libxc_id_dbl < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "The first parameter (libxc id) should be a positive integer");
            }
        };
        sync_doublevec(input.xc_corr_ext, para.input.xc_corr_ext.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("pseudo_rcut");
        item.annotation = "default #exchange correlation functional";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "Cut-off of radial integration for pseudopotentials.";
        item.default_value = "15";
        item.unit = "Bohr";
        read_sync_double(input.pseudo_rcut);
        this->add_item(item);
    }
    {
        Input_Item item("pseudo_mesh");
        item.annotation = "0: use our own mesh to do radial renormalization; "
                          "1: use mesh as in QE";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = R"(* 0: Use a mesh for radial integration of pseudopotentials.
* 1: Use the mesh that is consistent with quantum espresso)";
        item.default_value = "0";
        item.unit = "";
        read_sync_bool(input.pseudo_mesh);
        this->add_item(item);
    }
    {
        Input_Item item("nspin");
        item.domain.add_requirement("noncolin==true or lspinorb==true", "nspin==4");
        item.annotation = "1: single spin; 2: up and down spin; 4: noncollinear spin";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = R"(The number of spin components of wave functions.
* 1: Spin degeneracy
* 2: Collinear spin polarized.
* 4: Noncollinear or spin-orbit calculations. Set nspin to 4 explicitly when noncolin or lspinorb is enabled.
* Note: With nspin=2 and no initial magnetization in STRU, a moment of 1.0 is autoset for every atom, unless symmetry is 1.
* Note: With nspin=4 no moment is ever autoset. The calculation starts from zero magnetic moment and a warning is printed; set 'mag' explicitly in STRU for the magnetic atoms if a magnetic ground state is expected.)";
        item.default_value = "1";
        item.unit = "";
        item.domain.set_choices({"1", "2", "4"});
        read_sync_int(input.nspin);
        this->add_item(item);
    }
    {
        Input_Item item("gga_grad");
        item.annotation =
            "Noncollinear GGA gradient method: 0 original, 1 local axis, 2 regularized mapped-density LCA";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = R"(Selects the local spin mapping for LDA/GGA functionals in magnetic `nspin=4` calculations.
* `0`: In the built-in GGA gradient correction, constructs spin densities using the local magnetization magnitude, with its sign determined by the projection onto the global quantization axis when that axis is enabled. Otherwise, uses the unsigned magnitude.
* `1`: Always uses the unsigned local magnetization magnitude in the built-in GGA gradient correction, independent of the global quantization axis. For Libxc functionals, `0` and `1` are equivalent.
* `2`: Uses the regularized spin densities $\rho_{\pm}=\frac{|n+\rho_{\mathrm{core}}|\pm\min(S_{\eta}(r),|n+\rho_{\mathrm{core}}|)}{2}$, where $n$ is the valence electron density, $\rho_{\mathrm{core}}$ is the NLCC core density, and $r=|\boldsymbol{m}|$. With $x=r/\eta$ and fixed $\eta=10^{-3}\,\mathrm{electrons}/\mathrm{bohr}^{3}$, the $C^2$ mapping is $S_{\eta}(r)=\eta x^3(3x^2-8x+6)$ for $r\lt\eta$, and $S_{\eta}(r)=r$ otherwise. GGA gradients use these mapped densities. This regularization affects both LDA and GGA and can change energies and magnetic responses.

When omitted, the value is `2` for `esolver_type=tddft` and `0` otherwise. Explicit values are preserved.)";
        item.default_value = "`2` for `esolver_type=tddft`; `0` otherwise";
        item.unit = "";
        item.domain.set_choices({"0", "1", "2"});
        read_sync_int(input.gga_grad);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (!item.is_read() && para.inp.esolver_type == "tddft")
            {
                para.input.gga_grad = 2;
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("smearing_method");
        item.annotation = "type of smearing_method: gauss; fd; fixed; mp; mp2; mv";
        item.category = "Electronic structure";
        item.type = "String";
        item.description = R"(It indicates which occupation and smearing method is used in the calculation.
* fixed: fixed occupations (available for non-coductors only)
* gauss or gaussian: Gaussian smearing method.
* mp: methfessel-paxton smearing method; recommended for metals.
* mp2: 2-nd methfessel-paxton smearing method; recommended for metals.
* mv or cold: marzari-vanderbilt smearing method.
* fd: Fermi-Dirac smearing method: and smearing_sigma below is the temperature (in Ry).)";
        item.default_value = "gauss";
        item.unit = "";
        read_sync_string(input.smearing_method);
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            const std::vector<std::string> methods = {"gauss", "gaussian", "fd", "fermi-dirac", "fixed", "mp", "mp2",
                "mp3"
                "marzari-vanderbilt",
                "cold", "mv"};
            if (std::find(methods.begin(), methods.end(), para.input.smearing_method) == methods.end())
            {
                const std::string warningstr = nofound_str(methods, "smearing_method");
                ModuleBase::WARNING_QUIT("ReadInput", warningstr);
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("smearing_sigma");
        item.annotation = "energy range for smearing";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "Energy range for smearing.";
        item.default_value = "0.015";
        item.unit = "Ry";
        read_sync_double(input.smearing_sigma);
        this->add_item(item);
    }
    {
        // Energy range for smearing,
        //`smearing_sigma` = 1/2 *kB* `smearing_sigma_temp`.
        // NOTE: Use 'item' as the variable name for automatic documentation generation.
        Input_Item item("smearing_sigma_temp");
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "Energy range for smearing, smearing_sigma = 1/2 kB smearing_sigma_temp.";
        item.default_value = "2 * smearing_sigma / kB.";
        item.unit = "K";
        item.read_value = [](const Input_Item &item, Parameter &para)
        { para.input.smearing_sigma = 3.166815e-6 * doublevalue; };
        // only to set smearing_sigma, so no need to write to output INPUT file
        // or bcast.
        this->add_item(item);
    }
    {
        Input_Item item("mixing_type");
        item.annotation = "plain; pulay; broyden";
        item.category = "Electronic structure";
        item.type = "String";
        item.description = R"(Charge mixing methods.
* plain: Just simple mixing.
* pulay: Standard Pulay method. P. Pulay Chemical Physics Letters, (1980)
* broyden: Simplified modified Broyden method. D.D. Johnson Physical Review B (1988)

In general, the convergence of the Broyden method is slightly faster than that of the Pulay method.)";
        item.default_value = "broyden";
        item.unit = "";
        read_sync_string(input.mixing_mode);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_beta");
        item.domain.set_rule("value>=0");
        item.annotation = "mixing parameter: 0 means no new charge";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description =
            R"(In general, the formula of charge mixing can be written as rho_new = rho_old + mixing_beta * drho, where rho_new represents the new charge density after charge mixing, rho_old represents the charge density in previous step, drho is obtained through various mixing methods, and mixing_beta is set by this parameter. A lower value of 'mixing_beta' results in less influence of drho on rho_new, making the self-consistent field (SCF) calculation more stable. However, it may require more steps to achieve convergence. We recommend the following options:
* 0.8: nspin=1
* 0.4: nspin=2 and nspin=4
* 0: keep charge density unchanged, usually used for restarting with init_chg=file or testing.
* 0.1 or less: if convergence of SCF calculation is difficult to reach, please try 0 < mixing_beta < 0.1.
A progressive tuning strategy might help, for example, 0.4 -> 0.1 -> 0.025.

Note: For low-dimensional large systems, the setup of mixing_beta=0.1, mixing_ndim=20, and mixing_gg0=1.0 usually works well.

For spin-polarized calculations (nspin=2 or nspin=4) that are difficult to converge, try reducing both mixing_beta and mixing_beta_mag simultaneously, e.g., mixing_beta=0.1 and mixing_beta_mag=0.1 or lower.)";
        item.default_value = "0.8 for nspin=1, 0.4 for nspin=2 and nspin=4.";
        item.unit = "";
        read_sync_double(input.mixing_beta);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.mixing_beta < 0.0)
            {
                if (para.input.nspin == 1)
                {
                    para.input.mixing_beta = 0.8;
                }
                else if (para.input.nspin == 2)
                {
                    para.input.mixing_beta = 0.4;
                }
                else if (para.input.nspin == 4) // I will add this
                {
                    para.input.mixing_beta = 0.4;
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("mixing_beta_mag");
        item.domain.set_rule("value>=0");
        item.domain.set_active_when("nspin in [2, 4]");
        item.annotation = "mixing parameter for magnetic density";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(Mixing parameter of magnetic density.

An explicit nonnegative value is preserved even when mixing_beta is omitted.

If SCF convergence is difficult with spin polarization (nspin=2 or nspin=4), try reducing both mixing_beta and mixing_beta_mag simultaneously, e.g., mixing_beta=0.1 and mixing_beta_mag=0.1 or lower.)";

        item.default_value = "4*mixing_beta, but the maximum value is 1.6.";
        item.unit = "";
        read_sync_double(input.mixing_beta_mag);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.mixing_beta_mag < 0.0)
            {
                if (para.input.nspin == 2 || para.input.nspin == 4)
                {
                    if (para.input.mixing_beta <= 0.4)
                    {
                        para.input.mixing_beta_mag = 4 * para.input.mixing_beta;
                    }
                    else
                    {
                        para.input.mixing_beta_mag = 1.6; // 1.6 can be discussed
                    }
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("mixing_ndim");
        item.annotation = "mixing dimension in pulay or broyden";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description =
            R"(It indicates the mixing dimensions in Pulay or Broyden. Pulay and Broyden method use the density from previous mixing_ndim steps and do a charge mixing based on this density.

For systems that are difficult to converge, one could try increasing the value of 'mixing_ndim' to enhance the stability of the self-consistent field (SCF) calculation.)";
        item.default_value = "8";
        item.unit = "";
        read_sync_int(input.mixing_ndim);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_restart");
        item.annotation = "threshold to restart mixing during SCF";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "If the density difference between input and output drho is smaller than mixing_restart, "
                           "SCF will restart at next step which means SCF will restart by using output charge density "
                           "from perivos iteration as input charge density directly, and start a new mixing. Notice "
                           "that mixing_restart will only take effect once in one SCF.";
        item.default_value = "0";
        item.unit = "";
        read_sync_double(input.mixing_restart);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.sc_mag_switch == 1)
            { // for DeltaSpin calculation, the mixing_restart should be same as sc_scf_thr
                if (para.input.sc_scf_thr != 10.0)
                {
                    para.input.mixing_restart = para.input.sc_scf_thr;
                }
                else
                { // no mixing_restart until oscillation happen in PW base
                    para.input.mixing_restart = para.input.scf_thr / 10.0;
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("mixing_dmr");
        item.annotation = "whether to mix real-space density matrix";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = "At n-th iteration which is calculated by drho<mixing_restart, SCF will start a mixing for "
                           "real-space density matrix by using the same coefficiences as the mixing of charge density.";
        item.default_value = "false";
        item.unit = "";
        item.set_availability("mixing_restart>0");
        read_sync_bool(input.mixing_dmr);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_gg0");
        item.annotation = "mixing parameter in kerker";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(Controls the Kerker preconditioner for charge-density mixing.
* >0: Enables Kerker scaling to suppress long-wavelength (small-G) charge-density fluctuations. Setting mixing_gg0 = 1.0 is normally a good starting point. This setting has no effect when mixing_beta <= 0.1 because the charge-density Kerker preconditioner is bypassed.
* 0: No Kerker scaling is performed.

For systems that are difficult to converge, particularly metallic systems, enabling Kerker scaling may aid in achieving convergence.)";
        item.default_value = "1.0";
        item.unit = "";
        read_sync_double(input.mixing_gg0);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_gg0_mag");
        item.annotation = "mixing parameter in kerker";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description =
            R"(Controls the Kerker preconditioner for magnetic-density mixing. It is disabled by default and is generally only recommended for systems whose magnetic density is difficult to converge.

An explicit value is preserved even when mixing_beta is omitted.

The magnetic-density Kerker preconditioner is bypassed when mixing_beta_mag <= 0.1, so mixing_gg0_mag has no effect in that regime. It is also unavailable when the charge-density Kerker preconditioner itself is bypassed.)";
        item.default_value = "0.0";
        item.unit = "";
        read_sync_double(input.mixing_gg0_mag);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_gg0_min");
        item.annotation = "the minimum kerker coefficient";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description =
            R"(Sets the lower bound used by the Kerker filter. The lower bound is evaluated as mixing_gg0_min / mixing_beta for charge-density mixing and mixing_gg0_min / mixing_beta_mag for magnetic-density mixing.

In the current implementation, the automatic bypass thresholds are fixed independently of mixing_gg0_min: charge-density Kerker is bypassed when mixing_beta <= 0.1, and magnetic-density Kerker is bypassed when mixing_beta_mag <= 0.1. Changing mixing_gg0_min does not change these thresholds or re-enable Kerker.)";
        item.default_value = "0.1";
        item.unit = "";
        read_sync_double(input.mixing_gg0_min);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_angle");
        item.annotation = "angle mixing parameter for non-colinear calculations";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description =
            R"(Normal broyden mixing can give the converged result for a given magnetic configuration. If one is not interested in the energies of a given magnetic configuration but wants to determine the ground state by relaxing the magnetic moments' directions, one cannot rely on the standard Broyden mixing algorithm. To enhance the ability to find correct magnetic configuration for non-colinear calculations, ABACUS implements a promising mixing method proposed by J. Phys. Soc. Jpn. 82 (2013) 114706. Here, mixing_angle is the angle mixing parameter. In fact, only mixing_angle=1.0 is implemented currently.
* <=0: Normal broyden mixing
* >0: Angle mixing for the modulus with mixing_angle=1.0)";
        item.default_value = "-10.0";
        item.unit = "";
        item.set_availability("nspin==4");
        read_sync_double(input.mixing_angle);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_tau");
        item.annotation = "whether to mix tau in mGGA calculation";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = R"(Whether to mix the kinetic energy density.
* True: The kinetic energy density will also be mixed. It seems for general cases, SCF converges fine even without this mixing. However, if there is difficulty in converging SCF for meta-GGA, it might be helpful to turn this on.
* False: The kinetic energy density will not be mixed.

This setting takes effect only when the selected exchange-correlation functional uses the kinetic energy density, such as TB09 or a meta-GGA functional.)";
        item.default_value = "True for TB09 SCF, False otherwise.";
        item.unit = "";
        read_sync_bool(input.mixing_tau);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (!item.is_read() && para.input.calculation == "scf" &&
                FmtCore::upper(para.input.dft_functional) == "TB09")
            {
                para.input.mixing_tau = true;
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("mixing_dftu");
        item.annotation = "whether to mix occ_mat in DFT+U calculation";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = R"(Whether to mix the occupation matrices.
* True: The occupation matrices will also be mixed by plain mixing. From experience this is not very helpful if the +U calculation does not converge.
* False: The occupation matrices will not be mixed.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("dft_plus_u==1");
        read_sync_bool(input.mixing_dftu);
        this->add_item(item);
    }
    {
        Input_Item item("gamma_only");
        item.annotation = "Only for localized orbitals set and gamma point. If "
                          "set to 1, a fast algorithm is used";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = R"(Whether to use gamma_only algorithm.
* 0: more than one k-point is used and the ABACUS is slower compared to the gamma only algorithm.
* 1: ABACUS uses gamma only, the algorithm is faster and you don't need to specify the k-points file.

Note: If gamma_only is set to 1, the KPT file will be overwritten. So make sure to turn off gamma_only for multi-k calculations.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.gamma_only);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.basis_type == "pw" && para.input.gamma_only)
            {
                para.input.gamma_only = false;
                GlobalV::ofs_warning << " WARNING : gamma_only has not been implemented for pw yet" << std::endl;
                GlobalV::ofs_warning << "gamma_only is not supported in the pw model" << std::endl;
                GlobalV::ofs_warning << " the INPUT parameter gamma_only has been reset to 0" << std::endl;
                GlobalV::ofs_warning << " and a new KPT is generated with gamma point as the only k point" << std::endl;
                GlobalV::ofs_warning << " Auto generating k-points file: " << para.input.kpoint_file << std::endl;
                std::ofstream ofs(para.input.kpoint_file.c_str());
                ofs << "K_POINTS" << std::endl;
                ofs << "0" << std::endl;
                ofs << "Gamma" << std::endl;
                ofs << "1 1 1 0 0 0" << std::endl;
                ofs.close();
            }
            if (para.input.basis_type == "lcao" && para.input.gamma_only)
            {
                if (para.input.nspin == 4)
                {
                    ModuleBase::WARNING_QUIT(
                        "NOTICE", "nspin=4 (soc or noncollinear-spin) does not support gamma\n only calculation");
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("scf_nmax");
        item.annotation = "number of electron iterations";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description =
            "Maximum number of electronic self-consistency iterations. In PW and LCAO RT-TDDFT, this controls "
            "initial-state calculations; real-time propagation uses the independent `td_scf_nmax` limit.";
        item.default_value = "100";
        item.unit = "";
        read_sync_int(input.scf_nmax);
        this->add_item(item);
    }
    {
        Input_Item item("scf_thr");
        item.domain.set_rule("value>=0");
        item.annotation = "charge density error";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description =
            "The charge-density threshold for electronic iteration. For LCAO, 1e-6 may be accurate enough. "
            "For TB09, the integrated absolute kinetic-energy density residual per electron, in Ry, must "
            "also be smaller than this numerical threshold. In non-self-consistent (nscf) calculations "
            "with the plane-wave basis, scf_thr also sets the diagonalization (eigenvalue) convergence "
            "threshold: diag_ethr is 0.1*scf_thr/nelec clamped to [1e-13, 1e-2]. Use a tighter scf_thr "
            "(e.g. 1e-9 or smaller) when converged band energies are required.";
        item.default_value = "1.0e-9 (plane-wave basis), or 1.0e-7 (localized atomic orbital basis).";
        item.unit = "Ry if scf_thr_type=1, dimensionless if scf_thr_type=2";
        read_sync_double(input.scf_thr);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.scf_thr == -1.0)
            {
                if (para.input.basis_type == "lcao" || para.input.basis_type == "lcao_in_pw")
                {
                    para.input.scf_thr = 1.0e-7;
                }
                else if (para.input.basis_type == "pw" && para.input.calculation != "nscf")
                {
                    para.input.scf_thr = 1.0e-9;
                }
                else if (para.input.basis_type == "pw" && para.input.calculation == "nscf")
                {
                    para.input.scf_thr = 1.0e-6;
                    // In NSCF calculation, the diagonalization threshold is set
                    // to 0.1*scf/nelec. In other words, the scf_thr is used to
                    // control diagonalization convergence threthod in NSCF. In
                    // this case, the default 1.0e-9 is too strict. renxi
                    // 20230908
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("scf_ene_thr");
        item.annotation = "total energy error threshold";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "It's the energy threshold for electronic iteration. It represents the total energy error "
                           "between two sequential densities from electronic iterations.";
        item.default_value = "-1.0. If the user does not set this parameter, it will not take effect.";
        item.unit = "eV";
        read_sync_double(input.scf_ene_thr);
        this->add_item(item);
    }
    {
        Input_Item item("scf_thr_type");
        item.domain.set_choices({"1", "2"});
        item.annotation = "type of the criterion of scf_thr, 1: reci drho for "
                          "pw, 2: real drho for lcao";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = R"(Choose the calculation method of convergence criterion.
* 1: the criterion is defined in reciprocal space, which is used in SCF of PW basis with unit Ry.
* 2: the criterion is defined in real space, where is the number of electron, which is used in SCF of LCAO with unit dimensionless.)";
        item.default_value = "1 (plane-wave basis), or 2 (localized atomic orbital basis).";
        item.unit = "";
        read_sync_int(input.scf_thr_type);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.scf_thr_type == -1)
            {
                if (para.input.basis_type == "lcao" || para.input.basis_type == "lcao_in_pw")
                {
                    para.input.scf_thr_type = 2;
                }
                else if (para.input.basis_type == "pw")
                {
                    para.input.scf_thr_type = 1;
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("scf_os_stop");
        item.annotation = "whether to stop scf when oscillation is detected";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description =
            R"(For systems that are difficult to converge, the SCF process may exhibit oscillations in charge density, preventing further progress toward the specified convergence criteria and resulting in continuous oscillation until the maximum number of steps is reached; this greatly wastes computational resources. To address this issue, this function allows ABACUS to terminate the SCF process early upon detecting oscillations, thus reducing subsequent meaningless calculations. The detection of oscillations is based on the slope of the logarithm of historical drho values. To this end, Least Squares Method is used to calculate the slope of the logarithmically taken drho for the previous scf_os_ndim iterations. If the calculated slope is larger than scf_os_thr, stop the SCF.

* 0: The SCF will continue to run regardless of whether there is oscillation or not.
* 1: If the calculated slope is larger than scf_os_thr, stop the SCF.)";
        item.default_value = "false";
        item.unit = "";
        read_sync_bool(input.scf_os_stop);
        this->add_item(item);
    }
    {
        Input_Item item("scf_os_thr");
        item.domain.set_rule("value<0");
        item.annotation = "charge density threshold for oscillation";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "The slope threshold to determine if the SCF is stuck in a charge density oscillation. If "
                           "the calculated slope is larger than scf_os_thr, stop the SCF.";
        item.default_value = "-0.01";
        item.unit = "";
        read_sync_double(input.scf_os_thr);
        this->add_item(item);
    }
    {
        Input_Item item("scf_os_ndim");
        item.annotation = "number of old iterations used for oscillation detection";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = "To determine the number of old iterations' drho used in slope calculations.";
        item.default_value = "mixing_ndim";
        item.unit = "";
        read_sync_int(input.scf_os_ndim);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.scf_os_ndim <= 0) // default value
            {
                para.input.scf_os_ndim = para.input.mixing_ndim;
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("sc_os_ndim");
        item.annotation = "number of old iterations used for oscillation detection, for Spin-Constrained DFT";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = "To determine the number of old iterations to judge oscillation, it occured, more accurate "
                           "lambda with DeltaSpin method would be calculated, only for PW base.";
        item.default_value = "5";
        item.unit = "";
        read_sync_int(input.sc_os_ndim);
        this->add_item(item);
    }
    {
        Input_Item item("lspinorb");
        item.annotation = "consider the spin-orbit interaction";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = R"(Whether to consider spin-orbit coupling (SOC) effect in the calculation.
* True: Consider spin-orbit coupling effect. When enabled:
  * nspin must be explicitly set to 4 (noncollinear spin representation)
  * Symmetry is automatically disabled (SOC breaks inversion symmetry)
  * Requires full-relativistic pseudopotentials with has_so=true in the UPF header
* False: Do not consider spin-orbit coupling effect.
* Common Error: "no soc upf used for lspinorb calculation" - ensure you are using full-relativistic pseudopotentials)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.lspinorb);
        this->add_item(item);
    }
    {
        Input_Item item("noncolin");
        item.annotation = "using non-collinear-spin";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description =
            R"(Whether to allow non-collinear magnetic moments, where magnetization can point in arbitrary directions (x, y, z components) rather than being constrained to the z-axis.
* True: Allow non-collinear polarization. When enabled:
  * nspin must be explicitly set to 4
  * Wave function dimension is doubled (npol=2), and the number of occupied states is doubled
  * Charge density has 4 components (Pauli spin matrices)
  * Cannot be used with gamma_only=true
  * Can be combined with lspinorb=true for SOC effects with non-collinear magnetism
* False: Do not allow non-collinear polarization (magnetization constrained to z-axis).
* Relationship with lspinorb:
  * noncolin=0, lspinorb=1: SOC with z-axis magnetism only (for non-magnetic materials with SOC)
  * noncolin=1, lspinorb=0: Non-collinear magnetism without SOC
  * noncolin=1, lspinorb=1: Both non-collinear magnetism and SOC
* Note: When nspin=4 and noncolin=0, only the z component of the initial magnetization in STRU is used; x/y components are ignored and a warning is printed.
* Note: When nspin=4 and no initial magnetization is set in STRU, the calculation starts from zero magnetic moment; no automatic magnetization is assigned.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.noncolin);
        this->add_item(item);
    }
    {
        Input_Item item("soc_lambda");
        item.annotation = "The fraction of SOC based on scalar relativity (SR) of the pseudopotential";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description =
            R"(Modulates the strength of spin-orbit coupling effect. Sometimes, for some real materials, both scalar-relativistic and full-relativistic pseudopotentials cannot describe the exact spin-orbit coupling. Artificial modulation may help in such cases.

soc_lambda, which has value range [0.0, 1.0], is used to modulate SOC effect:
* soc_lambda 0.0: Scalar-relativistic case (no SOC)
* soc_lambda 1.0: Full-relativistic case (full SOC)
* Intermediate values: Partial-relativistic SOC (interpolation between scalar and full)

Use case: When experimental or high-level theoretical results suggest that the SOC effect is weaker or stronger than what full-relativistic pseudopotentials predict, you can adjust this parameter to match the target behavior.)";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("lspinorb==true");
        read_sync_double(input.soc_lambda);
        this->add_item(item);
    }
    {
        Input_Item item("dfthalf_type");
        item.domain.set_choices({"0", "1"});
        item.annotation = "DFT-1/2 type, 0:off; 1:shell DFT-1/2";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = "DFT-1/2 type:\n* 0: DFT-1/2 is off.\n* 1: Shell DFT-1/2 method is used.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.dfthalf_type);
        this->add_item(item);
    }
    {
        Input_Item item("pw_diag_thr");
        item.annotation = "initial convergence threshold for iterative diagonalization";
        item.category = "Plane wave related variables";
        item.type = "Real";
        item.description = "Initial diagonalization threshold for cg/dav/dav_subspace/bpcg/lobpcg, updated "
                           "automatically during SCF. For plane-wave NSCF calculations, choose a value <= 1e-3.";
        item.default_value = "0.01";
        item.unit = "";
        read_sync_double(input.pw_diag_thr);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.calculation == "get_s" && para.input.basis_type == "pw")
            {
                if (para.input.pw_diag_thr > 1.0e-3)
                {
                    para.input.pw_diag_thr = 1.0e-5;
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("diago_smooth_ethr");
        item.annotation = "smooth ethr for iter methods";
        item.category = "Plane wave related variables";
        item.type = "Boolean";
        item.description = "If TRUE, relax diagonalization thresholds for nearly empty bands to reduce work in "
                           "ground-state SCF. If FALSE, use the same threshold for all bands.";
        item.default_value = "false";
        item.unit = "";
        read_sync_bool(input.diago_smooth_ethr);
        this->add_item(item);
    }
    {
        Input_Item item("use_k_continuity");
        item.domain.add_requirement(
            "use_k_continuity==true",
            "basis_type==pw and calculation!=nscf and kpar==1 and nspin!=2 and esolver_type!=sdft");
        item.annotation = "whether to use k-point continuity for initializing wave functions";
        item.category = "Plane wave related variables";
        item.type = "Boolean";
        item.description = "If TRUE, the wavefunctions at k-point will be initialized from the converged wavefunctions "
                           "at the nearest k-point, which can speed up the SCF convergence. Only works for PW basis.";
        item.default_value = "false";
        item.unit = "";
        item.set_availability("basis_type==pw");
        read_sync_bool(input.use_k_continuity);
        this->add_item(item);
    }
    {
        Input_Item item("pw_diag_nmax");
        item.annotation = "maximum iterations per iterative diagonalization attempt";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = "Maximum number of iterations per diagonalization attempt.";
        item.default_value = "50";
        item.domain.set_rule("value>0");
        item.unit = "";
        item.set_availability("basis_type==pw and ks_solver in [cg, dav, dav_subspace, bpcg, lobpcg]");
        read_sync_int(input.pw_diag_nmax);
        this->add_item(item);
    }
    {
        Input_Item item("pw_diag_ndim");
        item.annotation = "dimension of workspace for Davidson diagonalization";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = "Only useful when you use ks_solver = dav or ks_solver = dav_subspace. It indicates "
                           "dimension of workspace(number of wavefunction packets, at least 2 needed) for the Davidson "
                           "method. A larger value may yield a smaller number of iterations in the algorithm but uses "
                           "more memory and more CPU time in subspace diagonalization.";
        item.default_value = "4";
        item.unit = "";
        read_sync_int(input.pw_diag_ndim);
        this->add_item(item);
    }
    {
        Input_Item item("lobpcg_locking");
        item.domain.set_choices({"hard", "soft"});
        item.annotation = "locking policy for LOBPCG";
        item.category = "Plane wave related variables";
        item.type = "String";
        item.description =
            R"(The default hard keeps converged bands fixed to reduce computation. With soft, these bands continue to be refined, which can help when closely spaced bands converge slowly, with more work per iteration.)";
        item.default_value = "hard";
        item.unit = "";
        item.set_availability("basis_type==pw and ks_solver==lobpcg");
        read_sync_string(input.lobpcg_locking);
        this->add_item(item);
    }
    {
        Input_Item item("diago_cg_prec");
        item.annotation = "diago_cg_prec";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = "Preconditioner type for conjugate gradient diagonalization method.";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.diago_cg_prec);
        this->add_item(item);
    }

    // LCAO
    {
        Input_Item item("nb2d");
        item.domain.set_rule("value>=0");
        item.annotation = "matrix 2d division";
        item.category = "System variables";
        item.type = "Integer";
        item.description = "In LCAO calculations, the Hamiltonian and overlap matrices are distributed across 2D "
                           "processor grid. This parameter controls the 2D block size for distribution.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.nb2d);
        this->add_item(item);
    }
    {
        Input_Item item("lmaxmax");
        item.annotation = "maximum of l channels used";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "If not equals to 2, then the maximum l channels on LCAO is set to lmaxmax. If 2, then the "
                           "number of l channels will be read from the LCAO data sets. Normally no input should be "
                           "supplied for this variable so that it is kept as its default.";
        item.default_value = "2.";
        item.unit = "";
        read_sync_int(input.lmaxmax);
        this->add_item(item);
    }
    {
        Input_Item item("lcao_ecut");
        item.annotation = "energy cutoff for LCAO";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Real";
        item.description = "Energy cutoff (in Ry) for two-center integrals in LCAO. The two-center integration table "
                           "are obtained via a k space integral whose upper limit is about sqrt(lcao_ecut).";
        item.default_value = "ecutwfc";
        item.unit = "";
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.lcao_ecut == 0 && para.input.basis_type == "lcao")
            {
                para.input.lcao_ecut = para.input.ecutwfc;
                ModuleBase::GlobalFunc::AUTO_SET("lcao_ecut", para.input.ecutwfc);
            }
        };
        read_sync_double(input.lcao_ecut);
        this->add_item(item);
    }
    {
        Input_Item item("lcao_dk");
        item.annotation = "delta k for 1D integration in LCAO";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Real";
        item.description = "the interval of k points for two-center integrals. The two-center integration table are "
                           "obtained via a k space integral on a uniform grid with spacing lcao_dk.";
        item.default_value = "0.01";
        item.unit = "Bohr";
        read_sync_double(input.lcao_dk);
        this->add_item(item);
    }
    {
        Input_Item item("lcao_dr");
        item.annotation = "delta r for 1D integration in LCAO";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Real";
        item.description = "r spacing of the integration table of two-center integrals.";
        item.default_value = "0.01";
        item.unit = "Bohr";
        read_sync_double(input.lcao_dr);
        this->add_item(item);
    }
    {
        Input_Item item("lcao_rmax");
        item.annotation = "max R for 1D two-center integration table";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Real";
        item.description = "Maximum distance for the two-center integration table.";
        item.default_value = "30";
        item.unit = "Bohr";
        read_sync_double(input.lcao_rmax);
        this->add_item(item);
    }
    {
        Input_Item item("search_radius");
        item.annotation = "input search radius (Bohr)";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Real";
        item.description = "Searching radius in finding the neighbouring atoms. By default the radius will be "
                           "automatically determined by the cutoffs of orbitals and nonlocal beta projectors.";
        item.default_value = "-1";
        item.unit = "Bohr";
        read_sync_double(input.search_radius);
        this->add_item(item);
    }
    {
        Input_Item item("bx");
        item.domain.set_rule("value>=0 and value<=10");
        item.annotation = "division of an element grid in FFT grid along x";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "In the matrix operation of grid integral, bx/by/bz grids (in x, y, z directions) are "
                           "treated as a whole as a matrix element. A different value will affect the calculation "
                           "speed. The default is 0, which means abacus will automatically calculate these values.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.bx);
        this->add_item(item);
    }
    {
        Input_Item item("by");
        item.domain.set_rule("value>=0 and value<=10");
        item.annotation = "division of an element grid in FFT grid along y";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "In the matrix operation of grid integral, bx/by/bz grids (in x, y, z directions) are "
                           "treated as a whole as a matrix element. A different value will affect the calculation "
                           "speed. The default is 0, which means abacus will automatically calculate these values.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.by);
        this->add_item(item);
    }
    {
        Input_Item item("bz");
        item.domain.set_rule("value>=0 and value<=10");
        item.annotation = "division of an element grid in FFT grid along z";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "In the matrix operation of grid integral, bx/by/bz grids (in x, y, z directions) are "
                           "treated as a whole as a matrix element. A different value will affect the calculation "
                           "speed. The default is 0, which means abacus will automatically calculate these values.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.bz);
        this->add_item(item);
    }
    {
        Input_Item item("elpa_num_thread");
        item.annotation = "Number of threads need to use in elpa";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "Number of threads used in one elpa calculation.\n\nIf the number is below 0 or 0 or beyond "
                           "the max number of threads, all elpa calculation will be using all mpi threads";
        item.default_value = "-1";
        item.unit = "";
        read_sync_int(input.elpa_num_thread);
        this->add_item(item);
    }
    {
        Input_Item item("num_stream");
        item.annotation = "the nstream in compute the LCAO with CUDA";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "The number of CUDA streams used in LCAO calculations with GPU acceleration.";
        item.default_value = "4";
        item.unit = "";
        read_sync_int(input.nstream);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_nao_ecut");
        item.annotation = "energy cutoff for spherical bessel functions(Ry)";
        item.category = "NAOs";
        item.type = "String";
        item.description =
            "\"Energy cutoff\" (in Ry) of spherical Bessel functions. The number of spherical Bessel functions that "
            "constitute the radial parts of NAOs is determined by sqrt(bessel_nao_ecut)*bessel_nao_rcut/.";
        item.default_value = "ecutwfc";
        item.unit = "";
        read_sync_string(input.bessel_nao_ecut);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.bessel_nao_ecut == "default")
            {
                para.input.bessel_nao_ecut = std::to_string(para.input.ecutwfc);
            }
        };
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            if (std::stod(para.input.bessel_nao_ecut) < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "bessel_nao_ecut must >= 0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("bessel_nao_tolerence");
        item.annotation = "tolerence for spherical bessel root";
        item.category = "NAOs";
        item.type = "Real";
        item.description = "Tolerance when searching for the zeros of spherical Bessel functions.";
        item.default_value = "1.0e-12";
        item.unit = "";
        read_sync_double(input.bessel_nao_tolerence);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_nao_rcut");
        item.annotation = "radial cutoff for spherical bessel functions(a.u.)";
        item.category = "NAOs";
        item.type = "Vector of Real (N values)";
        item.description =
            "Cutoff radius (in Bohr) and the common node of spherical Bessel functions used to construct the NAOs.";
        item.default_value = "6.0";
        item.unit = "";
        item.read_value = [](const Input_Item &item, Parameter &para)
        {
            size_t count = item.get_size();
            for (int i = 0; i < count; i++)
            {
                para.input.bessel_nao_rcuts.push_back(std::stod(item.str_values[i]));
            }
        };
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            for (double rcut : para.input.bessel_nao_rcuts)
            {
                if (rcut < 0)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "bessel_nao_rcut must >= 0");
                }
            }
        };
        sync_doublevec(input.bessel_nao_rcuts, para.input.bessel_nao_rcuts.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_nao_smooth");
        item.annotation = "spherical bessel smooth or not";
        item.category = "NAOs";
        item.type = "Boolean";
        item.description = "If True, NAOs will be smoothed near the cutoff radius. See bessel_nao_rcut and "
                           "bessel_nao_sigma for parameters.";
        item.default_value = "True";
        item.unit = "";
        read_sync_bool(input.bessel_nao_smooth);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_nao_sigma");
        item.annotation = "spherical bessel smearing_sigma";
        item.category = "NAOs";
        item.type = "Real";
        item.description = "Smoothing range (in Bohr). See also bessel_nao_smooth.";
        item.default_value = "0.1";
        item.unit = "";
        read_sync_double(input.bessel_nao_sigma);
        this->add_item(item);
    }
}
} // namespace ModuleIO
