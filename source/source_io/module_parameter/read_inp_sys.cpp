#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/module_device/device.h"

#include <unistd.h>
#include <algorithm>

namespace ModuleIO
{
namespace
{
void parse_init_wfc(const std::vector<std::string>& values, Input_para& input)
{
    if (values.empty() || values.size() > 2)
    {
        ModuleBase::WARNING_QUIT("ReadInput", "init_wfc accepts one or two values");
    }

    const std::vector<std::string> valid_methods
        = {"atomic", "atomic+random", "random", "nao", "nao+random", "file"};
    if (std::find(valid_methods.begin(), valid_methods.end(), values[0]) == valid_methods.end())
    {
        ModuleBase::WARNING_QUIT("ReadInput", nofound_str(valid_methods, "init_wfc"));
    }

    input.init_wfc = values[0];
    input.init_wfc_file_format.clear();
    if (input.init_wfc != "file")
    {
        if (values.size() == 2)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "only init_wfc file accepts a second value");
        }
        return;
    }

    if (values.size() == 2)
    {
        if (values[1] != "txt" && values[1] != "binary")
        {
            ModuleBase::WARNING_QUIT("ReadInput", "the init_wfc file format must be txt or binary");
        }
        input.init_wfc_file_format = values[1];
    }
}
} // namespace

// There are some examples:
// Generallly:
// {
//      Input_Item item("suffix");
//      item.annotation = "the name of main output directory";
//      read_sync_string(input.suffix);
//      this->add_item(item);
// }
//
// Specially:
// {
//      Input_Item item("kspacing");
//      item.annotation = "unit in 1/bohr, should be > 0, default is 0 which
//      means read KPT file";
//
//      item.read_value = [](const Input_Item& item, Parameter& para) {
//          para.input.kspacing[0] = std::stod(item.str_values[0]);
//          para.input.kspacing[1] = std::stod(item.str_values[1]);
//          para.input.kspacing[2] = std::stod(item.str_values[2]);
//      };
//
//      item.reset_value = [](const Input_Item& item, Parameter& para) {
//          if(para.input.kspacing[0] <= 0) para.input.kspacing[0] = 1;
//      };
//
//      item.check_value = [](const Input_Item& item, const Parameter& para)
//      {assert(para.input.kspacing[0]>0);};
//
//      item.get_final_value = [](Input_Item& item, const Parameter& para) {
//          item.final_value << para.input.kspacing[0] << " " <<
//          para.input.kspacing[1] << " " << para.input.kspacing[2];
//      };
//
//      add_doublevec_bcast(&Parameter::PARAMETER, N);
//      this->add_item(item);
//  }
void ReadInput::item_system()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("suffix");
        item.annotation = "the name of main output directory";
        item.category = "System variables";
        item.type = "String";
        item.description = "In each run, ABACUS will generate a subdirectory in the working directory. "
                          "This subdirectory contains all the information of the run. "
                          "The subdirectory name has the format: OUT.suffix, where the suffix is the name you can pick up for your convenience.";
        item.default_value = "ABACUS";
        read_sync_string(input.suffix);
        this->add_item(item);
    }
    {
        Input_Item item("ntype");
        item.annotation = "atom species number";
        item.category = "System variables";
        item.type = "Integer";
        item.description = "Number of different atom species in the calculation.";
        item.default_value = "0";
        // check of ntype is done in check_ntype
        read_sync_int(input.ntype);
        this->add_item(item);
    }
    {
        Input_Item item("cell_replica");
        item.annotation = "replicate the input structure along the three lattice vectors";
        item.category = "System variables";
        item.type = "Three Integers";
        item.description = "Replicate the input STRU by Na, Nb, and Nc along its lattice vectors for "
                           "distributed MDCell workflows. This parameter is only used for classical potentials "
                           "or machine-learned interatomic potentials. The default is 1 1 1, which preserves "
                           "the input structure.";
        item.default_value = "1 1 1";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            if (item.str_values.size() != 3)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "cell_replica requires exactly three integers.");
            }
            for (int i = 0; i < 3; ++i)
            {
                para.input.cell_replica[i] = std::stoi(item.str_values[i]);
            }
        };
        item.check_value = [](const Input_Item&, const Parameter& para) {
            for (int i = 0; i < 3; ++i)
            {
                if (para.input.cell_replica[i] <= 0)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "cell_replica values must all be positive.");
                }
            }
        };
        sync_intvec(input.cell_replica, 3, 1);
        this->add_item(item);
    }
    {
        Input_Item item("calculation");
        item.domain.set_choices({"scf", "relax", "md", "cell-relax", "nscf", "get_s", "get_wf", "get_pchg", "gen_bessel", "gen_opt_abfs", "test_memory", "test_neighbour"});
        item.domain.add_requirement("calculation in [get_pchg, get_wf]", "basis_type!=pw");
        item.domain.add_requirement("calculation==gen_bessel", "basis_type==pw");
        item.annotation = "scf; relax; md; cell-relax; nscf; get_s; get_wf; get_pchg; gen_bessel; gen_opt_abfs; test_memory; test_neighbour";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Specify the type of calculation.

* scf: perform self-consistent electronic structure calculations
* nscf: perform non-self-consistent electronic structure calculations using a saved charge density. PW screened hybrids also require SCF binary wavefunctions and eig_occ.txt; see [hybrid NSCF](../elec_properties/hybrid_nscf.md).
* relax: perform structure relaxation calculations, the relax_nmax parameter depicts the maximal number of ionic iterations
* cell-relax: perform cell relaxation calculations
* md: perform molecular dynamics simulations
* get_pchg: obtain partial (band-decomposed) charge densities (for LCAO basis only). See out_pchg for more information
* get_wf: obtain real space wave functions (for LCAO basis only). See out_wfc_norm and out_wfc_re_im for more information
* get_s: obtain the overlap matrix formed by localized orbitals (for LCAO basis with multiple k points). The file name is OUT.${suffix}/sr_nao.csr, with the same file format as generated by out_hsr 1. When out_mat_l is enabled, the angular momentum matrices lrx_nao.csr, lry_nao.csr and lrz_nao.csr are also written, because they are built from the orbital tables and do not require an SCF cycle. When out_mat_p is enabled, the momentum operator matrices prx_nao.csr, pry_nao.csr and prz_nao.csr are also written; these include the gradient and nonlocal-pseudopotential commutator terms and likewise require no SCF cycle
* gen_bessel: generates projectors, i.e., a series of Bessel functions, for the DeePKS method (for LCAO basis only)
* gen_opt_abfs: generate opt-ABFs as discussed in this article
* test_memory: obtain a rough estimation of memory consumption for the calculation
* test_neighbour: obtain information of neighboring atoms (for LCAO basis only), please specify a positive search_radius manually)";
        item.default_value = "scf";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.calculation = strvalue;
            std::string& calculation = para.input.calculation;
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::string& calculation = para.input.calculation;
            std::vector<std::string> callist = {"scf",
                                                "relax",
                                                "md",
                                                "cell-relax",
                                                "nscf",
                                                "get_s",
                                                "get_wf",
                                                "get_pchg",
                                                "gen_bessel",
                                                "gen_opt_abfs",
                                                "test_memory",
                                                "test_neighbour"};
            if (std::find(callist.begin(), callist.end(), calculation) == callist.end())
            {
                const std::string warningstr = nofound_str(callist, "calculation");
                ModuleBase::WARNING_QUIT("ReadInput", warningstr);
            }
            if (calculation == "get_pchg" || calculation == "get_wf")
            {
                if (para.input.basis_type == "pw") // xiaohui add 2013-09-01
                {
                    ModuleBase::WARNING_QUIT("ReadInput",
                                             "calculate = get_pchg or get_wf "
                                             "is only availble for LCAO.");
                }
            }
            else if (calculation == "gen_bessel")
            {
                if (para.input.basis_type != "pw")
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "to generate descriptors, please use pw basis");
                }
            }
        };
        sync_string(input.calculation);
        this->add_item(item);
    }
    {
        Input_Item item("socket_driver");
        item.annotation = "run as a socket client for external drivers using the i-PI protocol";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = R"(If set to True, ABACUS keeps the calculation type as scf and receives atomic positions from an external driver through the i-PI socket protocol.

[NOTE] Use calculation = scf with socket_driver = True. ABACUS connects to the external i-PI server selected by ABACUS_SOCKET_ADDRESS. If ABACUS_SOCKET_ADDRESS is unset, ABACUS uses localhost:31415. The value can use one of two forms:
* host:port, for example localhost:31415 or 127.0.0.1:31415, opens a TCP connection to that host and port. Use this when the i-PI server listens on a TCP port.
* path:UNIX, for example /tmp/ipi_abacus_si:UNIX, opens a Unix-domain socket at the given filesystem path. The :UNIX suffix tells ABACUS that the preceding value is a local socket path rather than a TCP host name. This form only works on the same machine.
When using the ASE AbacusSocketIO interface, this environment variable is set automatically from the port or unixsocket calculator argument.)";
        item.description += R"(

Socket mode always computes energy. Force and stress extraction follows cal_force and cal_stress independently; disabled properties are sent as protocol padding and marked absent in the ABACUS i-PI extras metadata, not reported as physical zero values. This metadata extension is required for safe optional-property handling: a legacy response with empty extras is accepted only for energy-only use, while a generic client that ignores extras cannot distinguish padding from a computed zero. A non-converged ordinary SCF step is returned with scf_converged=false metadata so an external driver can choose its policy.

Constant-potential i-PI sessions use INIT electron metadata and CHGDATA before each POSDATA to set the total electron number. Use fixed-cell CPU double-precision norm-conserving PW/LCAO KSDFT with cal_force=1, cal_stress=0, symmetry=0 or -1, and nspin=1 or 2. CHGDATA flags are zero. Constant-potential electron control is incompatible with the energy-only Makov-Payne correction (assume_isolated=makov-payne). Each response contains the converged energy and forces, actual electron count, Fermi level, and requested work function. Set electron-control options in the i-PI electrons block. See the [i-PI examples and tests](https://github.com/zhangchenyu-USTC/i-pi_constant-potential/tree/abacus-develop-validation/examples/clients/abacus/validation).)";
        item.default_value = "False";
        read_sync_bool(input.socket_driver);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.socket_driver && para.input.calculation != "scf")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "socket_driver is only supported with calculation = scf.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("esolver_type");
        item.annotation = "the energy solver: ksdft, sdft, ofdft, tdofdft, tddft, lj, dp, ks-lr, lr, dfpt";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Choose the energy solver.
* `ksdft`: Kohn-Sham density functional theory.
* `ofdft`: Orbital-free density functional theory.
* `tdofdft`: Time-dependent orbital-free density functional theory.
* `sdft`: Stochastic density functional theory.
* `tddft`: Real-time time-dependent density functional theory (RT-TDDFT). Requires `calculation=md`.
* `lj`: Lennard-Jones potential.
* `dp`: Deep Potential (DP) model.
* `nep`: Neuroevolution potential (NEP).
* `snap`: Spectral Neighbor Analysis Potential (SNAP).
* `ks-lr`: Kohn-Sham density functional theory followed by linear-response time-dependent density functional theory (LR-TDDFT; under development).
* `lr`: Linear-response time-dependent density functional theory (LR-TDDFT) using precomputed Kohn-Sham orbitals (under development).
* `dfpt`: Density functional perturbation theory (DFPT; under development).

[NOTE] Excited-state forces (`cal_force = 1`) and atomic relaxation with `ks-lr` or `lr` currently require `gamma_only = 1` and pseudopotentials without nonlinear core correction (NLCC). NLCC core-density response-force and XC-kernel derivative terms are not implemented; these force requests are rejected after reading the pseudopotentials, before force evaluation. Multi-k spectra and spectra with NLCC pseudopotentials remain available with `cal_force = 0`. Ground-state forces are unaffected by this LR restriction.)";
        item.default_value = "ksdft";
        read_sync_string(input.esolver_type);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::vector<std::string> esolver_types = { "ksdft", "sdft", "ofdft", "tdofdft", "tddft", "lj", "dp", "nep", "snap", "lr", "ks-lr", "dfpt" };
            if (std::find(esolver_types.begin(), esolver_types.end(), para.input.esolver_type) == esolver_types.end())
            {
                const std::string warningstr = nofound_str(esolver_types, "esolver_type");
                ModuleBase::WARNING_QUIT("ReadInput", warningstr);
            }
            if (para.input.esolver_type == "tddft" && para.input.calculation != "md")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "esolver_type=tddft requires calculation=md.");
            }
            if (para.input.esolver_type == "dp" || para.input.esolver_type == "nep"
                || para.input.esolver_type == "snap")
            {
                if (access(para.input.mdp.pot_file.c_str(), 0) == -1)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "Can not find `pot_file` !");
                }
                if (para.input.esolver_type == "snap" && access(para.input.mdp.snap_param_file.c_str(), 0) == -1)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "Can not find `snap_param_file` !");
                }
            }
            // LR reads the ground state wave function from a separate SCF run,
            // so it cannot be combined with a self-consistent calculation.
            if (para.input.esolver_type == "lr" && para.input.calculation == "scf")
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "esolver_type=lr requires calculation=nscf (it reads the ground state "
                    "wave function computed by a separate SCF run); please set calculation=nscf.");
            }
            const bool is_lr = (para.input.esolver_type == "lr" || para.input.esolver_type == "ks-lr");
            const bool requests_lr_force = para.input.cal_force || para.input.calculation == "relax";
            if (is_lr && requests_lr_force && !para.input.gamma_only)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "LR-TDDFT excited-state forces and relaxation currently require gamma_only=1; "
                    "complex/multi-k gradients are not implemented. Use cal_force=0 for multi-k spectra.");
            }
            if (is_lr && para.input.calculation == "cell-relax")
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "LR-TDDFT has no excited-state stress, so calculation=cell-relax cannot be driven by it. "
                    "Use calculation=relax to relax the atomic positions at fixed cell.");
            }
            if (is_lr && para.input.calculation == "md")
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "excited-state MD is not supported: the non-adiabatic couplings between excited states "
                    "are not implemented, so a trajectory cannot switch surfaces at a crossing, and a "
                    "single-surface run would silently follow a fixed state index straight through one. "
                    "Use calculation=relax instead.");
            }
            if (para.input.esolver_type == "lr" && para.input.calculation == "relax")
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "esolver_type=lr reads a ground state from disk that belongs to one fixed geometry, "
                    "so it cannot follow moving ions. Use esolver_type=ks-lr, which runs the SCF itself "
                    "at every ionic step.");
            }
            if (para.input.esolver_type == "ks-lr" && para.input.calculation == "relax"
                && para.input.lr_solver == "spectrum")
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "lr_solver=spectrum only reads previously written excitation amplitudes; it solves "
                    "nothing, so it cannot produce gradients for a relaxation.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("symmetry");
        item.domain.set_choices({"-1", "0", "1"});
        item.annotation = "the control of symmetry";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Takes value 1, 0 or -1.
* -1: No symmetry will be considered. It is recommended to set -1 for non-colinear + soc calculations, where time reversal symmetry is broken sometimes.
* 0: Only time reversal symmetry would be considered in symmetry operations, which implied k point and -k point would be treated as a single k point with twice the weight.
* 1: Symmetry analysis will be performed to determine the type of Bravais lattice and associated symmetry operations (point groups, space groups, primitive cells, and irreducible k-points). For a magnetic system, the symmetry of the initial magnetic structure will be analyzed and preserved.

[NOTE] When symmetry is enabled (value 1), k-points are reduced to the irreducible Brillouin zone (IBZ). For explicit k-point lists with custom weights (see KPT file), the custom weights are preserved during symmetry reduction. For Monkhorst-Pack grids, uniform weights are used.)";
        item.default_value = "1 normally; 0 or -1 depending on the calculation and enabled features.";
        read_sync_string(input.symmetry);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.symmetry == "default")
            {
                if (para.input.lspinorb == 1)
                {
                    para.input.symmetry = "-1";
                }
                else if (para.input.gamma_only || para.input.calculation == "nscf" || para.input.calculation == "get_s"
                    || para.input.calculation == "get_pchg" || para.input.calculation == "get_wf")
                {
                    para.input.symmetry = "0"; // if md or exx, symmetry will be
                                               // force-set to 0 or -1 later
                }
                else
                {
                    para.input.symmetry = "1";
                }
            }
            if (para.input.calculation == "md")
            {
                para.input.symmetry = "0";
            }
            if (para.input.efield_flag)
            {
                para.input.symmetry = "0";
            }
            if (para.input.esolver_type == "tddft")
            {
                para.input.symmetry = "-1";
            }
            if (para.input.qo_switch)
            {
                para.input.symmetry = "-1"; // disable kpoint reduce
            }
            if (para.input.berry_phase)
            {
                para.input.symmetry = "-1"; // disable kpoint reduce
            }
            // Per-atom SCCS cavity widths can differ between equivalent atoms,
            // which the symmetry analysis does not see.
            const bool sccs_full = para.input.imp_sol == 2 && para.input.sccs_solvent_mode == "full";
            if (sccs_full && para.input.sccs_corespread.size() > 1 && para.input.symmetry == "1")
            {
                para.input.symmetry = "0";
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("symmetry_prec");
        item.annotation = "accuracy for symmetry";
        item.category = "System variables";
        item.type = "Real";
        item.description = "The accuracy for symmetry analysis. Typically, the default value is good enough, "
                          "but if the lattice parameters or atom positions in STRU file are not accurate enough, "
                          "this value should be enlarged.\n"
                          "[NOTE] Note: if calculation==cell_relax, this value can be dynamically changed "
                          "corresponding to the variation of accuracy of the lattice parameters and atom positions "
                          "during the relaxation.";
        item.default_value = "1.0e-6";
        item.unit = "Bohr";
        read_sync_double(input.symmetry_prec);
        this->add_item(item);
    }
    {
        Input_Item item("symmetry_autoclose");
        item.annotation = "whether to close symmetry automatically when error "
                          "occurs in symmetry analysis";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = "Control how to deal with error in symmetry analysis due to inaccurate lattice parameters "
                          "or atom positions in STRU file, especially useful when calculation==cell-relax\n"
                          "* False: quit with an error message\n"
                          "* True: automatically set symmetry to 0 and continue running without symmetry analysis";
        item.default_value = "True";
        item.set_availability("symmetry==1");
        read_sync_bool(input.symmetry_autoclose);
        this->add_item(item);
    }
    {
        Input_Item item("cal_force");
        item.annotation = "if calculate the force at the end of the electronic iteration";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = R"(If set to True, calculate the force at the end of the electronic iteration.
In socket_driver mode, this flag controls whether the returned frame advertises forces; it is not forced on by the socket protocol.)";
        item.default_value = "False";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            std::vector<std::string> use_force = {"cell-relax", "relax", "md"};
            std::vector<std::string> not_use_force = {"get_wf", "get_pchg", "get_s"};
            if (std::find(use_force.begin(), use_force.end(), para.input.calculation) != use_force.end())
            {
                if (!para.input.cal_force)
                {
                    ModuleBase::GlobalFunc::AUTO_SET("cal_force", "true");
                }
                para.input.cal_force = true;
            }
            else if (std::find(not_use_force.begin(), not_use_force.end(), para.input.calculation) != not_use_force.end())
            {
                if (para.input.cal_force)
                {
                    ModuleBase::GlobalFunc::AUTO_SET("cal_force", "false");
                }
                para.input.cal_force = false;
            }
        };
        read_sync_bool(input.cal_force);
        this->add_item(item);
    }
    {
        Input_Item item("kpar");
        item.annotation = "devide all processors into kpar groups and k points "
                          "will be distributed among";
        item.category = "System variables";
        item.type = "Integer";
        item.description = R"(Controls k-point parallelism. The value must be positive and should not exceed either the number of k-points or the number of MPI processes.
* For PW calculations, divide all MPI processes into persistent k-point pools. Each pool stores and processes a subset of the k-points.
* For LCAO calculations with lapack, genelpa, elpa, or scalapack_gvx, divide the diagonalization work into temporary k-point pools. After diagonalization, the eigenvalues and distributed wavefunctions are restored for all k-points before occupations, density matrices, and output are evaluated.
* Multi-process LCAO cusolver uses its own active-GPU distribution and does not use this value to define its k-point layout. Other LCAO eigensolvers do not use the temporary k-point-pool implementation.
* On DSP builds, the mtblas/C_PACK libraries require kpar (kpar_lcao for LCAO) times bndpar to equal the number of MPI processes exactly; ABACUS aborts at startup otherwise.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.kpar);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
#ifdef __LCAO
            if (para.inp.basis_type == "lcao")
            {
                para.sys.kpar_lcao = para.inp.kpar;
                para.input.kpar = 1;
            }
#endif
            // GPU + PW: validate kpar against total processors
            // Moved from base_device::information::get_device_kpar()
#if defined(__CUDA) || defined(__ROCM)
            if (para.input.device == "gpu" && para.input.basis_type == "pw" && para.input.bndpar > 0)
            {
                if (GlobalV::NPROC != para.input.kpar * para.input.bndpar)
                {
                    para.input.kpar = GlobalV::NPROC / para.input.bndpar;
                    ModuleBase::WARNING("ReadInput",
                        "kpar is not compatible with the number of processors, auto set kpar value.");
                }
            }
#endif
        };
#ifdef __DSP
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            // The mtblas/C_PACK libraries on DSP hardware require exactly one
            // process per k-point pool: the effective pool count (kpar for PW,
            // kpar_lcao for LCAO, the other being 1) times bndpar must equal
            // the number of MPI processes. Other configurations make the vendor
            // routines return inconsistent results across ranks and the SCF
            // silently diverges, so reject them at input time. See issue #8228.
            //
            // Skip conditions:
            //  1) bndpar <= 0 is rejected by the bndpar input check; skipping
            //     here avoids a division by zero in the diagnostic below.
            //  2) esolver_type = dp / nep never runs an eigensolver and never
            //     touches mtblas/C_PACK, so the kpar/bndpar layout is not
            //     consumed and must not trigger a diagnostic. See issue #8228.
            if (para.input.bndpar <= 0)
            {
                return;
            }
            if (!ModuleIO::dsp_layout_check_needed(para.input.esolver_type))
            {
                return;
            }
            const int nproc = para.sys.nproc;
            const bool layout_valid = ModuleIO::dsp_kpar_layout_valid(
                nproc,
                para.input.basis_type,
                para.input.kpar,
                para.sys.kpar_lcao,
                para.input.bndpar,
                para.input.esolver_type);
            if (!layout_valid)
            {
                const int kpar_eff = ModuleIO::dsp_effective_kpar(
                    para.input.basis_type, para.input.kpar, para.sys.kpar_lcao);
                const std::string basis_str
                    = (para.input.basis_type == "lcao") ? "kpar_lcao" : "kpar";
                const std::string msg
                    = "On DSP hardware with esolver_type=" + para.input.esolver_type
                    + " and basis_type=" + para.input.basis_type
                    + ", the mtblas/C_PACK libraries require " + basis_str
                    + " * bndpar to equal the number of MPI processes, but got"
                    + " NPROC=" + std::to_string(nproc)
                    + ", " + basis_str + "=" + std::to_string(kpar_eff)
                    + ", bndpar=" + std::to_string(para.input.bndpar)
                    + ". Please set " + basis_str + "="
                    + std::to_string(nproc / para.input.bndpar)
                    + " or adjust the process count.";
                std::cout << " === Note: kpar * bndpar != NPROC ===" << std::endl;
                std::cout << msg << std::endl;
                std::cout << "=== end ===" << std::endl;
            }
        };
#endif
        this->add_item(item);
        add_int_bcast(sys.kpar_lcao);
    }
    {
        Input_Item item("bndpar");
        item.annotation = "divide each k-point pool into band-parallel groups";
        item.category = "System variables";
        item.type = "Integer";
        item.description = R"(Controls band-group parallelism for PW SDFT and PW KSDFT calculations using the BPCG eigensolver.
* Within each k-point pool, divide the MPI processes into bndpar band groups. Each group contains NPROC / (kpar * bndpar) processes when bndpar is greater than 1.
* With BPCG, distribute contiguous ranges of global Kohn-Sham bands among the band groups. nbands does not need to be divisible by bndpar, but bndpar cannot exceed a positive nbands. Groups with lower indices receive one additional band when necessary.
* In SDFT, distribute stochastic orbitals among the band groups. When the deterministic Kohn-Sham eigensolver is not BPCG, band group 0 calculates the deterministic orbitals and broadcasts them to the other groups.
* bndpar must be positive and no greater than the number of MPI processes. When bndpar is greater than 1, kpar * bndpar must divide the number of MPI processes exactly.
[NOTE] For PW calculations on GPU, if the input kpar * bndpar differs from the number of MPI processes, ABACUS automatically sets the effective kpar to NPROC / bndpar.)";
        item.default_value = "1";
        item.unit = "";
        item.set_availability("(basis_type==pw and esolver_type==sdft) or "
                              "(basis_type==pw and esolver_type==ksdft and ks_solver==bpcg)");
        read_sync_int(input.bndpar);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.bndpar <= 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "bndpar must be greater than 0");
            }
            if (para.input.bndpar > GlobalV::NPROC)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "bndpar can not exceed the number of MPI processes");
            }
            if (para.input.bndpar > 1 && para.input.esolver_type != "sdft" && para.input.ks_solver != "bpcg")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "bndpar > 1 requires esolver_type=sdft or ks_solver=bpcg");
            }
            if (GlobalV::NPROC % para.input.bndpar != 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "The number of processors can not be divided by bndpar");
            }
            if (para.input.bndpar > 1
                && (para.input.kpar <= 0 || (GlobalV::NPROC / para.input.bndpar) % para.input.kpar != 0))
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "The number of processors can not be divided by kpar * bndpar");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("latname");
        item.annotation = "the name of lattice name";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Specifies the type of Bravias lattice. When set to none, the three lattice vectors are supplied explicitly in STRU file.

Available options are:
* none: free structure
* sc: simple cubic
* fcc: face-centered cubic
* bcc: body-centered cubic
* hexagonal: hexagonal
* trigonal: trigonal
* st: simple tetragonal
* bct: body-centered tetragonal
* so: orthorhombic
* baco: base-centered orthorhombic
* fco: face-centered orthorhombic
* bco: body-centered orthorhombic
* sm: simple monoclinic
* bacm: base-centered monoclinic
* triclinic: triclinic)";
        item.default_value = "none";
        read_sync_string(input.latname);
        this->add_item(item);
    }
    {
        Input_Item item("assume_isolated");
        item.annotation = "isolated-system electrostatic correction";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Used to perform a calculation assuming an isolated system in a 3D supercell.

Available options are:
* none: regular periodic calculation without isolated-system correction.
* pcc_0d: self-consistent point-counter-charge (PCC) correction for a molecule in a cubic cell. The multipoles are taken about the mass-weighted ionic center.
* pcc_2d: self-consistent PCC correction for a slab, open along the lattice vector selected by pcc_2d_axis (default: the third) and periodic along the other two. The open vector must be perpendicular to the periodic plane (rewrite a tilted cell as the equivalent perpendicular one), and the k-point sampling along it must be Gamma only. The monopole term uses the open planar kernel that vanishes on the plane of the charge, -pi*Q*L/(3*A) with L the cell length along the open vector and A the periodic area, so the energy of a charged slab converges with the vacuum size; it is referenced to zero potential on the plane of the charge. ENVIRON uses -pi*Q/(3*L), so charged-slab energies agree with ENVIRON only for A = L^2.
* makov-payne, m-p, mp: compute the Makov-Payne correction to the total energy and estimate a corrected vacuum level for eigenvalue alignment. This option is available only for cubic lattices (latname = sc, fcc, or bcc).

pcc_0d and pcc_2d contribute to the energy, the potential and the fixed-cell forces; the correction energy is printed as E_pcc. They require CPU KS-DFT (esolver_type ksdft) with basis_type pw or lcao, calculation scf or relax, and nspin 1 or 2, without efield_flag, gate_flag, cal_stress, DFT-1/2, deepks output or dm_to_rho. With imp_sol=2, pcc_0d and pcc_2d support SCF energies, forces and fixed-cell relax; imp_sol=1 is not supported.

Theory: G. Makov and M. C. Payne, Phys. Rev. B 51, 4014 (1995); PCC: O. Andreussi and N. Marzari, Phys. Rev. B 90, 245101 (2014).)";
        item.default_value = "none";
        read_sync_string(input.assume_isolated);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.assume_isolated == "m-p" || para.input.assume_isolated == "mp")
            {
                para.input.assume_isolated = "makov-payne";
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::vector<std::string> allowed = {"none", "makov-payne", "m-p", "mp", "pcc_0d", "pcc_2d"};
            if (std::find(allowed.begin(), allowed.end(), para.input.assume_isolated) == allowed.end())
            {
                ModuleBase::WARNING_QUIT("ReadInput", nofound_str(allowed, "assume_isolated"));
            }
            if ((para.input.assume_isolated == "makov-payne" || para.input.assume_isolated == "m-p"
                 || para.input.assume_isolated == "mp")
                && para.input.latname != "sc" && para.input.latname != "fcc" && para.input.latname != "bcc")
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "Makov-Payne correction is available only for cubic lattices: latname = sc, fcc, or bcc.");
            }
            const Input_para& inp = para.input;
            if (inp.assume_isolated == "pcc_0d" || inp.assume_isolated == "pcc_2d")
            {
                std::string error;
                if (inp.imp_sol == 1) { error = "cannot be combined with imp_sol=1"; }
                else if (inp.nspin != 1 && inp.nspin != 2) { error = "requires nspin 1 or 2"; }
                else if (inp.device != "cpu") { error = "requires device cpu"; }
                else if (inp.esolver_type != "ksdft") { error = "requires esolver_type ksdft"; }
                else if (inp.basis_type != "pw" && inp.basis_type != "lcao") { error = "requires basis_type pw or lcao"; }
                else if (inp.calculation != "scf" && inp.calculation != "relax") { error = "requires calculation scf or fixed-cell relax"; }
                else if (inp.efield_flag) { error = "cannot be combined with efield_flag"; }
                else if (inp.gate_flag) { error = "cannot be combined with gate_flag"; }
                else if (inp.cal_stress) { error = "does not support cal_stress"; }
                else if (inp.dfthalf_type != 0) { error = "cannot be combined with dfthalf_type"; }
                else if (inp.deepks_scf || inp.deepks_out_labels || inp.deepks_bandgap || inp.deepks_v_delta)
                {
                    error = "cannot be combined with DeePKS correction or output";
                }
                else if (inp.dm_to_rho) { error = "cannot be combined with dm_to_rho"; }
                if (!error.empty())
                {
                    const std::string message = inp.assume_isolated + " " + error;
                    ModuleBase::WARNING_QUIT("ReadInput", message);
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("pcc_2d_axis");
        item.domain.set_choices({"0", "1", "2"});
        item.annotation = "open lattice vector of assume_isolated pcc_2d";
        item.category = "System variables";
        item.type = "Integer";
        item.description = "Index of the lattice vector along which assume_isolated=pcc_2d is open: 0, 1 or 2 for the first, second or third vector of LATTICE_VECTORS. The selected vector must be perpendicular to the other two, which span the periodic plane; the k-point sampling along it must be Gamma only.";
        item.default_value = "2";
        item.set_availability("assume_isolated==pcc_2d");
        read_sync_int(input.pcc_2d_axis);
        this->add_item(item);
    }
    {
        Input_Item item("init_wfc");
        item.annotation = "atomic; atomic+random; random; nao; nao+random; file txt; file binary";
        item.category = "System variables";
        item.type = "Vector of string";
        item.description = R"(The method used to initialize wavefunction coefficients. The available options and behavior depend on `basis_type`.

For `basis_type=pw`, the available options are:
* `atomic`: Use atomic pseudo wavefunctions from `PP_PSWFC`. If no `PP_PSWFC` states are available, all bands are initialized randomly. If the number of atomic states is smaller than `nbands`, the remaining bands are initialized randomly.
* `atomic+random`: If there are at least `nbands` atomic states, apply an approximately 5% multiplicative random perturbation to the atomic initialization. If there are fewer atomic states than `nbands`, use the atomic states and initialize the remaining bands randomly, as for `atomic`.
* `random`: Initialize all bands with random coefficients.
* `nao`: Use numerical atomic orbitals. If the number of NAO states is smaller than `nbands`, the remaining bands are initialized randomly.
* `nao+random`: Apply an approximately 5% multiplicative random perturbation to the NAO initialization; any bands not covered by NAO states are first initialized randomly.
* `file binary`: Read binary `wf*_pw.dat` files generated with `out_wfc_pw=2` from `read_file_dir`. The files must match the current k points, `nbands`, plane-wave layout, and lattice. The `txt` format is not supported for PW wavefunctions.

For `basis_type=lcao`, the file options are:
* `file txt`: Read text `wf*_nao.txt` files generated with `out_wfc_lcao=1` from `read_file_dir`.
* `file binary`: Read binary `wf*_nao.dat` files generated with `out_wfc_lcao=2` from `read_file_dir`.

The selected format is required; ABACUS does not automatically detect or fall back to the other format. The files must use a compatible NAO basis, match the current k-point and spin setup, and contain enough bands. File initialization matches independent files without geometry-step indices. Files accumulated with `out_app_flag` or files under `WFC/` with a `g*` geometry-step index are not supported.

For `basis_type=lcao_in_pw`, `init_wfc` is automatically set to `nao`.

[NOTE] For `calculation=get_wf` or `calculation=get_pchg`, non-file initialization choices are automatically changed to the file option appropriate for the selected basis. An explicitly selected file format is preserved. If `basis_type=lcao_in_pw` is also used, the final value is `nao`.)";
        item.default_value = "atomic";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_init_wfc(item.str_values, para.input);
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if ((para.input.calculation == "get_pchg" || para.input.calculation == "get_wf")
                && para.input.init_wfc != "file")
            {
                para.input.init_wfc = "file";
                para.input.init_wfc_file_format.clear();
            }
            if (para.input.basis_type == "lcao_in_pw")
            {
                if (para.input.init_wfc != "nao")
                {
                    para.input.init_wfc = "nao";
                    GlobalV::ofs_warning << "init_wfc is set to nao when "
                                            "basis_type is lcao_in_pw"
                                         << std::endl;
                }
                para.input.init_wfc_file_format.clear();
            }
            else if (para.input.init_wfc == "file" && para.input.init_wfc_file_format.empty())
            {
                para.input.init_wfc_file_format = para.input.basis_type == "lcao" ? "txt" : "binary";
            }
        };
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            item.final_value << para.input.init_wfc;
            if (para.input.init_wfc == "file")
            {
                item.final_value << " " << para.input.init_wfc_file_format;
            }
        };
        add_string_bcast(input.init_wfc);
        add_string_bcast(input.init_wfc_file_format);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::vector<std::string> valid_methods
                = {"atomic", "atomic+random", "random", "nao", "nao+random", "file"};
            if (std::find(valid_methods.begin(), valid_methods.end(), para.input.init_wfc) == valid_methods.end())
            {
                ModuleBase::WARNING_QUIT("ReadInput", nofound_str(valid_methods, "init_wfc"));
            }
            if (para.input.init_wfc == "file"
                && para.input.init_wfc_file_format != "txt"
                && para.input.init_wfc_file_format != "binary")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "the init_wfc file format must be txt or binary");
            }
            if (para.input.init_wfc == "file" && para.input.basis_type == "pw"
                && para.input.init_wfc_file_format == "txt")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "init_wfc file txt is not supported for basis_type=pw");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("init_chg");
        item.annotation = "start charge is from 'atomic' or file";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(This variable is used for both plane wave set and localized orbitals set. It indicates the type of starting density.

* atomic: the density is starting from the summation of the atomic density of single atoms.
* file: the density will be read in from a binary file charge-density.dat first. If it does not exist, the charge density will be read in from cube files.
* wfc: the density will be calculated by wavefunctions and occupations.
* dm: the density will be calculated from the LCAO real-space density matrix (DMR) CSR files. If no DMR file exists, the dense k-space density matrix (DM(k)) files written by out_dmk are read instead and transformed to DMR.
* dm_no_renormalize: same as dm, but the charge density is not renormalized to the number of electrons.
* hr: the real space Hamiltonian matrix(HR) will be read in from file hrs1_nao.csr in directory read_file_dir.
* auto: Abacus first attempts to read the density from a file; if not found, it defaults to using atomic density.)";
        item.default_value = "atomic";
        read_sync_string(input.init_chg);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation == "get_pchg" || para.input.calculation == "get_wf")
            {
                para.input.init_chg = "atomic";
            }
            if (para.input.calculation == "nscf" || para.input.calculation == "get_s")
            {
                // dm and hr are valid options for nscf calculation (e.g., band structure, wannier90)
                if (para.input.init_chg != "file" && 
                    para.input.init_chg != "dm" && 
                    para.input.init_chg != "dm_no_renormalize" &&
                    para.input.init_chg != "hr")
                {
                    ModuleBase::GlobalFunc::AUTO_SET("init_chg", para.input.init_chg);
                    para.input.init_chg = "file";
                }
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::vector<std::string> init_chgs = {"atomic", "file", "wfc", "auto", "dm", "dm_no_renormalize", "hr"};
            if (std::find(init_chgs.begin(), init_chgs.end(), para.input.init_chg) == init_chgs.end())
            {
                const std::string warningstr = nofound_str(init_chgs, "init_chg");
                ModuleBase::WARNING_QUIT("ReadInput", warningstr);
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("init_vel");
        item.annotation = "read velocity from STRU or not";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = R"(* True: read the atom velocity (atomic unit : 1 a.u. = 21.877 Angstrom/fs) from the atom file (STRU) and determine the initial temperature md_tfirst. If md_tfirst is unset or less than zero, init_vel is autoset to be true.
* False: assign value to atom velocity using Gaussian distributed random numbers.)";
        item.default_value = "False";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation == "md")
            {
                if (para.input.mdp.md_tfirst < 0 || para.input.mdp.md_restart)
                {
                    para.input.init_vel = true;
                }
            }
        };
        read_sync_bool(input.init_vel);
        this->add_item(item);
    }
    {
        Input_Item item("mem_saver");
        item.domain.set_choices({"0", "1"});
        item.domain.add_requirement("calculation in [scf, relax]", "mem_saver==0");
        item.annotation = "Only for nscf calculations. if set to 1, then a "
                          "memory saving technique will be used for "
                          "many k point calculations.";
        item.category = "System variables";
        item.type = "Integer";
        item.description = R"(Save memory when performing nscf calculations.
* 0: no memory saving techniques are used.
* 1: a memory saving technique will be used for many k point calculations.

Legal values are 0 and 1. For calculation=scf or relax, mem_saver must be 0; setting it to 1 is an input error rather than being reset to 0.)";
        item.default_value = "0";
        item.set_availability("calculation==nscf and basis_type==pw");
        read_sync_int(input.mem_saver);
        this->add_item(item);
    }
    {
        Input_Item item("cal_stress");
        item.annotation = "calculate the stress or not";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = R"(If set to True, calculate the stress at the end of the electronic iteration.
In socket_driver mode, this flag independently controls whether the returned frame advertises stress/virial.)";
        item.default_value = "False";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation == "md")
            {
                if (para.input.esolver_type == "lj" || para.input.esolver_type == "dp"
                    || para.input.mdp.md_type == "msst" || para.input.mdp.md_type == "npt")
                {
                    para.input.cal_stress = true;
                }
            }
            else if (para.input.calculation == "cell-relax")
            {
                para.input.cal_stress = true;
            }
        };
        read_sync_bool(input.cal_stress);
        this->add_item(item);
    }
    {
        Input_Item item("diago_proc");
        item.annotation = "the number of procs used to do diagonalization";
        item.category = "System variables";
        item.type = "Integer";
        item.description = R"(* 0: it will be set to the number of MPI processes.
* >0: it specifies the number of processes used for carrying out diagonalization. Must be less than or equal to total number of MPI processes.)";
        item.default_value = "0";
        item.set_availability("basis_type==pw");
        read_sync_int(input.diago_proc);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.diago_proc == 0)
            {
                para.input.diago_proc = GlobalV::NPROC;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.diago_proc < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "diago_proc must not be negative");
            }
            if (para.input.diago_proc > GlobalV::NPROC)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "diago_proc cannot exceed the number of MPI processes");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("nbspline");
        item.annotation = "the order of B-spline basis";
        item.category = "System variables";
        item.type = "Integer";
        item.description = "If set to a natural number, a Cardinal B-spline interpolation will be used to calculate "
                          "Structure Factor. nbspline represents the order of B-spline basis and a larger one can get "
                          "more accurate results but cost more. It is turned off by default.";
        item.default_value = "-1";
        read_sync_int(input.nbspline);
        this->add_item(item);
    }
    {
        Input_Item item("kspacing");
        item.annotation = "unit in 1/bohr, should be > 0, default is 0 which "
                          "means read KPT file";
        item.category = "System variables";
        item.type = "Vector of Real (1 or 3 values)";
        item.description = "Set the smallest allowed spacing between k points, unit in 1/bohr. It should be larger than 0.0, "
                          "and suggest smaller than 0.25. When you have set this value > 0.0, then the KPT file is unnecessary. "
                          "The default value 0.0 means that ABACUS will read the applied KPT file."
                          "\n\n[NOTE] If gamma_only is set to be true, kspacing is invalid.";
        item.default_value = "0.0";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            if (count == 1)
            {
                para.input.kspacing[0] = para.input.kspacing[1] = para.input.kspacing[2] = doublevalue;
            }
            else if (count == 3)
            {
                para.input.kspacing[0] = std::stod(item.str_values[0]);
                para.input.kspacing[1] = std::stod(item.str_values[1]);
                para.input.kspacing[2] = std::stod(item.str_values[2]);
            }
            else
            {
                ModuleBase::WARNING_QUIT("ReadInput", "kspacing can only accept one or three values.");
            }
        };
        sync_doublevec(input.kspacing, 3, 0.0);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            int kspacing_zero_num = 0;
            const std::vector<double>& kspacing = para.input.kspacing;
            for (int i = 0; i < 3; i++)
            {
                if (kspacing[i] < 0.0)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "kspacing must > 0");
                }
                else if (kspacing[i] == 0.0)
                {
                    kspacing_zero_num++;
                }
            }
            if (kspacing_zero_num > 0 && kspacing_zero_num < 3)
            {
                std::cout << "kspacing: " << kspacing[0] << " " << kspacing[1] << " " << kspacing[2] << std::endl;
                ModuleBase::WARNING_QUIT("ReadInput", "kspacing must > 0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("koffset");
        item.annotation = "offset for kspacing-generated automatic k-point mesh";
        item.category = "System variables";
        item.type = "Vector of Real (3 values)";
        item.description = "Set offsets for automatic k-point mesh generated by kspacing, in each reciprocal direction. "
                          "This parameter is only effective when kspacing > 0.0 and gamma_only is false.";
        item.default_value = "0.0 0.0 0.0";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            if (item.get_size() != 3)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "koffset must provide three values.");
            }
            para.input.koffset[0] = std::stod(item.str_values[0]);
            para.input.koffset[1] = std::stod(item.str_values[1]);
            para.input.koffset[2] = std::stod(item.str_values[2]);
        };
        sync_doublevec(input.koffset, 3, 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("kmesh_type");
        item.annotation = "mesh type for kspacing-generated automatic k-point mesh";
        item.category = "System variables";
        item.type = "String";
        item.description = "Set mesh type used for automatic k-point mesh generated by kspacing. "
                          "Available options are gamma and mp. This parameter is only effective when kspacing > 0.0 "
                          "and gamma_only is false.";
        item.default_value = "gamma";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.kmesh_type = strvalue;
            std::transform(para.input.kmesh_type.begin(),
                           para.input.kmesh_type.end(),
                           para.input.kmesh_type.begin(),
                           ::tolower);
        };
        sync_string(input.kmesh_type);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            std::vector<std::string> avail_list = {"gamma", "mp"};
            if (std::find(avail_list.begin(), avail_list.end(), para.input.kmesh_type) == avail_list.end())
            {
                const std::string warningstr = nofound_str(avail_list, "kmesh_type");
                ModuleBase::WARNING_QUIT("ReadInput", warningstr);
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("min_dist_coef");
        item.annotation = "factor related to the allowed minimum distance "
                          "between two atoms";
        item.category = "System variables";
        item.type = "Real";
        item.description = "A factor related to the allowed minimum distance between two atoms. At the beginning, "
                          "ABACUS will check the structure, and if the distance of two atoms is shorter than "
                          "min_dist_coef*(standard covalent bond length), we think this structure is unreasonable.";
        item.default_value = "0.2";
        read_sync_double(input.min_dist_coef);
        this->add_item(item);
    }
    {
        Input_Item item("device");
        item.domain.set_choices({"cpu", "gpu"});
        item.annotation = "the computing device for ABACUS";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Specifies the computing device for ABACUS.

Available options are:
* cpu: for CPUs via Intel, AMD, or Other supported CPU devices
* gpu: for GPUs via CUDA or ROCm.

[NOTE] ks_solver must also be set to the algorithms supported. lcao_in_pw currently does not support gpu.)";
        item.default_value = "cpu";
        read_sync_string(input.device);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            para.input.device=base_device::information::get_device_flag(
                                para.inp.device, para.inp.basis_type);
        };
        this->add_item(item);
    }
    {
        Input_Item item("precision");
        item.domain.set_choices({"single", "double"});
        item.domain.add_requirement("precision==single", "basis_type!=lcao");
        item.annotation = "the computing precision for ABACUS";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Specifies the precision when performing scf calculation.
* single: single precision
* double: double precision
PW Kohn-Sham DFT+U and DeltaSpin onsite corrections require double precision.
PW RT-TDDFT does not support DFT+U or spin constraints at any precision.)";
        item.default_value = "double";
        item.set_availability("basis_type==pw");
        read_sync_string(input.precision);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const Input_para& inp = para.inp;
            const bool pw_onsite_solver = inp.basis_type == "pw"
                                          && (inp.esolver_type == "ksdft" || inp.esolver_type == "tddft");
            if (pw_onsite_solver && inp.precision == "single")
            {
                if (inp.esolver_type == "tddft")
                {
                    if (inp.dft_plus_u != 0)
                    {
                        ModuleBase::WARNING_QUIT(
                            "ReadInput",
                            "PW RT-TDDFT does not support DFT+U at any precision; set dft_plus_u=0.");
                    }
                    if (inp.sc_mag_switch)
                    {
                        ModuleBase::WARNING_QUIT(
                            "ReadInput",
                            "PW RT-TDDFT does not support spin constraints at any precision; set sc_mag_switch=false.");
                    }
                }
                if (inp.dft_plus_u != 0)
                {
                    ModuleBase::WARNING_QUIT(
                        "ReadInput",
                        "PW DFT+U requires precision = double; single precision onsite corrections are not supported.");
                }
                if (inp.sc_mag_switch)
                {
                    ModuleBase::WARNING_QUIT(
                        "ReadInput",
                        "PW DeltaSpin requires precision = double; single precision onsite corrections are not supported.");
                }
            }
            // cpu single precision is not supported while float_fftw lib is not available
            if (para.inp.device == "cpu" && para.inp.precision == "single")
            {
#ifndef __FLOAT_FFTW
                ModuleBase::WARNING_QUIT(
                    "ReadInput",
                    "Single precision with cpu is not supported while float_fftw lib is not available; \
            \n Please recompile with cmake flag \"-DENABLE_FLOAT_FFTW=ON\".\n");
#endif
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("gint_precision");
        item.domain.set_choices({"single", "double", "mix"});
        item.domain.add_requirement("gint_precision!=double", "basis_type==lcao and nspin!=4");
        item.annotation = "the computing precision for LCAO grid integral";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Specifies the precision when performing grid integral in LCAO calculations.
* single: single precision
* double: double precision
* mix: mixed precision, starting from single precision and switching to double precision when the SCF residual becomes small enough)";
        item.default_value = "double";
        item.set_availability("basis_type==lcao");
        read_sync_string(input.gint_precision);
        this->add_item(item);
    }
    {
        Input_Item item("timer_enable_nvtx");
        item.annotation = "enable NVTX labeling for profiling or not";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = R"(Controls whether NVTX profiling labels are emitted by the timer. This feature is only effective on CUDA platforms.

* True: Enable NVTX profiling labels in the timer.
* False: Disable NVTX profiling labels in the timer.)";
        item.default_value = "False";
        read_sync_bool(input.timer_enable_nvtx);
        this->add_item(item);
    }
    {
        Input_Item item("cell_factor");
        item.annotation = "used in the construction of the pseudopotential tables";
        item.category = "System variables";
        item.type = "Real";
        item.description = "Used in the construction of the pseudopotential tables. "
                          "For cell-relax calculations, this is automatically set to 2.0.";
        item.default_value = "1.2";
        read_sync_double(input.cell_factor);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation == "cell-relax" && para.input.cell_factor < 2.0)
            {
                para.input.cell_factor = 2.0; // follows QE
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("dm_to_rho");
        item.annotation = "reads dmr in npz format and calculates electron density";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = "Reads density matrix in npz format and calculates electron density.";
        item.default_value = "False";
        read_sync_bool(input.dm_to_rho);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.dm_to_rho && GlobalV::NPROC > 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "dm_to_rho is not available for parallel calculations");
            }
            if (para.input.dm_to_rho && para.inp.gamma_only)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "dm_to_rho is not available for gamma_only calculations");
            }
            if (para.input.dm_to_rho)
            {
#ifndef __CNPY
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "to write in npz format, please "
                                         "recompile with -DENABLE_CNPY=1");
#endif
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("chg_extrap");
        item.annotation = "atomic; first-order; second-order; dm:coefficients of SIA";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Charge extrapolation method for MD, relaxation, and socket-driven calculations.

When set to default, ABACUS chooses second-order for md, first-order for
relax/cell-relax and socket_driver calculations, and atomic for other calculations. Socket-driven
molecular dynamics can explicitly set second-order if the external driver
updates structures smoothly enough for second-order extrapolation.)";
        item.default_value = "default";
        read_sync_string(input.chg_extrap);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.chg_extrap == "default" && para.input.calculation == "md")
            {
                para.input.chg_extrap = "second-order";
            }
            else if (para.input.chg_extrap == "default"
                     && (para.input.calculation == "relax" || para.input.calculation == "cell-relax" || para.input.socket_driver))
            {
                para.input.chg_extrap = "first-order";
            }
            else if (para.input.chg_extrap == "default")
            {
                para.input.chg_extrap = "atomic";
            }
            if (para.input.calculation == "get_wf" || para.input.calculation == "get_pchg")
            {
                para.input.chg_extrap = "atomic";
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("ecutwfc");
        item.domain.set_rule("value>0");
        item.annotation = "energy cutoff for wave functions";
        item.category = "Plane wave related variables";
        item.type = "Real";
        item.description = "Energy cutoff for plane wave functions. Note that even for localized orbitals basis, "
                          "you still need to setup an energy cutoff for this system. Because our local pseudopotential parts "
                          "and the related force are calculated from plane wave basis set.\n"
                          "[NOTE] ecutwfc and ecutrho can be set simultaneously. If only one parameter is set, "
                          "abacus will automatically set another parameter based on the 4-time relationship.";
        item.default_value = "50 for PW basis, 100 for LCAO basis";
        item.unit = "Ry";
        read_sync_double(input.ecutwfc);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.ecutwfc == 0)
            { // 0 means no input value
                if (para.input.ecutrho > 0)
                {
                    para.input.ecutwfc = para.input.ecutrho / 4.0;
                }
                else if (para.input.basis_type == "lcao")
                {
                    para.input.ecutwfc = 100;
                }
                else
                {
                    para.input.ecutwfc = 50;
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("ecutrho");
        item.domain.set_rule("value>0");
        item.annotation = "energy cutoff for charge density and potential";
        item.category = "Plane wave related variables";
        item.type = "Real";
        item.description = "Energy cutoff for charge density and potential. For norm-conserving pseudopotential "
                          "you should stick to the default value, you can reduce it by a little but it will introduce noise "
                          "especially on forces and stress.";
        item.default_value = "4*ecutwfc";
        item.unit = "Ry";
        read_sync_double(input.ecutrho);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            Input_para& input = para.input;
            if (input.ecutrho <= 0.0)
            {
                input.ecutrho = 4.0 * input.ecutwfc;
            }
            if (input.nx * input.ny * input.nz == 0 && input.ecutrho / input.ecutwfc > 4 + 1e-8)
            {
                para.sys.double_grid = true;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.ecutrho / para.input.ecutwfc < 4 - 1e-8)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ecutrho/ecutwfc must >= 4");
            }
            if (para.sys.double_grid == true && para.input.basis_type == "lcao")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ecutrho/ecutwfc must = 4 for lcao calculation");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("nx");
        item.annotation = "number of points along x axis for FFT grid";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = "If set to a positive number, specifies the number of FFT grid points in x direction. "
                          "If set to 0, the number will be calculated from ecutrho."
                          "\n\n[NOTE] You must specify all three dimensions (nx, ny, nz) for this setting to be used.";
        item.default_value = "0";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.nx = intvalue;
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.nx * para.input.ny * para.input.nz == 0 && para.input.nx != 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "nx, ny, nz should be all set to non-zero");
            }
        };
        sync_int(input.nx);
        this->add_item(item);
    }
    {
        Input_Item item("ny");
        item.annotation = "number of points along y axis for FFT grid";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = "If set to a positive number, specifies the number of FFT grid points in y direction. "
                          "If set to 0, the number will be calculated from ecutrho."
                          "\n\n[NOTE] You must specify all three dimensions (nx, ny, nz) for this setting to be used.";
        item.default_value = "0";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.ny = intvalue;
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.nx * para.input.ny * para.input.nz == 0 && para.input.ny != 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "nx, ny, nz should be all set to non-zero");
            }
        };
        sync_int(input.ny);
        this->add_item(item);
    }
    {
        Input_Item item("nz");
        item.annotation = "number of points along z axis for FFT grid";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = "If set to a positive number, specifies the number of FFT grid points in z direction. "
                          "If set to 0, the number will be calculated from ecutrho."
                          "\n\n[NOTE] You must specify all three dimensions (nx, ny, nz) for this setting to be used.";
        item.default_value = "0";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.nz = intvalue;
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.nx * para.input.ny * para.input.nz == 0 && para.input.nz != 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "nx, ny, nz should be all set to non-zero");
            }
        };
        sync_int(input.nz);
        this->add_item(item);
    }
    {
        Input_Item item("ndx");
        item.annotation = "number of points along x axis for FFT smooth grid";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = "If set to a positive number, specifies the number of FFT grid points for the dense part "
                          "of charge density in x direction. If set to 0, the number will be calculated from ecutwfc."
                          "\n\n[NOTE] You must specify all three dimensions (ndx, ndy, ndz) for this setting to be used. "
                          "These parameters must be used combined with nx, ny, nz. "
                          "If nx, ny, nz are unset, ndx, ndy, ndz are used as nx, ny, nz.";
        item.default_value = "0";
        read_sync_int(input.ndx);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            // TODO: unlike the ecutrho/ecutwfc path, enabling double_grid here
            // (and in the ndy/ndz blocks below) is not rejected for LCAO. It is
            // currently harmless only because LCAO rejects USPP separately in
            // uspp_support.cpp; revisit if LCAO gains USPP support.
            if (para.input.ndx > para.input.nx)
            {
                para.sys.double_grid = true;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read())
            {
                return;
            }
            if (para.input.ndx * para.input.ndy * para.input.ndz == 0 && para.input.ndx != 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ndx, ndy, ndz should be all set to non-zero");
            }
            if (para.input.ndx < para.input.nx)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ndx should be greater than or equal to nx");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("ndy");
        item.annotation = "number of points along y axis for FFT smooth grid";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = "If set to a positive number, specifies the number of FFT grid points for the dense part "
                          "of charge density in y direction. If set to 0, the number will be calculated from ecutwfc."
                          "\n\n[NOTE] You must specify all three dimensions (ndx, ndy, ndz) for this setting to be used. "
                          "These parameters must be used combined with nx, ny, nz. "
                          "If nx, ny, nz are unset, ndx, ndy, ndz are used as nx, ny, nz.";
        item.default_value = "0";
        read_sync_int(input.ndy);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.ndy > para.input.ny)
            {
                para.sys.double_grid = true;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read()) {
                return;
}
            if (para.input.ndx * para.input.ndy * para.input.ndz == 0 && para.input.ndy != 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ndx, ndy, ndz should be all set to non-zero");
            }
            if (para.input.ndy < para.input.ny)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ndy should be greater than or equal to ny");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("ndz");
        item.annotation = "number of points along z axis for FFT smooth grid";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = "If set to a positive number, specifies the number of FFT grid points for the dense part "
                          "of charge density in z direction. If set to 0, the number will be calculated from ecutwfc."
                          "\n\n[NOTE] You must specify all three dimensions (ndx, ndy, ndz) for this setting to be used. "
                          "These parameters must be used combined with nx, ny, nz. "
                          "If nx, ny, nz are unset, ndx, ndy, ndz are used as nx, ny, nz.";
        item.default_value = "0";
        read_sync_int(input.ndz);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.ndz > para.input.nz)
            {
                para.sys.double_grid = true;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read()) {
                return;
}
            if (para.input.ndx * para.input.ndy * para.input.ndz == 0 && para.input.ndz != 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ndx, ndy, ndz should be all set to non-zero");
            }
            if (para.input.ndz < para.input.nz)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ndz should be greater than or equal to nz");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("pw_seed");
        item.annotation = "random seed for initializing wave functions";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = "Specify the random seed to initialize wave functions. Only positive integers are available.";
        item.default_value = "0";
        item.set_availability("basis_type==pw");
        read_sync_int(input.pw_seed);
        this->add_item(item);
    }
    {
        Input_Item item("diag_subspace");
        item.domain.set_choices({"0", "1", "2"});
        item.domain.add_requirement("ks_solver==lobpcg", "diag_subspace in [0, 2]");
        item.annotation = "subspace diagonalization backend for dav_subspace and lobpcg";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = R"(Subspace diagonalization backend for dav_subspace and lobpcg.

* 0: LAPACK (cuSOLVER for LOBPCG on CUDA).
* 1: GenELPA (dav_subspace only).
* 2: ScaLAPACK.)";
        item.default_value = "0";
        item.set_availability("basis_type==pw and (ks_solver==dav_subspace or ks_solver==lobpcg)");
        read_sync_int(input.diag_subspace);
        this->add_item(item);
    }
    {
        Input_Item item("erf_ecut");
        item.annotation = "the value of the constant energy cutoff";
        item.category = "Plane wave related variables";
        item.type = "Real";
        item.description = "Used in variable-cell molecular dynamics (or in stress calculation). See erf_sigma for details.";
        item.default_value = "0.0";
        item.unit = "Ry";
        read_sync_double(input.erf_ecut);
        this->add_item(item);
    }
    {
        Input_Item item("fft_mode");
        item.domain.set_choices({"0", "1", "2", "3"});
        item.annotation = "mode of FFTW";
        item.category = "Plane wave related variables";
        item.type = "Integer";
        item.description = R"(Set the mode of FFTW.
* 0: FFTW_ESTIMATE
* 1: FFTW_MEASURE
* 2: FFTW_PATIENT
* 3: FFTW_EXHAUSTIVE)";
        item.default_value = "0";
        read_sync_int(input.fft_mode);
        this->add_item(item);
    }
    {
        Input_Item item("erf_height");
        item.annotation = "the height of the energy step for reciprocal vectors";
        item.category = "Plane wave related variables";
        item.type = "Real";
        item.description = "Used in variable-cell molecular dynamics (or in stress calculation). See erf_sigma for details.";
        item.default_value = "0.0";
        item.unit = "Ry";
        read_sync_double(input.erf_height);
        this->add_item(item);
    }
    {
        Input_Item item("erf_sigma");
        item.annotation = "the width of the energy step for reciprocal vectors";
        item.category = "Plane wave related variables";
        item.type = "Real";
        item.description = "In order to recover the accuracy of a constant energy cutoff calculation, the kinetic functional "
                          "is modified, which is used in variable-cell molecular dynamics (or in stress calculation).";
        item.default_value = "0.1";
        item.unit = "Ry";
        read_sync_double(input.erf_sigma);
        this->add_item(item);
    }
    {
        Input_Item item("stru_file");
        item.annotation = "the filename of file containing atom positions";
        item.category = "Input files";
        item.type = "String";
        item.description = "The name of the structure file containing various information about atom species, "
                          "including pseudopotential files, local orbitals files, cell information, atom positions, "
                          "and whether atoms should be allowed to move.";
        item.default_value = "STRU";
        read_sync_string(input.stru_file);
        this->add_item(item);
    }
    {
        Input_Item item("kpoint_file");
        item.annotation = "the name of file containing k points";
        item.category = "Input files";
        item.type = "String";
        item.description = "The name of the k-point file that includes the k-point information of Brillouin zone.";
        item.default_value = "KPT";
        read_sync_string(input.kpoint_file);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.stru_file == "")
            {
                GlobalV::ofs_warning << "kpoint_file is set to KPT when stru_file is not set" << std::endl;
                para.input.stru_file = "KPT";
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("pseudo_dir");
        item.annotation = "the directory containing pseudo files";
        item.category = "Input files";
        item.type = "String";
        item.description = "The directory of pseudopotential files. This parameter is combined with the "
                          "pseudopotential filenames in the STRU file to form the complete pseudopotential file paths.";
        item.default_value = "\"\"";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            if(item.get_size() == 0)
            {
                para.input.pseudo_dir = "";
            }
            else
            {
                para.input.pseudo_dir = to_dir(strvalue);
            }
        };
        sync_string(input.pseudo_dir);
        this->add_item(item);
    }
    {
        Input_Item item("orbital_dir");
        item.annotation = "the directory containing orbital files";
        item.category = "Input files";
        item.type = "String";
        item.description = "The directory to save numerical atomic orbitals. This parameter is combined with "
                          "orbital filenames in the STRU file to form the complete orbital file paths.";
        item.default_value = "\"\"";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            if(item.get_size() == 0)
            {
                para.input.orbital_dir = "";
            }
            else
            {
                para.input.orbital_dir = to_dir(strvalue);
            }
        };
        sync_string(input.orbital_dir);
        this->add_item(item);
    }
    {
        Input_Item item("read_file_dir");
        item.annotation = "directory of files for reading";
        item.category = "Input files";
        item.type = "String";
        item.description = "Location of files, such as the electron density (chgs1.cube), required as a starting point. "
                           "Standalone LR first reads the complete chg.cube/chgs*.cube set. If unavailable, it reads "
                           "the binary density file {suffix}-CHARGE-DENSITY.restart and performs inverse FFT onto the current grid. "
                           "The stored spin count must match the requested nspin exactly. "
                           "This reads ground-state density only; it does not resume a previous calculation.";
        item.default_value = "OUT.$suffix";
        read_sync_string(input.read_file_dir);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.read_file_dir == "auto")
            {
                para.input.read_file_dir = "OUT." + para.input.suffix;
            }
            para.input.read_file_dir = to_dir(para.input.read_file_dir);
        };
        this->add_item(item);
    }
    {
        Input_Item item("restart_load");
        item.annotation = "restart from disk";
        item.category = "Input files";
        item.type = "Boolean";
        item.description = "If restart_save is set to true and an electronic iteration is finished, calculations can be "
                          "restarted from the charge density file, which are saved in the former calculation.";
        item.default_value = "False";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.restart_load);
        this->add_item(item);
    }
}

} // namespace ModuleIO
