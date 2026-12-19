#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/constants.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_io/module_parameter/parameter.h"

#include <algorithm>
#include <cctype>

namespace ModuleIO
{
namespace
{
std::string functional_name(std::string name)
{
    std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) { return std::tolower(c); });
    return name;
}
bool hybrid_functional(const std::string &name)
{
    return xc_uses_exact_exchange(name) || name.find("hyb_") != std::string::npos;
}
} // namespace

void ReadInput::item_deepks()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("deepks_out_labels");
        item.annotation = ">0 compute descriptor for deepks. 1 used during training, 2 used for label production";
        item.category = "DeePKS";
        item.type = "Integer";
        item.description = R"(Print labels and descriptors for DeePKS in OUT.${suffix}. The names of these files start with "deepks".
* 0 : No output.
* 1 : Output intermediate files needed during DeePKS training.
* 2 : Output target labels for label preperation. The label files are named as deepks_<property>.npy or deepks_<property>.csr, where the units and formats are the same as label files <property>.npy or <property>.csr required for training, except that the first dimension (nframes) is excluded. System structrue files are also given in deepks_atom.npy and deepks_box.npy in the unit of Bohr, which means lattice_constant should be set to 1 when training.

[NOTE] When deepks_out_labels equals 1, the path of a numerical descriptor (an orb file) is needed to be specified under the NUMERICAL_DESCRIPTOR tag in the STRU file. This is not needed when deepks_out_labels equals 2.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_int(input.deepks_out_labels);
        this->add_item(item);
    }
    {
        Input_Item item("deepks_out_freq_elec");
        item.domain.set_rule("value>=0");
        item.domain.add_requirement("deepks_out_freq_elec>0", "deepks_out_labels>0");
        item.annotation = "electronic-step interval for DeePKS labels; 0 disables periodic output";
        item.category = "DeePKS";
        item.type = "Integer";
        item.description =
            "Requires libnpy and libtorch. Requires deepks_out_labels>0 when enabled. "
            "0 disables periodic electronic-step output. "
            "A positive value additionally saves the first electronic "
            "state and every deepks_out_freq_elec steps. Applies to both direct and gradient labels. "
            "For hybrid SCF, the same electronic-step interval applies independently in each outer loop. "
            "Electronic samples additionally contain the outer-loop index _exxN. "
            "Intermediate states contain electronic quantities and their "
            "precalculation operators. If convergence occurs on a scheduled output step, that state is written "
            "only as final labels, without an additional intermediate-state output. Converged SCF states produce final "
            "labels; an unconverged final state is saved "
            "with the _efinal suffix. Force and stress labels follow the corresponding postprocessing "
            "calculations "
            "when enabled, including unconverged SCF runs in non-pair mode. Paired force and stress labels require "
            "convergence.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_int(input.deepks_out_freq_elec);
        this->add_item(item);
    }
    {
        Input_Item item("deepks_out_freq_exx");
        item.domain.set_rule("value>=0");
        item.domain.add_requirement("deepks_out_freq_exx>0", "deepks_out_labels>0");
        item.annotation = "EXX outer-loop interval for DeePKS labels; 0 disables checkpoint output";
        item.category = "DeePKS";
        item.type = "Integer";
        item.description =
            "Requires libnpy and libtorch. Requires deepks_out_labels>0 when enabled. "
            "0 disables EXX checkpoint output. A positive value saves labels at every deepks_out_freq_exx-th "
            "inner-loop convergence in hybrid SCF, counting the first completed inner loop as 1. "
            "The frequency is independent of deepks_out_freq_elec; coincident samples are written once. "
            "Only the main SCF EXX outer loop determines this frequency. "
            "Electronic samples have both _eN and _exxN suffixes, with the outer-loop index starting from zero. "
            "For deepks_pair=0, _exx0 may contain semilocal pre-convergence data before exact exchange is activated. "
            "For deepks_pair=1, both requested functionals are evaluated at each sampled density, including _exx0. "
            "The overall converged state is written as final labels.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_int(input.deepks_out_freq_exx);
        this->add_item(item);
    }
    {
        Input_Item item("deepks_scf");
        item.annotation = ">0 add V_delta to Hamiltonian";
        item.category = "DeePKS";
        item.type = "Boolean";
        item.description = "perform self-consistent field iteration in DeePKS method"
                          "\n\n[NOTE] A trained, traced model file is needed.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.deepks_scf);
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
#ifndef __MLALGO
            if (para.input.deepks_scf || para.input.deepks_out_labels || para.input.deepks_bandgap
                || para.input.deepks_v_delta)
            {
                ModuleBase::WARNING_QUIT("Input_conv", "please compile with DeePKS");
            }
#endif
            // if (!para.input.deepks_scf && para.input.deepks_out_labels == 1)
            // {
            //     ModuleBase::WARNING_QUIT("Input_conv", "deepks_out_labels = 1 requires deepks_scf = 1");
            // }
        };
        this->add_item(item);
    }
    {
        Input_Item item("deepks_grad");
        item.annotation = "output descriptor-gradient label intermediates for DeePKS training";
        item.category = "DeePKS";
        item.type = "Boolean";
        item.description =
            "Requires libnpy and libtorch. Output the current functional's energy, force and stress labels and "
            "descriptor-gradient precalculations. With deepks_pair=0, negative deepks_v_delta enables the real-space "
            "Hamiltonian Gram matrix, dot_phialpha_hamilt and gevdm; zero disables Hamiltonian labels and positive "
            "values are unsupported. Differences between separate calculations are formed externally. With "
            "deepks_pair=1, always output real-space Hamiltonian metrics and projections, independently of "
            "deepks_v_delta. Force and stress metrics/projections are included when their calculations are enabled. "
            "Stress labels use Omega*sigma in Hartree with six independent components. Requires deepks_out_labels=1, "
            "nspin=1 and eigenvalue descriptors. Requires gamma_only=0; for a Gamma-point calculation, use a single "
            "Gamma point in the KPT file. Label output is inactive with deepks_out_labels=0.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.deepks_grad);
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            if (para.input.deepks_grad && para.input.gamma_only)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "deepks_grad requires gamma_only=0. For a Gamma-point calculation, set a single Gamma "
                                 "point in KPT.");
            }
            if (para.input.deepks_out_labels == 0)
            {
                return;
            }
            if (para.input.deepks_grad && para.input.nspin != 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_grad currently supports nspin 1 only");
            }
            if (para.input.deepks_grad && para.input.deepks_out_labels != 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_grad requires deepks_out_labels 1");
            }
            if (para.input.deepks_grad && para.input.deepks_bandgap != 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_bandgap is not supported with deepks_grad");
            }
            if (para.input.deepks_grad && para.input.deepks_equiv)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_grad requires eigenvalue descriptors, not deepks_equiv");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("deepks_pair");
        item.add_choice_requirement({"true"}, "deepks_out_labels==1");
        item.annotation = "output same-density paired-functional labels in direct or gradient form";
        item.category = "DeePKS";
        item.type = "Boolean";
        item.description =
            "Requires libnpy and libtorch. Output target-minus-base labels at the same density for XC "
            "functionals, including named hybrid functionals in LibRI builds. deepks_pair_base and deepks_pair_target "
            "name the two functionals; dft_functional selects "
            "the active side. The active hybrid uses INPUT exchange settings; an auxiliary hybrid uses its standard "
            "functional-specific exchange parameters and the INPUT numerical thresholds. Requires deepks_out_labels=1, "
            "nspin=1, eigenvalue descriptors and deepks_bandgap=0. "
            "With deepks_grad=0, output direct energy, Hamiltonian, force and "
            "stress differences and the corresponding force/stress precalculations; deepks_v_delta selects the "
            "Hamiltonian representation. With deepks_grad=1, "
            "output the raw metric A^T A and projection A^T DeltaX. deepks_out_freq_elec controls first-step and "
            "interval sampling; force and stress pairs are written after convergence. Each electronic sample is saved "
            "separately with an _eN suffix in DeePKS_Labels_Elec; hybrid SCF samples append _exxN for the outer "
            "loop number, starting from zero. deepks_out_freq_exx independently controls inner-loop convergence "
            "checkpoint sampling. "
            "Converged labels have no electronic-step suffix. "
            "Hamiltonian metrics/projections always use real space when deepks_grad=1, independently of "
            "deepks_v_delta. "
            "An unconverged SCF exit writes electronic samples with "
            "the _efinal suffix. Specify dft_functional and at least one pair functional; the omitted side defaults to "
            "dft_functional. Both names must differ and exactly one must match dft_functional. Both named references "
            "exclude the model correction.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.deepks_pair);
        item.reset_value = [](const Input_Item &, Parameter &para)
        {
            if (!para.input.deepks_pair)
            {
                return;
            }
            std::string &base = para.input.deepks_pair_base;
            std::string &target = para.input.deepks_pair_target;
            base = functional_name(base);
            target = functional_name(target);
            const std::string active = functional_name(para.input.dft_functional);
            if (base == "none" && target != "none")
            {
                base = active;
            }
            else if (target == "none" && base != "none")
            {
                target = active;
            }
        };
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            if (!para.input.deepks_pair)
            {
                return;
            }
            if (para.input.deepks_out_labels != 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_pair requires deepks_out_labels 1");
            }
            if (para.input.deepks_bandgap != 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "paired band-gap labels are not implemented");
            }
            if (para.input.deepks_equiv)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_pair requires eigenvalue descriptors");
            }
            if (para.input.nspin != 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_pair currently supports nspin 1 only");
            }
            const std::string base = functional_name(para.input.deepks_pair_base);
            const std::string target = functional_name(para.input.deepks_pair_target);
            const std::string active = functional_name(para.input.dft_functional);
            if (hybrid_functional(active) || hybrid_functional(base) || hybrid_functional(target))
            {
#ifndef __EXX
                ModuleBase::WARNING_QUIT("ReadInput", "hybrid deepks_pair requires LibRI support");
#else
                if ((hybrid_functional(base) && !xc_uses_exact_exchange(base)) ||
                    (hybrid_functional(target) && !xc_uses_exact_exchange(target)))
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "deepks_pair requires supported named hybrid functionals");
                }
                if (para.input.kpar != 1)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "hybrid deepks_pair requires kpar=1");
                }
#endif
            }
            if (base == "none" || target == "none")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_pair requires at least one pair functional");
            }
            if (active == "default" || active == "none" || base == "default" || target == "default")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_pair requires explicit XC functional names");
            }
            if (base == target)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_pair_base and deepks_pair_target must differ");
            }
            const bool active_is_base = active == base;
            const bool active_is_target = active == target;
            if (!active_is_base && !active_is_target)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "dft_functional must equal deepks_pair_base or deepks_pair_target");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("deepks_pair_fixed_dm");
        item.annotation = "evaluate paired labels at a supplied density matrix";
        item.category = "DeePKS";
        item.type = "Boolean";
        item.description =
            "Requires libnpy and libtorch. Read the native out_dmk files from read_file_dir and evaluate paired "
            "energy and Hamiltonian labels once, without SCF iterations or mixing. Use the same structure, NAOs "
            "and k mesh as the source calculation. Set init_chg=dmk and symmetry=0 or -1. "
            "DM(R) input is planned for a future release. "
            "Use out_dmk 1 17 to preserve the matrix precision. "
            "Leave diago_proc at 0 or set it to the total number of MPI processes. "
            "Requires nspin=1, kpar=bndpar=1, deepks_scf=0, cal_force=cal_stress=0 and "
            "deepks_out_freq_elec=deepks_out_freq_exx=0.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and deepks_pair==true");
        read_sync_bool(input.deepks_pair_fixed_dm);
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            const Input_para &inp = para.input;
            if (!inp.deepks_pair_fixed_dm)
            {
                return;
            }
            if (inp.init_chg == "dmr")
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "DM(R) input for deepks_pair_fixed_dm is planned for a future release. "
                                 "Set init_chg=dmk and supply DM(k) files generated with out_dmk 1 17.");
            }
            if (!inp.deepks_pair || inp.calculation != "scf" || inp.basis_type != "lcao" ||
                inp.esolver_type != "ksdft" || inp.init_chg != "dmk" || inp.deepks_scf)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "deepks_pair_fixed_dm requires a label-only LCAO KS SCF input "
                                 "with deepks_pair=1, deepks_scf=0 and init_chg=dmk");
            }
            if ((inp.symmetry != "0" && inp.symmetry != "-1") || inp.kpar != 1 || inp.bndpar != 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_pair_fixed_dm requires symmetry=0 or -1, kpar=bndpar=1");
            }
            if (inp.diago_proc != 0 && inp.diago_proc != para.sys.nproc)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "deepks_pair_fixed_dm requires one diagonalization group. "
                                 "Set diago_proc to 0 or the total number of MPI processes.");
            }
            if (inp.cal_force || inp.cal_stress || inp.deepks_out_freq_elec || inp.deepks_out_freq_exx)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "deepks_pair_fixed_dm requires cal_force=cal_stress=0 and "
                                 "deepks_out_freq_elec=deepks_out_freq_exx=0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("deepks_pair_base");
        item.annotation = "base functional for paired fixed-density labels";
        item.category = "DeePKS";
        item.type = "String";
        item.description = "Requires libnpy and libtorch. Base functional B in E_target[rho]-E_base[rho] and "
                           "A[rho]^T(H_target[rho]-H_base[rho]). "
                           "Defaults to dft_functional when only deepks_pair_target is specified.";
        item.default_value = "None";
        item.unit = "";
        item.set_availability("basis_type==lcao and deepks_pair==true");
        read_sync_string(input.deepks_pair_base);
        this->add_item(item);
    }
    {
        Input_Item item("deepks_pair_target");
        item.annotation = "target functional for paired fixed-density labels";
        item.category = "DeePKS";
        item.type = "String";
        item.description =
            "Requires libnpy and libtorch. Target functional T in E_target[rho]-E_base[rho] and "
            "A[rho]^T(H_target[rho]-H_base[rho]). Defaults to dft_functional when only deepks_pair_base is specified.";
        item.default_value = "None";
        item.unit = "";
        item.set_availability("basis_type==lcao and deepks_pair==true");
        read_sync_string(input.deepks_pair_target);
        this->add_item(item);
    }
    {
        Input_Item item("deepks_equiv");
        item.annotation = "whether to use equivariant version of DeePKS";
        item.category = "DeePKS";
        item.type = "Boolean";
        item.description = "whether to use equivariant version of DeePKS"
                          "\n\n[NOTE] The equivariant version of DeePKS-kit is still under development, "
                          "so this feature is currently only intended for internal usage.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.deepks_equiv);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.deepks_equiv && para.input.deepks_bandgap)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "equivariant version of DeePKS is not implemented yet");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("deepks_model");
        item.annotation = "file dir of traced pytorch model: 'model.ptg";
        item.category = "DeePKS";
        item.type = "String";
        item.description = "the path of the trained, traced neural network model file generated by deepks-kit";
        item.default_value = "None";
        item.unit = "";
        item.set_availability("basis_type==lcao and deepks_scf==true");
        read_sync_string(input.deepks_model);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_lmax");
        item.annotation = "lmax used in generating spherical bessel functions";
        item.category = "DeePKS";
        item.type = "Integer";
        item.description = "the maximum angular momentum of the Bessel functions generated as the projectors in DeePKS - NOte: To generate such projectors, set calculation type to gen_bessel in ABACUS. See also calculation.";
        item.default_value = "2";
        item.unit = "";
        item.set_availability("calculation==gen_bessel");
        read_sync_int(input.bessel_descriptor_lmax);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_ecut");
        item.annotation = "energy cutoff for spherical bessel functions(Ry)";
        item.category = "DeePKS";
        item.type = "String";
        item.description = "energy cutoff of Bessel functions";
        item.default_value = "same as ecutwfc";
        item.unit = "Ry";
        item.set_availability("calculation==gen_bessel");
        read_sync_string(input.bessel_descriptor_ecut);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.bessel_descriptor_ecut == "default")
            {
                para.input.bessel_descriptor_ecut = std::to_string(para.input.ecutwfc);
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (std::stod(para.input.bessel_descriptor_ecut) < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "bessel_descriptor_ecut must >= 0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_tolerence");
        item.annotation = "tolerence for spherical bessel root";
        item.category = "DeePKS";
        item.type = "Real";
        item.description = "tolerance for searching the zeros of Bessel functions";
        item.default_value = "1.0e-12";
        item.unit = "";
        item.set_availability("calculation==gen_bessel");
        read_sync_double(input.bessel_descriptor_tolerence);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_rcut");
        item.domain.set_rule("value>=0");
        item.annotation = "radial cutoff for spherical bessel functions(a.u.)";
        item.category = "DeePKS";
        item.type = "Real";
        item.description = "cutoff radius of Bessel functions";
        item.default_value = "6.0";
        item.unit = "Bohr";
        item.set_availability("calculation==gen_bessel");
        read_sync_double(input.bessel_descriptor_rcut);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_smooth");
        item.annotation = "spherical bessel smooth or not";
        item.category = "DeePKS";
        item.type = "Boolean";
        item.description = "smooth the Bessel functions at radius cutoff";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("calculation==gen_bessel");
        read_sync_bool(input.bessel_descriptor_smooth);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_sigma");
        item.annotation = "sphereical bessel smearing_sigma";
        item.category = "DeePKS";
        item.type = "Real";
        item.description = "smooth parameter at the cutoff radius of projectors";
        item.default_value = "0.1";
        item.unit = "Bohr";
        item.set_availability("calculation==gen_bessel");
        read_sync_double(input.bessel_descriptor_sigma);
        this->add_item(item);
    }
    {
        Input_Item item("deepks_bandgap");
        item.domain.set_choices({"0", "1", "2", "3"});
        item.annotation = ">0 for bandgap label";
        item.category = "DeePKS";
        item.type = "Integer";
        item.description = R"(include bandgap label for DeePKS training
* 0: Don't include bandgap label
* 1: Include target bandgap label (see deepks_band_range for more details)
* 2: Include multiple bandgap label (see deepks_band_range for more details)
* 3: Used for systems containing H atoms. Here HOMO is defined as the max occupation except H atoms and the bandgap label is the energy between HOMO and (HOMO + 1))";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao and deepks_scf==true");
        read_sync_int(input.deepks_bandgap);
        this->add_item(item);
    }
    {
        Input_Item item("deepks_band_range");
        item.annotation = "(int, int) range of bands for bandgap label";
        item.category = "DeePKS";
        item.type = "Integer*2";
        item.description = R"(The first value should not be larger than the second one and the meaning differs in different cases below
* deepks_bandgap is 1: Bandgap label is the energy between LUMO + deepks_band_range[0] and LUMO + deepks_band_range[1]. If not set, it will calculate energy between HOMO and LUMO states.
* deepks_bandgap is 2: Bandgap labels are energies between HOMO and all states in range [LUMO + deepks_band_range[0], LUMO + deepks_band_range[1]] (Thus there are deepks_band_range[1] - deepks_band_range[0] + 1 bandgaps in total). If HOMO is included in the setting range, it will be ignored since it will always be zero and has no valuable messages (deepks_band_range[1] - deepks_band_range[0] bandgaps in this case). NOTICE: The set range can be greater than, less than, or include the value of HOMO. In the bandgap label, we always calculate the energy of the state in the set range minus the energy of HOMO state, so the bandgap can be negative if the state is lower than HOMO.)";
        item.default_value = "-1 0";
        item.unit = "";
        item.set_availability("basis_type==lcao and deepks_scf==true and deepks_bandgap in [1, 2]");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.deepks_band_range[0] = std::stod(item.str_values[0]);
            para.input.deepks_band_range[1] = std::stod(item.str_values[1]);
        };
        sync_intvec(input.deepks_band_range, 2, 0);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.deepks_bandgap == 1)
            {
                if (para.input.deepks_band_range[0] >= para.input.deepks_band_range[1])
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "deepks_band_range[0] must be smaller than deepks_band_range[1] for deepks_bandgap = 1.");
                }
            }
            else if (para.input.deepks_bandgap == 2)
            {
                if (para.input.deepks_band_range[0] > para.input.deepks_band_range[1])
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "deepks_band_range[0] must be no more than deepks_band_range[1] for deepks_bandgap = 2.");
                }
            }
            else
            {
                if (para.input.deepks_band_range[0] != -1 || para.input.deepks_band_range[1] != 0)
                {
                    ModuleBase::WARNING("ReadInput", "deepks_band_range is used for deepks_bandgap = 1/2. Ignore its setting for other cases.");
                }
            } 
        };
        this->add_item(item);
    }
    {
        Input_Item item("deepks_v_delta");
        item.domain.set_choices({"-2", "-1", "0", "1", "2"});
        item.annotation = "!=0 for v_delta/v_delta_R label. when output, 1 for vdpre, 2 for phialpha and grad_evdm (can save memory )"
                          " -1 for vdrpre, -2 for phialpha_r and gevdm (can save memory)";
        item.category = "DeePKS";
        item.type = "Integer";
        item.description =
            R"(Requires libnpy and libtorch. Include V_delta/V_delta_R (Hamiltonian in k/real space) label for DeePKS training. When deepks_out_labels is true and deepks_v_delta > 0 (k space), ABACUS will output deepks_hbase.npy, deepks_vdelta.npy and deepks_htot.npy(htot=hbase+vdelta). When deepks_out_labels is true and deepks_v_delta < 0 (real space), ABACUS will output deepks_hrtot.csr, deepks_hrdelta.csr. Some more files output for different settings. NOTICE: To match the unit Normally used in DeePKS, the unit of Hamiltonian in k space is Hartree. Real-space Hamiltonian labels also use Hartree.
* deepks_v_delta = 1: deepks_vdpre.npy, which is used to calculate V_delta during DeePKS training.
* deepks_v_delta = 2: deepks_phialpha.npy and deepks_gevdm.npy, which can be used to calculate deepks_vdpre.npy. A recommanded method for memory saving.
* deepks_v_delta = -1: deepks_vdrpre.npy, which is used to calculate V_delta_R during DeePKS training.
* deepks_v_delta = -2: deepks_phialpha_r.npy and deepks_gevdm.npy, which can be used to calculate deepks_vdrpre.npy. A recommanded method for memory saving.

With deepks_pair=1 and deepks_grad=0, output target-minus-base Hamiltonians using the selected representation. With deepks_grad=1 and deepks_pair=0, 0 disables Hamiltonian labels, while -1 and -2 both output the real-space Gram matrix, dot_phialpha_hamilt and gevdm; positive values are unsupported. With deepks_grad=1 and deepks_pair=1, this parameter does not select the output: real-space Hamiltonian metrics and projections are always written. Real-space Hamiltonian labels require gamma_only=0; for a Gamma-point calculation, specify a single Gamma point in KPT.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_int(input.deepks_v_delta);
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            if (para.input.deepks_v_delta < -2 || para.input.deepks_v_delta > 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "deepks_v_delta must be integer in [-2, 2]");
            }
            if (para.input.deepks_out_labels > 0 && para.input.deepks_v_delta < 0 && para.input.gamma_only)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "Real-space DeePKS Hamiltonian labels require gamma_only=0. For a Gamma-point "
                                 "calculation, set a single Gamma point in KPT.");
            }
            if (para.input.deepks_out_labels == 1 && para.input.deepks_grad && !para.input.deepks_pair &&
                para.input.deepks_v_delta > 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "non-pair deepks_grad supports deepks_v_delta <= 0 only");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("deepks_out_unittest");
        item.add_choice_requirement({"true"}, "deepks_out_labels==1 and deepks_scf==true");
        item.annotation = "if set 1, prints intermediate quantities that shall "
                          "be used for making unit test";
        item.category = "DeePKS";
        item.type = "Boolean";
        item.description = "generate files for constructing DeePKS unit test"
                          "\n\n[NOTE] Not relevant when running actual calculations. "
                          "When set to 1, ABACUS needs to be run with only 1 process.";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.deepks_out_unittest);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.deepks_out_unittest)
            {
                if (para.input.cal_force != 1 || para.input.cal_stress != 1)
                {
                    ModuleBase::WARNING_QUIT("ReadInput",
                                             "force and stress are required in generating deepks unittest");
                }
            }
        };
        this->add_item(item);
    }
}
} // namespace ModuleIO
