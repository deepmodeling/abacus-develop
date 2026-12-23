#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_xc/general_exx_info.h"

#include <algorithm>
#include <cctype>
#include <string>

namespace ModuleIO
{

namespace
{
// Normalize a functional name to lowercase for comparison.
std::string functional_name(std::string name)
{
    std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) { return std::tolower(c); });
    return name;
}
// Whether the named functional uses exact exchange (hybrid functional).
bool hybrid_functional(const std::string& name)
{
    return xc_uses_exact_exchange(name) || name.find("hyb_") != std::string::npos;
}
} // namespace

void ReadInput::item_deepks_pair()
{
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
}
} // namespace ModuleIO
