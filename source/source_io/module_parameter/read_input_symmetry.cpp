#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/tool_quit.h"

namespace ModuleIO
{

void ReadInput::item_symmetry()
{
    {
        Input_Item item("symmetry");
        item.domain.set_choices({"-1", "0", "1"});
        item.add_choice_requirement({"-1", "0"}, "exx_symmetry_realspace==false");
        item.annotation = "the control of symmetry";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Takes value 1, 0 or -1.
* -1: No symmetry will be considered. It is recommended to set -1 for non-colinear + soc calculations, where time reversal symmetry is broken sometimes.
* 0: Only time reversal symmetry would be considered in symmetry operations, which implied k point and -k point would be treated as a single k point with twice the weight.
* 1: Symmetry analysis will be performed to determine the type of Bravais lattice and associated symmetry operations (point groups, space groups, primitive cells, and irreducible k-points). For a magnetic system, the symmetry of the initial magnetic structure will be analyzed and preserved.

[NOTE] The usual default is `symmetry 1` for SCF and `symmetry 0` for RI-RS exchange, get_wf and get_pchg. Spin-orbit coupling defaults to `symmetry -1`. When reusing SCF coefficients, set symmetry explicitly to the SCF value, including -1 when used. When symmetry is enabled (value 1), k-points are reduced to the irreducible Brillouin zone (IBZ). For explicit k-point lists with custom weights (see KPT file), the custom weights are preserved during symmetry reduction. For Monkhorst-Pack grids, uniform weights are used.)";
        item.default_value = "1 normally; 0 or -1 depending on the calculation and enabled features.";
        read_sync_string(input.symmetry);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.symmetry == "default")
            {
                if (para.input.lspinorb == 1)
                {
                    para.input.symmetry = "-1";
                }
                else if (para.input.exx_method == "rirs")
                {
                    // RI-RS can pair k with -k, but cannot rotate a full crystal star.
                    para.input.symmetry = "0";
                }
                else if (para.input.gamma_only || para.input.calculation == "nscf" || para.input.calculation == "get_s"
                    || para.input.calculation == "get_pchg" || para.input.calculation == "get_wf")
                {
                    para.input.symmetry = "0";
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
}
} // namespace ModuleIO
