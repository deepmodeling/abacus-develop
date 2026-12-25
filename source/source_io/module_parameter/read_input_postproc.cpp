#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
namespace ModuleIO
{
void ReadInput::item_postprocess()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.

    this->item_dos_stm();

    // Electronic Conductivity
    this->item_cond();

    // berry_wannier
    {
        Input_Item item("berry_phase");
        item.annotation = "calculate berry phase or not";
        item.category = "Berry phase and wannier90 interface";
        item.type = "Boolean";
        item.description = R"(Controls the calculation of Berry phase
* true: Calculate Berry phase.
* false: Do not calculate Berry phase.)";
        item.default_value = "false";
        item.unit = "";
        read_sync_bool(input.berry_phase);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.berry_phase)
            {
                if (para.input.basis_type != "pw" && para.input.basis_type != "lcao")
                {
                    ModuleBase::WARNING_QUIT("ReadInput",
                                             "calculate berry phase, please "
                                             "set basis_type = pw or lcao");
                }
                if (para.input.calculation != "nscf")
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "calculate berry phase, please set calculation = nscf");
                }
                if (!(para.input.gdir == 1 || para.input.gdir == 2 || para.input.gdir == 3))
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "calculate berry phase, please set gdir = 1 or 2 or 3");
                }
                if (para.input.symmetry != "-1")
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "calculate berry phase, please set symmetry = -1");
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("gdir");
        item.annotation = "calculate the polarization in the direction of the "
                          "lattice vector";
        item.category = "Berry phase and wannier90 interface";
        item.type = "Integer";
        item.description = R"(The direction of the polarization in the lattice vector for Berry phase calculation
* 1: Calculate the polarization in the direction of the lattice vector a_1 defined in the STRU file.
* 2: Calculate the polarization in the direction of the lattice vector a_2 defined in the STRU file.
* 3: Calculate the polarization in the direction of the lattice vector a_3 defined in the STRU file.)";
        item.default_value = "3";
        item.unit = "";
        read_sync_int(input.gdir);
        this->add_item(item);
    }

    // wannier90 interface
    this->item_wannier();
}
} // namespace ModuleIO
