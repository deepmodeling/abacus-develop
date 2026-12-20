#include "read_input.h"

#include "read_input_tool.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace ModuleIO
{
void ReadInput::item_band_energy_output()
{
    {
        Input_Item item("out_eband");
        item.annotation = "output the band energy terms separately";
        item.category = "Output information";
        item.type = "Boolean";
        item.description =
            "Whether to print the band-decomposed energy of each Hamiltonian term in the files eband_kin.txt, "
            "eband_vl.txt, eband_vnl.txt, eband_hart.txt and eband_vxc.txt under the output directory. With "
            "out_app_flag = 2 each written step gets its own file with a g{step} suffix (for example eband_king2.txt), "
            "while modes 0/1 reuse the fixed names (mode 0 truncates, mode 1 appends one frame per written step). Each "
            "file starts with comment lines giving the ABACUS version, the timestamp, the ionic step and total energy, "
            "the expectation-value formula, and the units. The terms include the kinetic, pseudopotential (local + "
            "nonlocal), Hartree and exchange-correlation (including exact exchange if calculated).";
        item.description += " With TB09, the header reports Energy: N/A. This decomposition is unavailable with "
                            "tb09_augmentation atom, fit or full.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.out_eband);
        this->add_item(item);
    }
    {
        Input_Item item("out_eband_terms");
        item.annotation = "legacy alias for out_eband";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Legacy alias for out_eband, which outputs the band-decomposed energy of each Hamiltonian "
                           "term. If both out_eband and out_eband_terms are present, out_eband takes precedence.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        item.read_value = [](const Input_Item &item, Parameter &para)
        { para.input.out_eband_terms_compat = assume_as_boolean(item.str_values[0]); };
        add_bool_bcast(input.out_eband_terms_compat);
        this->add_item(item);
    }
}

void ReadInput::normalize_out_eband_alias(Parameter &param)
{
    const std::function<bool(const std::string &)> item_is_read = [this](const std::string &label)
    {
        const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator item = std::find_if(
            this->input_lists.begin(), this->input_lists.end(),
            [&label](const std::pair<std::string, Input_Item> &entry) { return entry.first == label; });
        return item != this->input_lists.end() && item->second.is_read();
    };

    // out_eband_terms is the legacy spelling of out_eband. Accepting it keeps
    // existing INPUT files working instead of aborting on an unknown keyword;
    // the canonical out_eband wins when both are present.
    const bool out_eband_is_read = item_is_read("out_eband");
    const bool out_eband_terms_is_read = item_is_read("out_eband_terms");
    if (out_eband_is_read)
    {
        if (out_eband_terms_is_read)
        {
            ModuleBase::WARNING("ReadInput", "both out_eband and out_eband_terms are set; out_eband takes precedence");
        }
    }
    else if (out_eband_terms_is_read)
    {
        param.input.out_eband = param.input.out_eband_terms_compat;
    }
}
} // namespace ModuleIO
