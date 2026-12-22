#include "read_input.h"

#include <algorithm>
#include <string>

#include "source_base/tool_quit.h"

namespace ModuleIO
{

void ReadInput::normalize_occ_mat_options(Parameter& param)
{
    // init_occ_mat is the current name of the former omc parameter; keep
    // accepting omc so that INPUT files written by older versions still work.
    const auto item_is_read = [this](const std::string& label) {
        const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator item = std::find_if(
            this->input_lists.begin(),
            this->input_lists.end(),
            [&label](const std::pair<std::string, Input_Item>& entry) { return entry.first == label; });
        return item != this->input_lists.end() && item->second.is_read();
    };

    const bool init_occ_mat_is_read = item_is_read("init_occ_mat");
    const bool omc_is_read = item_is_read("omc");
    if (init_occ_mat_is_read)
    {
        if (omc_is_read)
        {
            ModuleBase::WARNING("ReadInput", "both init_occ_mat and omc are set; init_occ_mat takes precedence");
        }
    }
    else
    {
        param.input.init_occ_mat = param.input.omc;
    }
}

void ReadInput::normalize_hs_output_options(Parameter& param)
{
    const auto item_is_read = [this](const std::string& label) {
        const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator item = std::find_if(
            this->input_lists.begin(),
            this->input_lists.end(),
            [&label](const std::pair<std::string, Input_Item>& entry) { return entry.first == label; });
        return item != this->input_lists.end() && item->second.is_read();
    };

    const bool out_hsk_is_read = item_is_read("out_hsk");
    const bool out_mat_hs_is_read = item_is_read("out_mat_hs");
    if (out_hsk_is_read)
    {
        if (out_mat_hs_is_read)
        {
            ModuleBase::WARNING("ReadInput", "both out_hsk and out_mat_hs are set; out_hsk takes precedence");
        }
    }
    else
    {
        param.input.out_hsk = param.input.out_mat_hs;
    }

    const bool out_hsr_is_read = item_is_read("out_hsr");
    const bool out_mat_hs2_is_read = item_is_read("out_mat_hs2");
    const bool out_hsr_npz_is_read = item_is_read("out_hsr_npz");
    if (out_hsr_is_read)
    {
        if (out_mat_hs2_is_read || out_hsr_npz_is_read)
        {
            ModuleBase::WARNING(
                "ReadInput",
                "out_hsr is set together with out_mat_hs2 or out_hsr_npz; out_hsr takes precedence");
        }
        param.input.out_hsr_npz = false;
    }
    else if (param.input.out_mat_hs2[0] != 0)
    {
        param.input.out_hsr = param.input.out_mat_hs2;
    }
    else if (param.input.out_hsr_npz)
    {
        param.input.out_hsr[0] = 3;
        param.input.out_hsr[1] = 8;
    }

    if (param.input.qo_switch)
    {
        param.input.out_hsk[0] = 1;
    }

    // Merge the legacy out_mat_h_* aliases into their canonical k-space names.
    // Each alias is accepted for backward compatibility; when both names are
    // present the canonical new name takes precedence. out_mat_h_t is an alias
    // for out_mat_tk because both produce the T(k) NAO text matrices (the
    // former via the redundant write_h_t path, now removed).
    const auto merge_alias = [&](const char* new_label, const char* old_label,
                                 std::vector<int>& new_val, const std::vector<int>& old_val) {
        const bool new_is_read = item_is_read(new_label);
        const bool old_is_read = item_is_read(old_label);
        if (new_is_read)
        {
            if (old_is_read)
            {
                ModuleBase::WARNING("ReadInput",
                                    std::string("both ") + new_label + " and " + old_label
                                        + " are set; " + new_label + " takes precedence");
            }
        }
        else if (old_is_read)
        {
            new_val = old_val;
        }
    };

    merge_alias("out_mat_tk", "out_mat_h_t", param.input.out_mat_tk, param.input.out_mat_h_t);
    merge_alias("out_mat_vnlk", "out_mat_h_vnl", param.input.out_mat_vnlk, param.input.out_mat_h_vnl);
    merge_alias("out_mat_vlk", "out_mat_h_vl", param.input.out_mat_vlk, param.input.out_mat_h_vl);
    merge_alias("out_mat_vhk", "out_mat_h_vh", param.input.out_mat_vhk, param.input.out_mat_h_vh);
    merge_alias("out_mat_vxck", "out_mat_h_vxc", param.input.out_mat_vxck, param.input.out_mat_h_vxc);
    merge_alias("out_mat_exxk", "out_mat_h_exx", param.input.out_mat_exxk, param.input.out_mat_h_exx);
}

void ReadInput::normalize_out_eband_alias(Parameter& param)
{
    const auto item_is_read = [this](const std::string& label) {
        const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator item = std::find_if(
            this->input_lists.begin(),
            this->input_lists.end(),
            [&label](const std::pair<std::string, Input_Item>& entry) { return entry.first == label; });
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

void ReadInput::normalize_td_output_frequency(Parameter& param)
{
    const auto item_is_read = [this](const std::string& label) {
        const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator item = std::find_if(
            this->input_lists.begin(),
            this->input_lists.end(),
            [&label](const std::pair<std::string, Input_Item>& entry) { return entry.first == label; });
        return item != this->input_lists.end() && item->second.is_read();
    };

    // out_freq_td is the legacy RT-TDDFT spelling of out_freq_ion. Both counted
    // completed electronic evolution steps, so the value can be forwarded
    // unchanged. The canonical out_freq_ion wins when both are present.
    if (!item_is_read("out_freq_td"))
    {
        return;
    }
    if (param.input.esolver_type != "tddft")
    {
        ModuleBase::WARNING("ReadInput", "out_freq_td is only available in RT-TDDFT and is ignored");
        return;
    }
    ModuleBase::WARNING("ReadInput", "out_freq_td is deprecated; use out_freq_ion instead");
    if (item_is_read("out_freq_ion"))
    {
        ModuleBase::WARNING("ReadInput", "both out_freq_ion and out_freq_td are set; out_freq_ion takes precedence");
        return;
    }
    if (param.input.out_freq_td_compat > 0)
    {
        param.input.out_freq_ion = param.input.out_freq_td_compat;
    }
}

void ReadInput::normalize_dm_output_options(Parameter& param)
{
    const auto item_is_read = [this](const std::string& label) {
        const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator item = std::find_if(
            this->input_lists.begin(),
            this->input_lists.end(),
            [&label](const std::pair<std::string, Input_Item>& entry) { return entry.first == label; });
        return item != this->input_lists.end() && item->second.is_read();
    };

    // out_dm_npz is the legacy spelling of out_dmr with format 2. It is mapped
    // to the canonical parameter so that a single code path writes the npz
    // matrices; the canonical out_dmr wins when both are present.
    if (!item_is_read("out_dm_npz"))
    {
        return;
    }
    ModuleBase::WARNING("ReadInput", "out_dm_npz is deprecated; use out_dmr 2 instead");
    if (item_is_read("out_dmr"))
    {
        ModuleBase::WARNING("ReadInput", "both out_dmr and out_dm_npz are set; out_dmr takes precedence");
        return;
    }
    // Match the out_dmr reset rule: wavefunction/partial-charge runs do not
    // write DM(R), so the alias must not turn it back on.
    if (param.input.calculation == "get_wf" || param.input.calculation == "get_pchg")
    {
        return;
    }
    if (param.input.out_dm_npz_compat)
    {
        param.input.out_dmr[0] = 2;
    }
}
} // namespace ModuleIO
