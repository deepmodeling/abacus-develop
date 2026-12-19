#include <set>
#include "source_base/module_out/filename.h"
#include "source_base/tool_quit.h"

namespace ModuleIO
{
std::string filename_output(const std::string& directory, const std::string& property,
                            const std::string& basis, const int ik_local,
                            const std::vector<int>& ik2iktot, const int nspin, const int nkstot,
                            const int out_type, const int out_app_flag, const bool gamma_only,
                            const int istep, const int iter, const int band,
                            const std::string& component, const int band_group,
                            const std::string& variant, const int spin)
{
    static const std::set<std::string> valid_properties = {
        "wf", "chg", "hk", "sk", "t", "tk", "vxc", "vxcmo", "vxck", "vlk", "vnlk", "vhk", "vexxk", "dos"};
    if (valid_properties.find(property) == valid_properties.end())
    {
        ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "unknown property in filename function");
    }

    if (!basis.empty())
    {
        static const std::set<std::string> valid_basis = {"pw", "nao"};
        if (valid_basis.find(basis) == valid_basis.end())
        {
            ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "unknown basis in filename function");
        }
    }

    if (band < 0)
    {
        ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "band index should not be negative");
    }
    if (band_group < 0)
    {
        ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "band group should not be negative");
    }
    if (spin < 0 || spin > 4)
    {
        ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "spin index should be 0, 1, 2, 3 or 4");
    }
    if (!component.empty() && component != "re" && component != "im")
    {
        ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "component should be empty, re or im");
    }
    if (nspin <= 0)
    {
        ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "nspin should be positive");
    }
    if (nkstot <= 0)
    {
        ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "nkstot should be positive");
    }
    if (ik_local < -1)
    {
        ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "ik_local should not be less than -1");
    }
    if (ik_local >= 0)
    {
        // With kpar > 1 each pool only owns a slice of the global k points,
        // so the mapping may be shorter than nkstot but must cover ik_local.
        if (ik2iktot.size() > static_cast<size_t>(nkstot))
        {
            ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "ik2iktot size should not exceed nkstot");
        }
        if (ik_local >= static_cast<int>(ik2iktot.size()))
        {
            ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "ik_local exceeds the ik2iktot size");
        }
    }

    // global 0-based k-point index
    int ik0 = (ik_local >= 0) ? ik2iktot[ik_local] : -1;
    const bool has_k = (ik_local >= 0);

    // spin block. mohan add 2026-01-04, overlap matrix is the same for any spin
    std::string spin_block;
    if (property != "sk")
    {
        if (spin > 0)
        {
            spin_block = "s" + std::to_string(spin);
        }
        else if (nspin == 2 && has_k)
        {
            const int half_k = nkstot / 2;
            if (ik0 >= half_k)
            {
                spin_block = "s2";
                ik0 -= half_k;
            }
            else
            {
                spin_block = "s1";
            }
        }
        else if (nspin == 4)
        {
            spin_block = "s4";
        }
    }

    std::string fn_out = directory + property;

    // band block
    if (band > 0)
    {
        fn_out += "i" + std::to_string(band);
    }

    // k-point block. A property whose name already ends in 'k' denotes a
    // k-space quantity (hk, sk, tk, vhk, vlk, vnlk, vxck, vexxk, ...); the
    // k-point index then needs no extra 'k' prefix, otherwise the filename
    // would contain a doubled 'k' (e.g. vhkk1).
    if (has_k && !gamma_only)
    {
        if (!property.empty() && property.back() == 'k')
        {
            fn_out += std::to_string(ik0 + 1);
        }
        else
        {
            fn_out += "k" + std::to_string(ik0 + 1);
        }
    }

    fn_out += spin_block;

    // Band groups come before the step blocks, so a grouped file reads
    // wfk1b1g2 instead of wfk1g2b1.
    if (band_group > 0)
    {
        fn_out += "b" + std::to_string(band_group);
    }

    // only mode 2 writes each ionic step to a separate g{step} file
    if (istep >= 0 && out_app_flag == 2)
    {
        fn_out += "g" + std::to_string(istep + 1); // istep starts from 0
    }

    // only mode 2 writes each electronic iteration to a separate e{iter} file;
    // iter is already 1-based (the first SCF iteration is e1), so it is
    // embedded as is instead of adding one like istep below.
    if (iter >= 0 && out_app_flag == 2)
    {
        fn_out += "e" + std::to_string(iter);
    }

    if (!variant.empty())
    {
        fn_out += "_" + variant;
    }
    if (!component.empty())
    {
        fn_out += "_" + component;
    }
    if (!basis.empty())
    {
        fn_out += "_" + basis;
    }

    if (out_type == 1)
    {
        fn_out += ".txt";
    }
    else if (out_type == 2)
    {
        fn_out += ".dat";
    }
    else if (out_type == 3)
    {
        fn_out += ".cube";
    }
    else
    {
        ModuleBase::WARNING_QUIT("ModuleIO::filename_output", "out_type must be 1 (.txt), 2 (.dat) or 3 (.cube)");
    }

    return fn_out;
}

}
