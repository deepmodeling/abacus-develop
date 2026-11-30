#ifndef MODULE_PROJ_ONSITE_PROJ_CHANNELS_H
#define MODULE_PROJ_ONSITE_PROJ_CHANNELS_H

#include "source_base/tool_quit.h"
#include <algorithm>
#include <string>
#include <vector>

namespace projectors
{
// Each shell contributes its first zeta and occupies magnetic rows [l*l, (l+1)*(l+1)).
inline int onsite_shell_count(const std::vector<int> &nzeta, int target_l, const std::string &orbital_file)
{
    const auto first_missing = std::find_if(nzeta.begin(), nzeta.end(), [](int n) { return n <= 0; });
    if (std::any_of(first_missing, nzeta.end(), [](int n) { return n != 0; }))
    {
        ModuleBase::WARNING_QUIT("OnsiteProjector", "Onsite projectors require contiguous populated shells starting at "
                                                    "l=0 in " + orbital_file);
    }
    const int populated = static_cast<int>(first_missing - nzeta.begin());
    if (populated == 0)
    {
        ModuleBase::WARNING_QUIT("OnsiteProjector", "No populated onsite projector shell in " + orbital_file);
    }
    if (target_l < -1 || target_l >= populated)
    {
        const std::string message = "No onsite projector for orbital_corr=" + std::to_string(target_l)
                                    + " in " + orbital_file;
        ModuleBase::WARNING_QUIT("OnsiteProjector", message);
    }

    // Preserve the shells used for local moments, including s for a minimal basis.
    // Extend that set only when DFT+U explicitly selects the highest populated shell.
    const int lmax = static_cast<int>(nzeta.size()) - 1;
    const int moment_shells = std::max(1, lmax);
    const int available_moment_shells = std::min(moment_shells, populated);
    return std::max(available_moment_shells, target_l + 1);
}
} // namespace projectors

#endif // MODULE_PROJ_ONSITE_PROJ_CHANNELS_H
