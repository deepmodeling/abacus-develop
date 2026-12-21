#ifndef MODULE_PROJ_ONSITE_PROJ_CHANNELS_H
#define MODULE_PROJ_ONSITE_PROJ_CHANNELS_H

#include <algorithm>
#include <vector>

namespace projectors
{
// Each populated shell supplies its first zeta. The l*l offset used by PW
// DFT+U requires a contiguous prefix, even when only the last shell has U.
// Return zero if the requested layout cannot be represented.
inline int onsite_shell_count(const std::vector<int> &radial_counts, int correlated_l)
{
    const int declared = static_cast<int>(radial_counts.size());
    if (correlated_l < -1 || correlated_l >= declared)
    {
        return 0;
    }
    int populated = declared;
    while (populated > 0 && radial_counts[populated - 1] == 0)
    {
        --populated;
    }
    if (correlated_l >= populated)
    {
        return 0;
    }
    for (int l = 0; l < populated; ++l)
    {
        if (radial_counts[l] <= 0)
        {
            return 0;
        }
    }

    // Keep the existing moment projection (omit the polarization shell),
    // retaining at least s for a minimal basis. Extend only for an explicit U.
    const int lmax = declared - 1;
    const int moment_count = std::max(1, lmax);
    const int available = std::min(moment_count, populated);
    const int required = correlated_l + 1;
    return std::max(available, required);
}
} // namespace projectors

#endif // MODULE_PROJ_ONSITE_PROJ_CHANNELS_H
