/** @file lr_xc.cpp
 * @brief Normalize the names of XC functionals for LR response.
 */
#include "lr_util.h"
#include <algorithm>
#include <cctype>

namespace LR_Util
{
std::string canonical_xc_name(const std::string &name)
{
    std::string canonical = name;
    std::transform(
        canonical.begin(), canonical.end(), canonical.begin(),
        [](unsigned char character) { return static_cast<char>(std::tolower(character)); });
    if (canonical == "pz" || canonical == "slapznogxnogc")
    {
        return "lda";
    }
    if (canonical == "slapwpbxpbc")
    {
        return "pbe";
    }
    if (canonical == "nox+noc")
    {
        return "none";
    }
    return canonical;
}
} // namespace LR_Util
