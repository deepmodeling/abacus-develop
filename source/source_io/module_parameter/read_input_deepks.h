#ifndef READ_INPUT_DEEPKS_H
#define READ_INPUT_DEEPKS_H

#include "source_hamilt/module_xc/general_exx_info.h"

#include <algorithm>
#include <cctype>
#include <string>

namespace ModuleIO
{
namespace deepks
{
// Normalize a functional name to lowercase for comparison.
inline std::string functional_name(std::string name)
{
    std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) { return std::tolower(c); });
    return name;
}
// Whether the named functional uses exact exchange (hybrid functional).
inline bool hybrid_functional(const std::string& name)
{
    return xc_uses_exact_exchange(name) || name.find("hyb_") != std::string::npos;
}
} // namespace deepks
} // namespace ModuleIO

#endif // READ_INPUT_DEEPKS_H
