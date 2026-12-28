#ifndef MODULE_IO_DMK_HEADER_H
#define MODULE_IO_DMK_HEADER_H

#include <fstream>
#include <string>

namespace ModuleIO
{
namespace detail
{
constexpr char dmk_convention[] = "# matrix element (i,j) = sum_n w_n * c_n,i * conj(c_n,j)";
enum class DmkConvention { Missing, Current, Invalid };

/// @brief Read the next data line, recording the coefficient order for this frame.
/// @details Empty lines and lines whose first non-blank character is '#' are
///          skipped, so a reader does not depend on the exact blank-line layout
///          of the writer.
/// @return false when the end of the file is reached.
inline bool read_data_line(std::ifstream& ifs, std::string& line, DmkConvention& convention)
{
    while (std::getline(ifs, line))
    {
        const std::size_t first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos)
        {
            continue;
        }
        if (line[first] == '#')
        {
            if (line.find("# matrix element", first) == first)
            {
                const std::size_t last = line.find_last_not_of(" \t\r");
                const bool matches = line.compare(first, last - first + 1, dmk_convention) == 0;
                convention = matches && convention != DmkConvention::Invalid
                                 ? DmkConvention::Current
                                 : DmkConvention::Invalid;
            }
            continue;
        }
        return true;
    }
    return false;
}

} // namespace detail
} // namespace ModuleIO

#endif
