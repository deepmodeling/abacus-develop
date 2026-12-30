#include "dos_energy_grid.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace ModuleIO
{
int checked_dos_count(std::size_t rows, std::size_t columns)
{
    if (rows == 0 || columns == 0)
    {
        throw std::invalid_argument("DOS array dimensions must be positive.");
    }
    const std::size_t int_limit = std::numeric_limits<int>::max();
    const std::size_t limit = std::min(int_limit, std::vector<double>().max_size());
    if (rows > limit / columns)
    {
        throw std::overflow_error(
            "DOS array or reduction count is too large; reduce the energy mesh or orbital basis.");
    }
    const std::size_t count = rows * columns;
    return static_cast<int>(count);
}

DosEnergyGrid make_dos_energy_grid(double emin, double emax, double step)
{
    if (!std::isfinite(emin) || !std::isfinite(emax) || !std::isfinite(step))
    {
        throw std::invalid_argument("DOS energy bounds and interval must be finite.");
    }
    if (step <= 0.0) { throw std::invalid_argument("de <= 0"); }
    if (emax < emin) { throw std::invalid_argument("emax_ev < emin_ev"); }
    const double intervals = (emax - emin) / step;
    const double int_limit = std::numeric_limits<int>::max();
    // Check the quotient before floor/cast, including the final +1 node.
    if (!std::isfinite(intervals) || intervals >= int_limit)
    {
        throw std::overflow_error("DOS energy grid has too many points.");
    }
    const int npoints = static_cast<int>(std::floor(intervals)) + 1;
    const int count = checked_dos_count(1, npoints);
    const double last = emin + (count - 1) * step;
    const double bin_end = last + step;
    if (!std::isfinite(last) || !std::isfinite(bin_end) || !(emin + step > emin) || !(bin_end > last))
    {
        throw std::overflow_error("DOS grid nodes or histogram boundaries are not representable.");
    }
    const DosEnergyGrid grid = {emin, emax, step, count};
    return grid;
}
}
