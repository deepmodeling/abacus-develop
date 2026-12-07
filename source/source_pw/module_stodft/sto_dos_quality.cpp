#include "sto_dos_quality.h"
#include <limits>
#include <cmath>

namespace ModuleIO
{
DosWindow dos_energy_window(const double spectral_min, const double spectral_max,
                            const bool fixed_min, const bool fixed_max,
                            const double requested_min, const double requested_max,
                            const double scale, const double sigma)
{
    DosWindow window{fixed_min ? requested_min : spectral_min,
                     fixed_max ? requested_max : spectral_max};
    if (!fixed_min && !fixed_max)
    {
        const double padding = 0.5 * (spectral_max - spectral_min) * scale + 3.0 * sigma;
        window.emin -= padding;
        window.emax += padding;
    }
    return window;
}

bool dos_method2_dimensions_supported(const int order, const int basis, const int bands)
{
    const int limit = std::numeric_limits<int>::max();
    if (order < 1 || basis < 0 || bands < 0 || order > limit / order) { return false; }
    if (bands == 0 || basis == 0) { return true; }
    // Avoid overflowing even the check itself, before any multiplication.
    if (basis > limit / bands) { return false; }
    const int vector_size = basis * bands;
    return vector_size <= limit / 2 && vector_size <= limit / order;
}
bool dos_grid_too_coarse(const double step, const double sigma)
{
    return step > 3.0 * sigma;
}

bool dos_has_visible_negative_values(const double minimum)
{
    return std::isfinite(minimum) && minimum < -1.0e-6;
}

}
