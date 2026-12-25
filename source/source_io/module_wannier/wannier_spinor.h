#ifndef MODULEIO_WANNIER_SPINOR_H
#define MODULEIO_WANNIER_SPINOR_H

#include "source_base/vector3.h"

#include <cmath>
#include <complex>

namespace ModuleIO
{

/// Build one normalized eigenstate of sigma dot q for an NNKP spinor projector.
/// Only the direction of q matters, since NNKP stores rounded components.
inline bool make_wannier_spinor(const ModuleBase::Vector3<double>& q,
                                 const int spin,
                                 std::complex<double>& up,
                                 std::complex<double>& down)
{
    if ((spin != 1 && spin != -1) || !std::isfinite(q.x) || !std::isfinite(q.y) || !std::isfinite(q.z))
    {
        return false;
    }

    if (q.x == 0.0 && q.y == 0.0)
    {
        if (q.z == 0.0)
        {
            return false;
        }
        // Preserve the real, positive coefficient used for either pole.
        const bool spin_up = (q.z > 0.0) == (spin == 1);
        up = spin_up ? 1.0 : 0.0;
        down = spin_up ? 0.0 : 1.0;
        return true;
    }

    // Scale first so hypot cannot overflow. atan2 avoids division by
    // 1 +/- q.z at a rounded pole and retains the azimuth of a tiny tilt.
    const double scale = std::fmax(std::fmax(std::abs(q.x), std::abs(q.y)), std::abs(q.z));
    const double rho = std::hypot(q.x / scale, q.y / scale);
    const double half_theta = 0.5 * std::atan2(rho, q.z / scale);
    const double c = std::cos(half_theta);
    const double s = std::sin(half_theta);
    const std::complex<double> phase = std::polar(1.0, std::atan2(q.y, q.x));
    up = spin == 1 ? c : -s;
    down = phase * (spin == 1 ? s : c);
    return true;
}

} // namespace ModuleIO

#endif
