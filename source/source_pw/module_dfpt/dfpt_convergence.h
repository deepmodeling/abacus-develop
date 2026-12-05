#ifndef DFPT_CONVERGENCE_H
#define DFPT_CONVERGENCE_H

#include <cmath>
#include <limits>

namespace ModuleDFPT
{

/// Shared convergence metric for the DFPT response self-consistent cycle.
///
/// response_relative_residual computes the relative fixed-point defect
/// ||output - input|| / ||output|| from squared norms, treating absent
/// (zero) or invalid (non-finite / negative) norms as failure rather
/// than success. All inner linear solves and outer response gates use
/// this function so a zero or NaN residual can never be mistaken for
/// convergence.

/// Relative fixed-point defect; absent or invalid norms never mean success.
inline double response_relative_residual(double defect_squared, double output_squared)
{
    if (!std::isfinite(defect_squared) || !std::isfinite(output_squared) || defect_squared < 0.0 ||
        output_squared < 0.0)
    {
        return std::numeric_limits<double>::infinity();
    }
    if (output_squared == 0.0)
    {
        return defect_squared == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
    }
    return std::sqrt(defect_squared / output_squared);
}
} // namespace ModuleDFPT
#endif
