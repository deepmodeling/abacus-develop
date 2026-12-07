#ifndef DFPT_CONVERGENCE_H
#define DFPT_CONVERGENCE_H

#include <cmath>
#include <limits>

namespace ModuleDFPT
{

/// Shared convergence metric for the DFPT response self-consistent cycle.
///
/// response_relative_residual computes the relative fixed-point defect
/// ||output - input|| / ||output|| from squared norms. Three kinds of
/// input are distinguished:
/// - invalid data (non-finite or negative norms) yields infinity, so the
///   guards reject it as non-finite input rather than silent success;
/// - a zero output from a nonzero input is legitimate finite data (for
///   example F(x) = 1 - 2x reaches a zero output while its mixed map
///   still contracts); the defect equals ||input|| in that step, so the
///   normalized residual is 1 and the loop continues iterating;
/// - (0, 0) yields 0: an exact zero iterate is converged.
/// All inner linear solves and outer response gates use this function
/// so a zero or NaN residual can never be mistaken for convergence.

/// Relative fixed-point defect; invalid norms never mean success, and a
/// zero output with a nonzero input is a finite unconverged iterate.
inline double response_relative_residual(double defect_squared, double output_squared)
{
    if (!std::isfinite(defect_squared) || !std::isfinite(output_squared) || defect_squared < 0.0 ||
        output_squared < 0.0)
    {
        return std::numeric_limits<double>::infinity();
    }
    if (output_squared == 0.0)
    {
        if (defect_squared == 0.0)
        {
            return 0.0;
        }
        // ||output - input|| == ||input|| when the output vanishes; report
        // the input-normalized value so a finite iterate keeps iterating.
        return 1.0;
    }
    return std::sqrt(defect_squared / output_squared);
}
} // namespace ModuleDFPT
#endif
