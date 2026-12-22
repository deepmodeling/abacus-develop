#include "read_wfc_nao_kvec.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace ModuleIO
{
bool check_kpoint(
    const ModuleBase::Vector3<double> &file,
    const ModuleBase::Vector3<double> &expected,
    const std::string &filename,
    const int ordinal,
    const bool binary,
    const bool strict,
    KPointScale &scale,
    std::ostream &errors)
{
    const double file_norm = file.norm();
    const double expected_norm = expected.norm();
    const bool gamma = expected_norm <= 1e-6;
    const double rtol = binary ? 1e-8 : 2e-7;
    const double alignment = file * expected;
    KPointScale candidate = scale;
    double residual = file_norm;
    double tolerance = 1e-12;
    if (!gamma)
    {
        if (!candidate.fitted)
        {
            candidate.value = alignment / expected.norm2();
            candidate.fitted = true;
        }
        const ModuleBase::Vector3<double> scaled = candidate.value * expected;
        const ModuleBase::Vector3<double> difference = file - scaled;
        residual = difference.norm();
        const double scaled_norm = scaled.norm();
        tolerance += rtol * std::max(file_norm, scaled_norm);
    }

    const bool finite = std::isfinite(file_norm) && std::isfinite(expected_norm) && std::isfinite(alignment) &&
                        std::isfinite(candidate.value) && std::isfinite(residual) && std::isfinite(tolerance);
    if (!finite || (!gamma && (candidate.value <= 0.0 || alignment <= 0.0)) || residual > tolerance)
    {
        std::ostringstream message;
        message << std::setprecision(17) << "Cartesian k-vector mismatch in " << filename << " at k-point " << ordinal
                << ": k_file=" << file << ", k_expected=" << expected << ", s=";
        if (candidate.fitted)
        {
            message << candidate.value;
            if (!(candidate.value > 0.0) || !std::isfinite(candidate.value))
            {
                message << " (invalid, must be positive and finite)";
            }
        }
        else
        {
            message << "unset";
        }
        message << ", residual=" << residual << ", tolerance=" << tolerance << ". Check symmetry, KPT order and lat0.";
        const std::string diagnostic = message.str();
        if (strict || !finite)
        {
            errors << diagnostic << '\n';
            return false;
        }
        ModuleBase::WARNING("read_wfc_nao", diagnostic);
        std::cout << diagnostic << std::endl;
    }
    // A finite but invalid anchor accepted as a guess must never be refitted.
    scale = candidate;
    return true;
}
} // namespace ModuleIO
