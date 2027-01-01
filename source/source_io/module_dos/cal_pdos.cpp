#include "cal_pdos.h"
#include "source_base/constants.h"
#include <cmath>
#include <stdexcept>

void ModuleIO::cal_pdos_gaussian(std::vector<double>& gaussian, double eigenvalue_ev,
                                 double emin, double de, double sigma, double kweight)
{
    if (!std::isfinite(sigma) || sigma <= 0.0)
    {
        throw std::invalid_argument("PDOS requires finite positive dos_sigma");
    }
    const double normalization = std::sqrt(ModuleBase::TWO_PI) * sigma;
    for (std::size_t ie = 0; ie < gaussian.size(); ++ie)
    {
        const double delta = emin + ie * de - eigenvalue_ev;
        gaussian[ie] = kweight * std::exp(-0.5 * delta * delta / sigma / sigma) / normalization;
    }
}
