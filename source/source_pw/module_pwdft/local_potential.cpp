#include "local_potential.h"

#include "source_base/constants.h"
#include "source_base/libm/libm.h"
#include "source_base/math_integral.h"
#include "source_base/truncated_func.h"

#include <cassert>
#include <cmath>
#include <vector>

namespace pw
{
void vloc_coulomb(
    double charge,
    const ReciprocalShells &shells,
    double volume,
    double *result)
{
    int first = 0;
    if (shells.starts_at_zero)
    {
        result[0] = 0.0;
        first = 1;
    }
    const double normalization = ModuleBase::FOUR_PI / volume;
    const double factor = -charge * ModuleBase::e2 * normalization;
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int ig = first; ig < shells.count; ++ig)
    {
        const double g2 = shells.g2[ig] * shells.g2_scale;
        result[ig] = factor / g2;
    }
}

void vloc_of_g(
    int msh,
    const double *rab,
    const double *r,
    const double *vloc_at,
    double charge,
    const ReciprocalShells &shells,
    double volume,
    double *result)
{
    assert(msh > 0);
    const double ze2 = charge * ModuleBase::e2;
    const double normalization = ModuleBase::FOUR_PI / volume;
    int first = 0;
    if (shells.starts_at_zero)
    {
        // Finite G=0 part after subtracting the Coulomb tail.
        std::vector<double> integrand(msh);
        for (int ir = 0; ir < msh; ++ir)
        {
            integrand[ir] = r[ir] * (r[ir] * vloc_at[ir] + ze2);
        }
        ModuleBase::Integral::Simpson_Integral(msh, integrand.data(), rab, result[0]);
        first = 1;
    }

    // Remove the erf-screened tail on the radial mesh and restore its analytic transform below.
    std::vector<double> short_range(msh);
    for (int ir = 0; ir < msh; ++ir)
    {
        short_range[ir] = r[ir] * vloc_at[ir] + ze2 * std::erf(r[ir]);
    }
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        std::vector<double> integrand(msh);
#ifdef _OPENMP
#pragma omp for
#endif
        for (int ig = first; ig < shells.count; ++ig)
        {
            const double g2 = shells.g2[ig] * shells.g2_scale;
            const double g = std::sqrt(g2);
            for (int ir = 0; ir < msh; ++ir)
            {
                const double gr = g * r[ir];
                integrand[ir] = short_range[ir] * ModuleBase::libm::sin(gr) / g;
            }
            ModuleBase::Integral::Simpson_Integral(msh, integrand.data(), rab, result[ig]);
            const double exponent = -g2 * 0.25;
            result[ig] -= ze2 * ModuleBase::truncated_exp(exponent) / g2;
        }
#ifdef _OPENMP
#pragma omp for
#endif
        for (int ig = 0; ig < shells.count; ++ig)
        {
            result[ig] *= normalization;
        }
    }
}
} // namespace pw
