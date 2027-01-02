#ifndef MODULE_BASE_YLM_H
#define MODULE_BASE_YLM_H

#include "source_base/constants.h"
#include "source_base/module_math/module_ylm/generated/ylm_limits.h"
#include "source_base/module_math/module_ylm/generated/ylm_values.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace ModuleBase
{
/**
 * @brief Real spherical harmonics in order m = 0, +1, -1, ..., +l, -l.
 * lmax is inclusive. Flat outputs have (lmax+1)^2 rows with 1, 3 or 6 columns.
 * Derivatives are Cartesian, in x,y,z and xx,xy,xz,yy,yz,zz order.
 */
class Ylm
{
  public:
    //! Evaluate Y on a unit direction.
    static void sph_harm(
        int lmax,
        double x,
        double y,
        double z,
        std::vector<double> &values)
    {
        point_values<true>(lmax, x, y, z, values);
    }

    //! Evaluate R = r^l Y on Cartesian coordinates, including the origin.
    static void rl_sph_harm(
        int lmax,
        double x,
        double y,
        double z,
        std::vector<double> &values)
    {
        point_values<false>(lmax, x, y, z, values);
    }

    //! Evaluate R and its gradient.
    static void grad_rl_sph_harm(
        int lmax,
        double x,
        double y,
        double z,
        double *values,
        double *grad)
    {
        if (lmax < 0 || !values || !grad)
        {
            invalid_gradient();
        }
        if (lmax == 0)
        {
            values[0] = SQRT_INVERSE_FOUR_PI;
            grad[0] = 0.0;
            grad[1] = 0.0;
            grad[2] = 0.0;
            return;
        }
        if (lmax == 1)
        {
            harmonics::low_values<double, false, 1>(1, x, y, z, 1, values);
            std::fill_n(grad, 12, 0.0);
            grad[5] = harmonics::y10_norm;
            grad[6] = -harmonics::y10_norm;
            grad[10] = -harmonics::y10_norm;
            return;
        }
        grad_solid(lmax, x, y, z, values, grad);
    }

    /**
     * @brief Evaluate all regular solid harmonics and both Cartesian derivatives in one pass.
     * The caller supplies (lmax+1)^2 contiguous rows with 1, 3 and 6 entries respectively.
     * The Hessian columns are xx, xy, xz, yy, yz, zz.
     */
    static void solid_harmonics(
        int lmax,
        double x,
        double y,
        double z,
        double *values,
        double *grad,
        double *hess);

    //! Evaluate the Hessian of R, resizing each output row to six entries.
    static void hes_rl_sph_harm(
        int lmax,
        double x,
        double y,
        double z,
        std::vector<std::vector<double>> &hess);

    //! Evaluate Y and its gradient at a nonzero Cartesian vector.
    static void grad_sph_harm(
        int lmax,
        double x,
        double y,
        double z,
        double *values,
        double *grad);

    //! Evaluate Y and both derivatives at a nonzero Cartesian vector.
    static void hes_sph_harm(
        int lmax,
        double x,
        double y,
        double z,
        double *values,
        double *grad,
        double *hess);

  private:
    //! Through degree six these bounds keep even products of the smallest factors in range.
    template <bool Angular>
    static bool low_range(double x, double y, double z)
    {
        constexpr double max_sum = 1.e8;
        constexpr double min_product = 1.e-11;
        return (Angular || std::fabs(x) + std::fabs(y) + std::fabs(z) < max_sum) && std::fabs(x * y * z) > min_product;
    }

    //! Avoid resizing and general recurrence setup for preallocated low shells.
    template <bool Angular>
    static void point_values(
        int lmax,
        double x,
        double y,
        double z,
        std::vector<double> &values)
    {
        if (lmax == 0 && values.size() == 1)
        {
            values[0] = SQRT_INVERSE_FOUR_PI;
            return;
        }
        if (lmax == 1 && values.size() == 4)
        {
            return harmonics::low_values<double, Angular, 1>(1, x, y, z, 1, values.data());
        }
        const std::size_t dim = static_cast<unsigned>(lmax) + 1;
        if (lmax >= 2 && lmax <= harmonics::low_lmax && values.size() == dim * dim && low_range<Angular>(x, y, z))
        {
            return harmonics::low_values<double, Angular, -1>(lmax, x, y, z, 1, values.data());
        }
        harmonic_values<Angular>(lmax, x, y, z, values);
    }

    //! Resize the output when necessary and dispatch the requested shells.
    template <bool Angular>
    static void harmonic_values(
        int lmax,
        double x,
        double y,
        double z,
        std::vector<double> &values);
    [[noreturn]] static void invalid_gradient();
    //! Evaluate the nonconstant shells together with R00.
    static void grad_solid(
        int lmax,
        double x,
        double y,
        double z,
        double *values,
        double *grad);
};

} // namespace ModuleBase

#endif
