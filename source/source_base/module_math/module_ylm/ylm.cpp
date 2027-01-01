#include "source_base/module_math/module_ylm/ylm.h"
#include "source_base/module_math/module_ylm/ylm_angular.h"
#include "source_base/module_math/module_ylm/ylm_derivative.h"
#include "source_base/module_math/module_ylm/ylm_recurrence.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

namespace ModuleBase
{
static_assert(harmonics::low_lmax == 6, "Update the explicit degree dispatch when regenerating the low shells.");

namespace
{
[[noreturn]] void invalid_input(const char *message)
{
    std::fputs(message, stderr);
    std::abort();
}
void check_degree(int lmax)
{
    if (lmax < 0)
    {
        invalid_input("Ylm requires a nonnegative degree.\n");
    }
}

} // namespace

template <bool Angular>
void Ylm::harmonic_values(
    int lmax,
    double x,
    double y,
    double z,
    std::vector<double> &values)
{
    check_degree(lmax);
    const std::size_t dim = static_cast<unsigned>(lmax) + 1;
    const std::size_t count = dim * dim;
    if (values.size() != count)
    {
        values.resize(count);
    }
    if (lmax == 0)
    {
        values[0] = harmonics::y00;
        return;
    }
    if (lmax == 1)
    {
        return harmonics::low_values<double, Angular, 1>(lmax, x, y, z, 1, values.data());
    }
    switch (lmax)
    {
    case 2:
        return harmonics::low_values<double, Angular, 2>(lmax, x, y, z, 1, values.data());
    case 3:
        return harmonics::low_values<double, Angular, 3>(lmax, x, y, z, 1, values.data());
    case 4:
        return harmonics::low_values<double, Angular, 4>(lmax, x, y, z, 1, values.data());
    case 5:
        return harmonics::low_values<double, Angular, 5>(lmax, x, y, z, 1, values.data());
    case harmonics::low_lmax:
        return harmonics::low_values<double, Angular, harmonics::low_lmax>(lmax, x, y, z, 1, values.data());
    default:
        const double q[3] = {x, y, z};
        harmonics::shells<double, Angular>(lmax, q, values.data());
    }
}

template void Ylm::harmonic_values<true>(
    int,
    double,
    double,
    double,
    std::vector<double> &);
template void Ylm::harmonic_values<false>(
    int,
    double,
    double,
    double,
    std::vector<double> &);

void Ylm::invalid_gradient() { invalid_input("Ylm requires a nonnegative degree and value and gradient outputs.\n"); }

void Ylm::grad_solid(
    int lmax,
    double x,
    double y,
    double z,
    double *values,
    double *grad)
{
    if (lmax <= 2)
    {
        const double *unit = nullptr;
        if (lmax == 1)
        {
            harmonics::low_values<double, false, 1>(1, x, y, z, 1, values);
        }
        else
        {
            harmonics::low_values<double, false, 2>(2, x, y, z, 1, values);
        }
        harmonics::grad_0<3, false>(values, unit, 1.0, 3, 1, grad);
        harmonics::grad_1<3, false>(values, unit, 1.0, 3, 1, grad);
        if (lmax == 2)
        {
            harmonics::grad_2<3, false>(values, unit, 1.0, 3, 1, grad);
        }
        return;
    }
    const double q[3] = {x, y, z};
    harmonics::all<double, 1, false>(lmax, q, 1.0, values, grad, nullptr);
}

void Ylm::solid_harmonics(
    int lmax,
    double x,
    double y,
    double z,
    double *values,
    double *grad,
    double *hess)
{
    check_degree(lmax);
    if (!values || !grad || !hess)
    {
        invalid_input("Ylm::solid_harmonics requires value, gradient and Hessian outputs.\n");
    }
    const double q[3] = {x, y, z};
    harmonics::all<double, 2, false>(lmax, q, 1.0, values, grad, hess);
}

void Ylm::hes_rl_sph_harm(
    int lmax,
    double x,
    double y,
    double z,
    std::vector<std::vector<double>> &hess)
{
    check_degree(lmax);
    const std::size_t dim = static_cast<std::size_t>(lmax) + 1;
    const std::size_t count = dim * dim;
    if (hess.size() != count)
    {
        hess.reserve(count);
        while (hess.size() < count)
        {
            hess.emplace_back(6);
        }
        hess.resize(count);
    }
    // Most callers reuse all rows. Scan them without entering the allocation path.
    std::vector<std::vector<double>>::iterator row = hess.begin();
    while (
        (row = std::find_if(row, hess.end(), [](const std::vector<double> &r) { return r.size() != 6; })) != hess.end())
    {
        row->resize(6);
        ++row;
    }
    if (lmax <= harmonics::low_lmax)
    {
        double v[harmonics::hess_count];
        if (lmax >= 2)
        {
            harmonics::low_values<double, false, -1>(lmax - 2, x, y, z, 1, v);
        }
        harmonics::low_hess(lmax, v, hess);
        return;
    }
    const double q[3] = {x, y, z};
    std::vector<double> v((dim - 2) * (dim - 2));
    harmonics::shells<double, false>(lmax - 2, q, v.data());
    harmonics::hessians(lmax, v.data(), hess);
}

namespace
{
template <int Order>
void angular_derivatives(
    int lmax,
    double x,
    double y,
    double z,
    double *values,
    double *grad,
    double *hess)
{
    check_degree(lmax);
    if (!values || !grad || (Order == 2 && !hess))
    {
        invalid_input("Missing angular harmonic output.\n");
    }
    if (x == 0.0 && y == 0.0 && z == 0.0)
    {
        throw std::domain_error("Angular derivatives require a nonzero vector");
    }
    const double q[3] = {x, y, z};
    double u[3] = {};
    int exponent = 0;
    const double r = harmonics::direction(q, u, &exponent);
    harmonics::all<double, Order, true>(lmax, u, r, values, grad, hess);
    if (exponent != 0)
    {
        harmonics::rescale_derivatives<double, Order>(exponent, (lmax + 1) * (lmax + 1), grad, hess);
    }
}
} // namespace

void Ylm::grad_sph_harm(
    int lmax,
    double x,
    double y,
    double z,
    double *values,
    double *grad)
{
    angular_derivatives<1>(lmax, x, y, z, values, grad, nullptr);
}

void Ylm::hes_sph_harm(
    int lmax,
    double x,
    double y,
    double z,
    double *values,
    double *grad,
    double *hess)
{
    angular_derivatives<2>(lmax, x, y, z, values, grad, hess);
}
} // namespace ModuleBase
