#include "source_base/module_math/module_ylm/ylm.h"
#include "source_base/module_math/module_ylm/ylm_angular.h"
#include "source_base/module_math/module_ylm/ylm_derivative.h"
#include "source_base/module_math/module_ylm/ylm_recurrence.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ModuleBase
{
static_assert(harmonics::low_lmax == 6, "Update the explicit degree dispatch when regenerating the low shells.");

namespace
{
void check_degree(int lmax)
{
    if (lmax < 0)
    {
        WARNING_QUIT("Ylm", "Expected a nonnegative degree.");
    }
}

template <int Order, bool Angular>
void wide_derivatives(
    int limit,
    const double *q,
    double *v,
    double *g,
    double *h)
{
    harmonics::scaled_shells<Order, Angular, false>(
        limit, q,
        [=](int lm, const harmonics::Scaled *f)
        {
            v[lm] = harmonics::value(f[0]);
            for (int i = 0; i < 3; ++i)
            {
                g[3 * lm + i] = harmonics::value(f[i + 1]);
            }
            if (Order == 2)
            {
                for (int i = 0; i < 6; ++i)
                {
                    h[6 * lm + i] = harmonics::value(f[i + 4]);
                }
            }
        });
}

void resize_hessian(std::size_t count, std::vector<std::vector<double>> &hess)
{
    hess.reserve(count);
    while (hess.size() < count)
    {
        hess.emplace_back(6);
    }
    hess.resize(count);
    for (std::vector<double> &row : hess)
    {
        row.resize(6);
    }
}

// Keep the independent-exponent workspace out of the low-degree Hessian routine.
void wide_hessian(int lmax, const double *q, std::vector<std::vector<double>> &hess)
{
    return harmonics::scaled_shells<2, false, true>(
        lmax, q,
        [&hess](int lm, const harmonics::Scaled *f)
        {
            for (int i = 0; i < 6; ++i)
            {
                hess[lm][i] = harmonics::value(f[4 + i]);
            }
        });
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
    const double point[3] = {x, y, z};
    if (!harmonics::regular_point(lmax, x, y, z) && harmonics::wide_range<Angular>(lmax, point))
    {
        const harmonics::Scaled p[3] = {harmonics::scaled(x), harmonics::scaled(y), harmonics::scaled(z)};
        const harmonics::Scaled r2 = Angular ? harmonics::scaled(1) : harmonics::squared_norm(p);
        const harmonics::Factors<double> *table = harmonics::host_factors<double>(lmax);
        return harmonics::scaled_values(lmax, p, r2, table, 1, values.data());
    }
    if (lmax <= harmonics::low_lmax)
    {
        return harmonics::low_values<double, Angular, -1>(lmax, x, y, z, 1, values.data());
    }
    constexpr int low = harmonics::low_lmax;
    harmonics::low_values<double, Angular, low>(low, x, y, z, 1, values.data());
    harmonics::extend<double, Angular>(low + 1, lmax, x, y, z, harmonics::host_factors<double>(lmax), values.data());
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

void Ylm::invalid_gradient()
{
    WARNING_QUIT("Ylm::grad_rl_sph_harm", "Expected a nonnegative degree and value and gradient outputs.");
}

void Ylm::grad_solid(
    int lmax,
    double x,
    double y,
    double z,
    double *values,
    double *grad)
{
    const double q[3] = {x, y, z};
    if (!harmonics::regular_point(lmax, x, y, z) && harmonics::wide_range<false>(lmax, q))
    {
        return wide_derivatives<1, false>(lmax, q, values, grad, nullptr);
    }
    if (lmax == 2)
    {
        const double *unit = nullptr;
        harmonics::low_values<double, false, 2>(2, x, y, z, 1, values);
        harmonics::grad_0<3, false>(values, unit, 1.0, 3, 1, grad);
        harmonics::grad_1<3, false>(values, unit, 1.0, 3, 1, grad);
        harmonics::grad_2<3, false>(values, unit, 1.0, 3, 1, grad);
        return;
    }
    harmonics::all_derivatives<double, 1, false>(lmax, q, 1.0, values, grad, nullptr);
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
        WARNING_QUIT("Ylm::solid_harmonics", "Missing value, gradient or Hessian output.");
    }
    const double q[3] = {x, y, z};
    if (lmax > 1 && !harmonics::regular_point(lmax, x, y, z) && harmonics::wide_range<false>(lmax, q))
    {
        return wide_derivatives<2, false>(lmax, q, values, grad, hess);
    }
    harmonics::all_derivatives<double, 2, false>(lmax, q, 1.0, values, grad, hess);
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
    if (hess.size() != count ||
        std::any_of(hess.begin(), hess.end(), [](const std::vector<double> &row) { return row.size() != 6; }))
    {
        resize_hessian(count, hess);
    }
    const double q[3] = {x, y, z};
    if (lmax < 2)
    {
        for (std::vector<double> &row : hess)
        {
            std::fill_n(row.data(), 6, 0.0);
        }
        return;
    }
    const int degree = lmax - 2;
    if (lmax > 3 && !harmonics::regular_point(lmax, x, y, z) && harmonics::wide_range<false>(degree, q))
    {
        return wide_hessian(lmax, q, hess);
    }
    if (lmax <= harmonics::low_lmax)
    {
        double v[harmonics::hess_count];
        harmonics::low_values<double, false, -1>(degree, x, y, z, 1, v);
        harmonics::low_hess(lmax, v, hess);
        return;
    }
    std::vector<double> v((dim - 2) * (dim - 2));
    harmonics::shells<double, false>(degree, q, v.data());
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
        WARNING_QUIT("Ylm", "Missing angular harmonic output.");
    }
    if (x == 0.0 && y == 0.0 && z == 0.0)
    {
        throw std::domain_error("Angular derivatives require a nonzero vector");
    }
    if (lmax == 0)
    {
        values[0] = harmonics::y00;
        std::fill_n(grad, 3, 0.0);
        if (Order == 2)
        {
            std::fill_n(hess, 6, 0.0);
        }
        return;
    }
    const double q[3] = {x, y, z};
    if (!harmonics::regular_point(lmax, x, y, z) && harmonics::wide_range<true>(lmax, q))
    {
        return wide_derivatives<Order, true>(lmax, q, values, grad, hess);
    }
    // The range check above bounds both the squared norm and the reciprocal radius.
    const double r = std::sqrt(x * x + y * y + z * z);
    const double inv = 1.0 / r;
    const double u[3] = {x * inv, y * inv, z * inv};
    harmonics::all_derivatives<double, Order, true>(lmax, u, r, values, grad, hess);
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
