#include "source_base/module_math/module_ylm/ylm.h"
#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_derivative.h"
#include "source_base/module_math/module_ylm/ylm_recurrence.h"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <vector>

namespace
{
namespace sh = ModuleBase::harmonics;
constexpr double point[3] = {0.5, -0.75, 0.25};
constexpr int limit = 19;
constexpr int count = (limit + 1) * (limit + 1);

using ModuleBase::Ylm;
constexpr int row[6] = {0, 0, 0, 1, 1, 2};
constexpr int col[6] = {0, 1, 2, 1, 2, 2};

TEST(SolidHarmonics, LoweringOperators)
{
    double v[count] = {};
    double g[3 * count] = {};
    ModuleBase::Ylm::grad_rl_sph_harm(limit, point[0], point[1], point[2], v, g);
    const sh::Lower<double> *table = sh::lowering<double>(limit);
    for (int l = 1; l <= limit; ++l)
    {
        for (int i = 0; i <= 2 * l; ++i)
        {
            for (int d = 0; d < 3; ++d)
            {
                EXPECT_NEAR(sh::lower(l, i, d, table, v + (l - 1) * (l - 1)), g[3 * (l * l + i) + d], 1e-13);
            }
        }
    }
}

TEST(SolidHarmonics, LoweringCommutativity)
{
    const sh::Lower<double> *table = sh::lowering<double>(limit);
    double v[count] = {};
    sh::shells<double, false>(limit, point, v);
    for (int l = 2; l <= limit; ++l)
    {
        for (int i = 0; i <= 2 * l; ++i)
        {
            for (int a = 0; a < 3; ++a)
            {
                for (int b = a + 1; b < 3; ++b)
                {
                    EXPECT_NEAR(
                        sh::second(l, i, a, b, table, v + (l - 2) * (l - 2)),
                        sh::second(l, i, b, a, table, v + (l - 2) * (l - 2)), 1e-12);
                }
            }
        }
    }
}

TEST(SolidHarmonics, LoweringLaplacian)
{
    const sh::Lower<double> *table = sh::lowering<double>(limit);
    double v[count] = {};
    sh::shells<double, false>(limit, point, v);
    for (int l = 2; l <= limit; ++l)
    {
        for (int i = 0; i <= 2 * l; ++i)
        {
            double trace = 0;
            for (int d = 0; d < 3; ++d)
            {
                trace += sh::second(l, i, d, d, table, v + (l - 2) * (l - 2));
            }
            EXPECT_NEAR(trace, 0, 1e-12);
        }
    }
}

TEST(SolidHarmonics, HessianOnlyAgreement)
{
    std::vector<std::vector<double>> rows;
    double v[count] = {};
    double g[3 * count] = {};
    double h[6 * count] = {};
    sh::all_derivatives<double, 2, false>(limit, point, 1.0, v, g, h);
    for (int l = 0; l <= limit; ++l)
    {
        ModuleBase::Ylm::hes_rl_sph_harm(l, point[0], point[1], point[2], rows);
        for (int i = 0; i < (l + 1) * (l + 1); ++i)
        {
            for (int d = 0; d < 6; ++d)
            {
                EXPECT_NEAR(rows[i][d], h[6 * i + d], 1e-12);
            }
        }
    }
}

void check_difference(bool angular, bool mixed)
{
    const double q[3] = {-0.48, 0.87, 0.55};
    const double weight[7] = {-1, 9, -45, 0, 45, -9, 1};
    const double step = angular ? 0.001 : 0.005;
    double v[49] = {};
    double g[147] = {};
    double h[294] = {};
    if (angular)
    {
        Ylm::hes_sph_harm(6, q[0], q[1], q[2], v, g, h);
    }
    else
    {
        Ylm::solid_harmonics(6, q[0], q[1], q[2], v, g, h);
    }
    for (int i = 0; i < 3; ++i)
    {
        double dv[49] = {};
        double dg[147] = {};
        for (int k = -3; k <= 3; ++k)
        {
            double p[3] = {q[0], q[1], q[2]};
            p[i] += k * step;
            double vk[49] = {};
            double gk[147] = {};
            if (angular)
            {
                Ylm::grad_sph_harm(6, p[0], p[1], p[2], vk, gk);
            }
            else
            {
                Ylm::grad_rl_sph_harm(6, p[0], p[1], p[2], vk, gk);
            }
            for (int n = 0; n < 49; ++n)
            {
                dv[n] += weight[k + 3] * vk[n];
                for (int j = 0; j < 3; ++j)
                {
                    dg[3 * n + j] += weight[k + 3] * gk[3 * n + j];
                }
            }
        }
        for (int n = 0; n < 49; ++n)
        {
            EXPECT_NEAR(dv[n] / (60 * step), g[3 * n + i], 1e-10);
            for (int d = 0; d < 6; ++d)
            {
                if (row[d] == i || (mixed && col[d] == i))
                {
                    const int j = row[d] == i ? col[d] : row[d];
                    EXPECT_NEAR(dg[3 * n + j] / (60 * step), h[6 * n + d], 1e-10);
                }
            }
        }
    }
}

TEST(YlmTest, AllHessianComponents) { check_difference(false, false); }
TEST(YlmTest, MixedDerivativeSymmetry) { check_difference(false, true); }
TEST(YlmTest, AngularDerivatives) { check_difference(true, true); }

TEST(YlmTest, EulerIdentities)
{
    const double q[3] = {0.7, -0.4, 0.55};
    double v[400] = {};
    double g[1200] = {};
    double h[2400] = {};
    Ylm::solid_harmonics(19, q[0], q[1], q[2], v, g, h);
    for (int n = 0; n < 400; ++n)
    {
        const int l = static_cast<int>(std::sqrt(n));
        double hv[3] = {};
        for (int d = 0; d < 6; ++d)
        {
            hv[row[d]] += q[col[d]] * h[6 * n + d];
            if (row[d] != col[d])
            {
                hv[col[d]] += q[row[d]] * h[6 * n + d];
            }
        }
        double dot = 0;
        for (int i = 0; i < 3; ++i)
        {
            dot += g[3 * n + i] * q[i];
            EXPECT_NEAR(hv[i], (l - 1) * g[3 * n + i], 1e-11);
        }
        EXPECT_NEAR(dot, l * v[n], 1e-12);
    }
}

TEST(YlmTest, HarmonicLaplacian)
{
    std::vector<std::vector<double>> h;
    Ylm::hes_rl_sph_harm(19, -0.7, 0.5, 0.4, h);
    for (const std::vector<double> &f : h)
    {
        EXPECT_NEAR(f[0] + f[3] + f[5], 0, 1e-11);
    }
}

TEST(SolidHarmonics, ExtremeAngularGradient)
{
    const long double c = std::sqrt(3.0L / (4 * std::acos(-1.0L)));
    double v[4] = {}, g[12] = {};
    for (double x : {4e-309, 1.5e308})
    {
        const double y = x > 1 ? x : 0;
        ModuleBase::Ylm::grad_sph_harm(1, x, y, 0, v, g);
        EXPECT_EQ(g[2], 0.0);
        const long double radius = std::hypot(static_cast<long double>(x), static_cast<long double>(y));
        EXPECT_DOUBLE_EQ(g[5], static_cast<double>(c / radius));
        EXPECT_EQ(g[3], 0.0);
        EXPECT_EQ(g[4], 0.0);
    }
}

TEST(SolidHarmonics, ExtremeAngularHessian)
{
    const long double c = std::sqrt(3.0L / (4 * std::acos(-1.0L)));
    double v[4] = {}, g[12] = {}, h[24] = {};
    for (double x : {6e-155, 1e155, 1.5e308})
    {
        ModuleBase::Ylm::hes_sph_harm(1, x, 0, 0, v, g, h);
        EXPECT_DOUBLE_EQ(g[5], static_cast<double>(c / x));
        for (int d = 0; d < 6; ++d)
        {
            EXPECT_EQ(h[d], 0.0);
            EXPECT_DOUBLE_EQ(h[6 + d], d == 2 ? static_cast<double>(-c / x / x) : 0.0);
        }
    }
}

TEST(SolidHarmonics, ScalingBoundaries)
{
    const double c = std::sqrt(3.0 / (4 * std::acos(-1.0)));
    for (double edge :
        {std::sqrt(std::numeric_limits<double>::min()), 0.5 * std::sqrt(std::numeric_limits<double>::max())})
    {
        for (double x : {std::nextafter(edge, 0.0), edge, std::nextafter(edge, 2 * edge)})
        {
            double v[4] = {}, g[12] = {}, h[24] = {};
            ModuleBase::Ylm::hes_sph_harm(1, x, 0, 0, v, g, h);
            EXPECT_NEAR(g[5] * x, c, 1e-15);
            EXPECT_NEAR(h[8] * x * x, -c, 1e-15);
        }
    }
}

TEST(SolidHarmonics, FiniteComponentsAcrossShells)
{
    using ModuleBase::Ylm;
    double v[64] = {};
    double g[192] = {};
    double h[384] = {};
    Ylm::solid_harmonics(2, std::ldexp(1., 512), 0, 0, v, g, h);
    EXPECT_NEAR(v[4] / 1e307, -5.669772516479354, 1e-13);
    Ylm::solid_harmonics(3, std::ldexp(1., -600), 0, std::ldexp(1., 400), v, g, h);
    EXPECT_NEAR(v[12] / 1e-241, 2.167520385369146, 1e-13);
    Ylm::solid_harmonics(7, 1, 0, std::ldexp(1., 210), v, g, h);
    // R77 is independent of z, even when R50 is outside the double range.
    EXPECT_NEAR(h[6 * 62], -29.70083476603304, 1e-12);
    EXPECT_EQ(h[6 * 62 + 5], 0);
    Ylm::solid_harmonics(7, std::ldexp(1., -215), 0, 0, v, g, h);
    EXPECT_EQ(h[6 * 62], -15 * std::numeric_limits<double>::denorm_min());
}

TEST(SolidHarmonics, RequestLimitIndependence)
{
    using ModuleBase::Ylm;
    const int lm = 512 * 512 + 219;
    std::vector<double> v(516 * 516);
    std::vector<double> g(3 * v.size());
    std::vector<double> h(6 * v.size());
    std::vector<std::vector<double>> rows;
    for (int l : {512, 513, 514, 515})
    {
        Ylm::solid_harmonics(l, 1. / 1024, 0, 1, v.data(), g.data(), h.data());
        Ylm::hes_rl_sph_harm(l, 1. / 1024, 0, 1, rows);
        EXPECT_NEAR(h[6 * lm] / 1e-234, 2.835815030719203, 1e-10);
        EXPECT_EQ(h[6 * lm], rows[lm][0]);
        Ylm::hes_sph_harm(l, 1. / 1024, 0, 1, v.data(), g.data(), h.data());
        EXPECT_NEAR(v[lm] / 1e-244, 2.255061125190366, 1e-10);
        EXPECT_NEAR(g[3 * lm] / 1e-239, 2.540073585008603, 1e-10);
        EXPECT_NEAR(h[6 * lm] / 1e-234, 2.835097261675434, 1e-10);
    }
    Ylm::solid_harmonics(513, std::ldexp(1., -1000), 0, std::ldexp(1., 100), v.data(), g.data(), h.data());
    EXPECT_NEAR(v[2] / 1e-302, -4.559949482682811, 1e-13);
    EXPECT_NEAR(h[10 * 6 + 5] / 1e-301, -3.41235373303923, 1e-13);
}

TEST(SolidHarmonics, AngularProjectionBeforeRescaling)
{
    double v[64] = {};
    double g[192] = {};
    double h[384] = {};
    ModuleBase::Ylm::hes_sph_harm(7, 0, 0, std::ldexp(1., -511), v, g, h);
    EXPECT_EQ(h[6 * 50 + 5], 0);
    EXPECT_EQ(h[6 * 4 + 5], 0);
    ModuleBase::Ylm::hes_sph_harm(2, std::ldexp(1., -1040), 0, std::ldexp(1., -500), v, g, h);
    EXPECT_NEAR(h[6 * 7 + 5] / 1e-24, 2.711204640183015, 1e-12);
    ModuleBase::Ylm::grad_sph_harm(1, std::ldexp(1., -30), 0, 1, v, g);
    EXPECT_NEAR(g[5], 4.237951239096163e-19, 1e-32);
}

} // namespace
