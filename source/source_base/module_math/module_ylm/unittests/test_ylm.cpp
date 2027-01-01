#include "source_base/module_math/module_ylm/ylm.h"

#include "source_base/module_math/module_ylm/unittests/ylm_reference.h"
#include <algorithm>
#include <cmath>
#include <gtest/gtest.h>
#include <stdexcept>
#include <vector>

namespace
{
using ModuleBase::Ylm;
using ylm_ref::pi;
using ylm_ref::reference;

void compare_reference(int lmax, const double *q, bool angular)
{
    const int count = (lmax + 1) * (lmax + 1);
    std::vector<double> values(count);
    std::vector<double> grad(3 * count);
    std::vector<double> hess(6 * count);
    if (angular)
    {
        Ylm::hes_sph_harm(lmax, q[0], q[1], q[2], values.data(), grad.data(), hess.data());
    }
    else
    {
        Ylm::grad_rl_sph_harm(lmax, q[0], q[1], q[2], values.data(), grad.data());
        std::vector<std::vector<double>> rows;
        Ylm::hes_rl_sph_harm(lmax, q[0], q[1], q[2], rows);
        for (int i = 0; i < count; ++i)
        {
            std::copy(rows[i].begin(), rows[i].end(), hess.begin() + 6 * i);
        }
    }
    for (int l = 0; l <= lmax; ++l)
    {
        for (int m = -l; m <= l; ++m)
        {
            const int lm = l * l + 2 * std::abs(m) - (m > 0);
            long double ref[10] = {};
            reference(l, m, q, angular, ref);
            for (int d = 0; d < 10; ++d)
            {
                const double v = d == 0 ? values[lm] : (d < 4 ? grad[3 * lm + d - 1] : hess[6 * lm + d - 4]);
                const double expected = static_cast<double>(ref[d]);
                const double tol = l <= 6 ? 1e-10 : 2e-10 * std::max(1.0, std::abs(expected));
                EXPECT_NEAR(v, expected, tol) << "l=" << l << " m=" << m << " d=" << d;
            }
        }
    }
}

TEST(YlmDeathTest, InvalidInputs)
{
    std::vector<double> v(4);
    std::vector<std::vector<double>> h;
    double g[12] = {};
    double hess[24] = {};
    EXPECT_EXIT(Ylm::sph_harm(-1, 0, 0, 1, v), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::rl_sph_harm(-1, 0, 0, 1, v), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::grad_rl_sph_harm(-1, 0, 0, 1, v.data(), g), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::hes_rl_sph_harm(-1, 0, 0, 1, h), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::grad_sph_harm(-1, 0, 0, 1, v.data(), g), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::grad_rl_sph_harm(0, 0, 0, 1, nullptr, g), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::grad_rl_sph_harm(1, 0, 0, 1, v.data(), nullptr), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::hes_sph_harm(1, 0, 0, 1, v.data(), g, nullptr), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::solid_harmonics(-1, 0, 0, 1, v.data(), g, hess), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::solid_harmonics(1, 0, 0, 1, nullptr, g, hess), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::solid_harmonics(1, 0, 0, 1, v.data(), nullptr, hess), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(Ylm::solid_harmonics(1, 0, 0, 1, v.data(), g, nullptr), ::testing::ExitedWithCode(1), "");
    EXPECT_THROW(Ylm::grad_sph_harm(1, 0, 0, 0, v.data(), g), std::domain_error);
}

TEST(YlmTest, SolidHarmonicClosedForms)
{
    const double q[3] = {0.6, -0.3, -0.7};
    compare_reference(6, q, false);
    std::vector<double> v;
    Ylm::rl_sph_harm(2, q[0], q[1], q[2], v);
    EXPECT_NEAR(v[2], -std::sqrt(3 / (4 * pi)) * q[0], 1e-15);
    EXPECT_NEAR(v[6], -std::sqrt(15 / (4 * pi)) * q[1] * q[2], 1e-15);
    EXPECT_NEAR(v[8], std::sqrt(15 / (4 * pi)) * q[0] * q[1], 1e-15);
}

TEST(YlmTest, MixedDerivativePolynomials)
{
    std::vector<std::vector<double>> h;
    Ylm::hes_rl_sph_harm(6, 1, 2, 1, h);
    const double a = 0.75 * std::sqrt(5.0 / pi);
    const double b = std::sqrt(2730.0 / pi) / 32;
    const double c = -std::sqrt(1365.0 / (2 * pi)) / 16;
    EXPECT_NEAR(h[20][2], 24 * a, 1e-12);
    EXPECT_NEAR(h[40][1], (5 + 72 - 48 + 80 - 192 + 16) * b, 1e-12);
    EXPECT_NEAR(h[41][2], (-15 + 72 + 72 + 144 - 288) * c, 1e-12);
    EXPECT_NEAR(h[42][4], (-9 - 72 + 72 + 240 - 288) * c, 1e-12);
}

TEST(YlmTest, HighOrderHarmonics)
{
    const double q[3] = {-0.72, 0.51, 0.36};
    compare_reference(19, q, false);
    compare_reference(19, q, true);
}

TEST(YlmTest, SolidHarmonicOrigin)
{
    const double q[3] = {};
    compare_reference(19, q, false);
    double values[4] = {};
    double grad[12] = {};
    EXPECT_THROW(Ylm::grad_sph_harm(1, 0, 0, 0, values, grad), std::domain_error);
}

TEST(YlmTest, AxisAndNearPole)
{
    for (int axis = 0; axis < 3; ++axis)
    {
        for (double sign : {-1.0, 1.0})
        {
            double q[3] = {};
            q[axis] = sign;
            compare_reference(8, q, true);
            q[(axis + 1) % 3] = 1e-12;
            compare_reference(8, q, true);
        }
    }
}

TEST(YlmTest, HessianOutputShape)
{
    std::vector<std::vector<double>> h(49, std::vector<double>(1));
    h[3].resize(10);
    h[8].clear();
    for (int l : {6, 0, 7})
    {
        Ylm::hes_rl_sph_harm(l, 1, 2, 3, h);
        ASSERT_EQ(h.size(), (l + 1) * (l + 1));
        for (const std::vector<double> &v : h)
        {
            EXPECT_EQ(v.size(), 6);
        }
    }
}

TEST(YlmTest, DerivativeOrdersAgree)
{
    double v[49] = {};
    double g[147] = {};
    double h[294] = {};
    double v1[49] = {};
    double g1[147] = {};
    std::vector<double> v0;
    Ylm::hes_sph_harm(6, 0.6, 0, 0.8, v, g, h);
    Ylm::grad_sph_harm(6, 0.6, 0, 0.8, v1, g1);
    Ylm::sph_harm(6, 0.6, 0, 0.8, v0);
    for (int n = 0; n < 49; ++n)
    {
        EXPECT_NEAR(v[n], v0[n], 1e-14);
        EXPECT_NEAR(v[n], v1[n], 1e-14);
        for (int i = 0; i < 3; ++i)
        {
            EXPECT_NEAR(g[3 * n + i], g1[3 * n + i], 1e-13);
        }
    }
}

TEST(YlmTest, JointSolidHarmonics)
{
    for (int l : {0, 1, 2, 6, 7, 19})
    {
        const int n = (l + 1) * (l + 1);
        std::vector<double> v(n), g(3 * n), h(6 * n), values(n), grad(3 * n);
        std::vector<std::vector<double>> rows;
        Ylm::solid_harmonics(l, 0.5, -0.75, 0.25, v.data(), g.data(), h.data());
        Ylm::grad_rl_sph_harm(l, 0.5, -0.75, 0.25, values.data(), grad.data());
        Ylm::hes_rl_sph_harm(l, 0.5, -0.75, 0.25, rows);
        for (int lm = 0; lm < n; ++lm)
        {
            EXPECT_NEAR(v[lm], values[lm], 1e-13);
            for (int d = 0; d < 3; ++d)
            {
                EXPECT_NEAR(g[3 * lm + d], grad[3 * lm + d], 1e-12);
            }
            for (int d = 0; d < 6; ++d)
            {
                EXPECT_NEAR(h[6 * lm + d], rows[lm][d], 1e-11);
            }
        }
    }
}
} // namespace
