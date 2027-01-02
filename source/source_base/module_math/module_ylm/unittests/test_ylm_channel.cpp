#include "source_base/module_math/module_ylm/unittests/ylm_pole.h"
#include "source_base/module_math/module_ylm/ylm.h"
#include "source_base/module_math/module_ylm/ylm_channel.h"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <vector>

namespace
{
namespace sh = ModuleBase::harmonics;
constexpr double point[3] = {0.5, -0.75, 0.25};
using ModuleBase::Ylm;
constexpr long double pi = 3.141592653589793238462643383279502884L;
TEST(SolidHarmonics, SingleChannelOrders)
{
    for (int l : {0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 19, 24, 48, 64, 65})
    {
        for (int lm = l * l; lm < (l + 1) * (l + 1); ++lm)
        {
            double a[1] = {};
            double b[4] = {};
            double c[10] = {};
            sh::channel<double, 0, true>(l, lm, point, a);
            sh::channel<double, 1, true>(l, lm, point, b);
            sh::channel<double, 2, true>(l, lm, point, c);
            EXPECT_NEAR(a[0], c[0], 1e-13);
            for (int j = 0; j < 4; ++j)
            {
                EXPECT_NEAR(b[j], c[j], 1e-12);
            }
        }
    }
}

TEST(SolidHarmonics, LowDegreeFloatScaling)
{
    // Hxx of R(4,2) is (9/2) sqrt(5/pi) (z^2 - x^2), independent of y.
    const float tiny = std::ldexp(1.0f, -65);
    const double hxx = 4.5 * std::sqrt(5.0 / static_cast<double>(pi)) * tiny * tiny;
    float out[sh::width<2>()] = {};
    for (int sign : {-1, 0, 1})
    {
        const float x = sign < 0 ? tiny : 0.0f;
        const float z = sign > 0 ? tiny : 0.0f;
        const float q[3] = {x, 1024.0f, z};
        sh::channel<float, 2, false>(4, 19, q, out);
        const float actual = out[4];
        if (sign == 0)
        {
            EXPECT_EQ(actual, 0.0f);
        }
        else
        {
            EXPECT_GT(sign * actual, 0.0f);
            EXPECT_FLOAT_EQ(actual, static_cast<float>(sign * hxx));
        }
    }

    // On the positive z axis, R(6,0) = sqrt(13/(4*pi)) z^6.
    const double c = std::sqrt(13.0 / (4.0 * static_cast<double>(pi)));
    for (float bound : {std::ldexp(1.0f, -20), std::ldexp(1.0f, -16), 1024.0f})
    {
        for (float z : {std::nextafter(bound, 0.0f), bound, std::nextafter(bound, 2.0f * bound)})
        {
            const float q[3] = {0.0f, 0.0f, z};
            sh::channel<float, 2, false>(6, 36, q, out);
            const double z4 = std::pow(static_cast<double>(z), 4);
            EXPECT_FLOAT_EQ(out[0], static_cast<float>(c * z4 * z * z));
            EXPECT_FLOAT_EQ(out[3], static_cast<float>(6 * c * z4 * z));
            EXPECT_FLOAT_EQ(out[9], static_cast<float>(30 * c * z4));
        }
    }
}

TEST(SolidHarmonics, LowDegreeDoubleScaling)
{
    double v[64] = {};
    double g[3 * 64] = {};
    double h[6 * 64] = {};
    std::vector<std::vector<double>> rows;
    for (int exponent : {0, 40, 65, 160, 161})
    {
        const double large = std::ldexp(1.0, exponent);
        for (int axis : {0, 1})
        {
            for (double x : {0.0, 0.25, 1.0})
            {
                const double z = 1 - x;
                double q[3] = {large, large, z};
                q[axis] = x;
                SCOPED_TRACE(::testing::Message() << exponent << " axis=" << axis << " x=" << x);
                for (int l : {4, 5, 6})
                {
                    const int lm = l * l + 3;
                    double out[10] = {};
                    sh::channel<double, 2, false>(l, lm, q, out);
                    const double *grad = out + 1;
                    const double *hess = out + 4;
                    ylm_ref::check_reduced(l, axis, q, grad, hess);
                    for (int limit : {l, 7})
                    {
                        Ylm::solid_harmonics(limit, q[0], q[1], z, v, g, h);
                        const double *joint_grad = g + 3 * lm;
                        const double *joint_hess = h + 6 * lm;
                        ylm_ref::check_reduced(l, axis, q, joint_grad, joint_hess);
                        Ylm::grad_rl_sph_harm(limit, q[0], q[1], z, v, g);
                        Ylm::hes_rl_sph_harm(limit, q[0], q[1], z, rows);
                        ylm_ref::check_reduced(l, axis, q, joint_grad, rows[lm].data());
                    }
                }
            }
        }
    }
}

TEST(SolidHarmonics, NearOriginRecurrence)
{
    const float q[3] = {1.33e-6f, -0.006f, 0.008f};
    for (int lm = 49; lm < 64; ++lm)
    {
        float v[1] = {};
        float g[4] = {};
        float h[10] = {};
        sh::channel<float, 0, false>(7, lm, q, v);
        sh::channel<float, 1, false>(7, lm, q, g);
        sh::channel<float, 2, false>(7, lm, q, h);
        ylm_ref::check_seventh(lm, q, v, g, h);
    }
}

TEST(SolidHarmonics, ExtremeSingleChannel)
{
    const double c = std::sqrt(3.0 / (4 * std::acos(-1.0)));
    for (double x : {4e-309, 6e-155, 1e155, 1.5e308})
    {
        const double p[3] = {x, 0, 0};
        double grad[4] = {};
        double hess[10] = {};
        sh::channel<double, 1, true>(1, 1, p, grad);
        EXPECT_DOUBLE_EQ(grad[3], c / x);
        if (x >= 6e-155)
        {
            sh::channel<double, 2, true>(1, 1, p, hess);
            EXPECT_DOUBLE_EQ(hess[3], grad[3]);
            EXPECT_DOUBLE_EQ(hess[6], -c / x / x);
        }
    }
}

template <typename Real>
void check_pole(int l)
{
    for (int sign : {-1, 1})
    {
        const Real p[3] = {0, 0, Real(sign)};
        for (int lm : {l * l + l - 1, l * l + l})
        {
            Real f[10] = {};
            sh::channel<Real, 2, true>(l, lm, p, f);
            for (Real component : f)
            {
                EXPECT_EQ(component, 0) << "l=" << l << " lm=" << lm;
            }
        }
    }
}
TEST(SolidHarmonics, HighDegreePole)
{
    check_pole<float>(192);
    check_pole<float>(256);
    check_pole<double>(1536);
}

// Reference values from the Jacobi representation of P_l^m, differentiated at
// (x,0,1) with 105 decimal digits. For negative m, d_y Y = |m| Y_(l,|m|) / x.
template <typename Real>
void check_scaled(
    int l,
    int m,
    Real x,
    double value,
    double dx,
    double dxx)
{
    const Real p[3] = {x, 0, 1};
    const int lm = l * l + 2 * m - 1;
    const double tol = sizeof(Real) == sizeof(float) ? 2e-6 : 2e-10;
    Real v[1] = {};
    Real g[4] = {};
    Real h[10] = {};
    sh::channel<Real, 0, true>(l, lm, p, v);
    sh::channel<Real, 1, true>(l, lm, p, g);
    sh::channel<Real, 2, true>(l, lm, p, h);
    for (Real actual : {v[0], g[0], h[0]})
    {
        EXPECT_NEAR(actual, value, tol * std::abs(value));
    }
    EXPECT_NEAR(g[1], dx, tol * std::abs(dx));
    EXPECT_NEAR(h[1], dx, tol * std::abs(dx));
    EXPECT_NEAR(h[4], dxx, tol * std::abs(dxx));
    sh::channel<Real, 2, true>(l, lm + 1, p, h);
    EXPECT_EQ(h[0], 0);
    EXPECT_NEAR(h[2], m * value / x, tol * std::abs(m * value / x));
}

TEST(SolidHarmonics, NearPoleFloat) { ylm_ref::check_pole_channels(ylm_ref::pole_channels); }

TEST(SolidHarmonics, HighDegreeScaling)
{
    check_scaled(128, 64, 0.2f, 1.147314679793746e-20, 3.314228678273861e-18, 9.373029734522821e-16);
    check_scaled(256, 128, 0.5f, 0.003890857942940957, 0.4069938325562032, 39.18433922026623);
    check_scaled(512, 256, 0.5, 2.8364705290877601e-5, 0.00587413691385235, 1.1663094933805304);
    check_scaled(513, 256, 0.5, 3.6698205390949704e-5, 0.007542804743526974, 1.485008787725935);
    check_scaled(1536, 768, 0.5, 7.900067406537057e-14, 4.872462922183307e-11, 2.962715595839158e-8);
}

TEST(SolidHarmonics, HighDegreeOrders)
{
    const double p[3] = {0.6, 0, 0.8};
    for (int l : {512, 513, 1536})
    {
        for (int lm : {l * l, l * l + 1, l * l + 2, l * l + l - 1, l * l + l})
        {
            double v[1] = {};
            double g[4] = {};
            double h[10] = {};
            sh::channel<double, 0, false>(l, lm, p, v);
            sh::channel<double, 1, false>(l, lm, p, g);
            sh::channel<double, 2, false>(l, lm, p, h);
            EXPECT_NEAR(v[0], h[0], 2e-10);
            for (int i = 0; i < 4; ++i)
            {
                EXPECT_NEAR(g[i], h[i], 2e-9 * (1 + std::abs(h[i])));
            }
            EXPECT_NEAR(0.6 * h[1] + 0.8 * h[3], l * h[0], 2e-8);
            EXPECT_NEAR(h[4] + h[7] + h[9], 0, 1e-8);
        }
    }
}

TEST(YlmTest, SingleChannelAgreement)
{
    const double q[3] = {0.6, -0.7, 0.45};
    double v[400] = {};
    double g[1200] = {};
    double h[2400] = {};
    Ylm::hes_sph_harm(19, q[0], q[1], q[2], v, g, h);
    for (int lm = 0; lm < 400; ++lm)
    {
        double f[10] = {};
        ModuleBase::harmonics::channel<double, 2, true>(static_cast<int>(std::sqrt(lm)), lm, q, f);
        EXPECT_NEAR(v[lm], f[0], 1e-13);
        for (int d = 0; d < 3; ++d)
        {
            EXPECT_NEAR(g[3 * lm + d], f[d + 1], 1e-12);
        }
        for (int d = 0; d < 6; ++d)
        {
            EXPECT_NEAR(h[6 * lm + d], f[d + 4], 1e-11);
        }
    }
}

TEST(YlmTest, RotationCovariance)
{
    // A quarter turn around z mixes the cosine and sine pair by m*pi/2.
    const double q[3] = {0.37, -0.61, 0.55};
    const double p[3] = {-q[1], q[0], q[2]};
    const int perm[10] = {0, 2, 1, 3, 7, 5, 8, 4, 6, 9};
    const int sign[10] = {1, -1, 1, 1, 1, -1, -1, 1, 1, 1};
    for (int l = 1; l <= 9; ++l)
    {
        for (int m = 1; m <= l; ++m)
        {
            double a[10] = {};
            double b[10] = {};
            double rotated[10] = {};
            const int n = l * l + 2 * m - 1;
            ModuleBase::harmonics::channel<double, 2, false>(l, n, q, a);
            ModuleBase::harmonics::channel<double, 2, false>(l, n + 1, q, b);
            ModuleBase::harmonics::channel<double, 2, false>(l, n, p, rotated);
            for (int d = 0; d < 10; ++d)
            {
                const double v = std::cos(m * pi / 2) * a[perm[d]] - std::sin(m * pi / 2) * b[perm[d]];
                EXPECT_NEAR(rotated[d], sign[d] * v, 1e-12);
            }
        }
    }
}

TEST(SolidHarmonics, IndependentExponents)
{
    // Jacobi polynomial and Cartesian derivatives evaluated with 800 decimal digits.
    const double expected[10] = {72.32475350138175, 11368.4976, 7.74965959e302, 8682.70461, 1715348.694188217,
        1.21814431e305, 1366467.332441598, -2755410.972295862, 9.30359272e304, 1040062.28};
    const double q[3] = {.25, std::ldexp(1., -1000), 63. / 16};
    double f[10] = {};
    sh::channel<double, 2, false>(513, 513 * 513 + 100, q, f);
    for (int i = 0; i < 10; ++i)
    {
        EXPECT_NEAR(f[i] / expected[i], 1., 1e-8) << i;
    }
    const double x[3] = {std::ldexp(1.5, 203), 0, 0};
    sh::channel<double, 2, false>(7, 62, x, f);
    EXPECT_NEAR(f[4] / 1e307, -7.919003773397434, 1e-12);
    const float p[3] = {.125f, std::ldexp(1.f, -80), 8};
    float a[1] = {};
    float b[4] = {};
    float c[10] = {};
    sh::channel<float, 0, false>(64, 4154, p, a);
    sh::channel<float, 1, false>(64, 4154, p, b);
    sh::channel<float, 2, false>(64, 4154, p, c);
    for (float v : {a[0], b[0], c[0]})
    {
        EXPECT_NEAR(v, -0.0005068512265979883, 1e-10);
    }
}

} // namespace
