#include "source_base/module_math/module_ylm/ylm.h"
#include "source_base/module_math/module_ylm/ylm_angular.h"
#include "source_base/module_math/module_ylm/ylm_channel.h"
#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_recurrence.h"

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

TEST(SolidHarmonics, IncrementalCoefficients)
{
    // A distinct precision keeps this sequence independent of other double-precision tests.
    for (int l = 1; l <= 100; ++l)
    {
        const sh::Factors<long double> *f = sh::host_factors<long double>(l);
        const sh::Lower<long double> *d = sh::lowering<long double>(l);
        for (int m = 0; m <= l; ++m)
        {
            const int i = l * (l + 1) / 2 + m;
            const sh::Factors<long double> expected = sh::factors<long double>(l, m);
            EXPECT_EQ(f[i].a, expected.a);
            EXPECT_EQ(f[i].b, expected.b);
            const long double t = (2 * l + 1.0L) / (2 * l - 1);
            EXPECT_EQ(d[i].axial, std::sqrt(t * (l - m) * (l + m)));
        }
    }
}

TEST(SolidHarmonics, CoefficientReuse)
{
    for (int limit : {7, 19, 8, 64, 19, 65, 100, 7})
    {
        const sh::Factors<double> *f = sh::host_factors<double>(limit);
        const sh::Lower<double> *d = sh::lowering<double>(limit);
        EXPECT_EQ(f, sh::host_factors<double>(7));
        EXPECT_EQ(d, sh::lowering<double>(7));
        EXPECT_EQ(f[31].a, sh::factors<double>(7, 3).a);
        EXPECT_DOUBLE_EQ(d[31].axial, std::sqrt(15.0 / 13 * 4 * 10));
    }
}

TEST(SolidHarmonics, GeneratedHarmonicsAgreement)
{
    for (int l = 0; l <= 6; ++l)
    {
        double values[49] = {};
        double grad[147] = {};
        double hess[294] = {};
        Ylm::solid_harmonics(l, point[0], point[1], point[2], values, grad, hess);
        for (int lm = 0; lm < (l + 1) * (l + 1); ++lm)
        {
            const int degree = static_cast<int>(std::sqrt(lm));
            double ref[10] = {};
            const double norm2 = point[0] * point[0] + point[1] * point[1] + point[2] * point[2];
            if (degree == 0)
            {
                sh::high_channel<double, 0>(degree, lm, point, norm2, ref);
            }
            else if (degree == 1)
            {
                sh::high_channel<double, 1>(degree, lm, point, norm2, ref);
            }
            else
            {
                sh::high_channel<double, 2>(degree, lm, point, norm2, ref);
            }
            EXPECT_NEAR(values[lm], ref[0], 1e-14);
            for (int i = 0; i < 3; ++i)
            {
                EXPECT_NEAR(grad[lm * 3 + i], ref[i + 1], 1e-13);
            }
            for (int i = 0; i < 6; ++i)
            {
                EXPECT_NEAR(hess[lm * 6 + i], ref[i + 4], 1e-12);
            }
        }
    }
}

TEST(SolidHarmonics, RecurrenceBoundary)
{
    double ref[81] = {};
    sh::low_values<double, false, 1>(1, point[0], point[1], point[2], 1, ref);
    sh::extend<double, false>(2, 8, point[0], point[1], point[2], sh::host_factors<double>(8), ref);
    for (int l = 5; l <= 8; ++l)
    {
        std::vector<double> v;
        ModuleBase::Ylm::rl_sph_harm(l, point[0], point[1], point[2], v);
        for (int i = 0; i < (l + 1) * (l + 1); ++i)
        {
            EXPECT_NEAR(v[i], ref[i], 1e-14);
        }
    }
}
TEST(SolidHarmonics, NormalizationRange)
{
    for (int e : {-1020, -513, -512, -511, -510, 0, 510, 511, 512, 1020})
    {
        const double scale = std::ldexp(1.0, e);
        const double p[3] = {3 * scale, 4 * scale, 0};
        double u[3] = {};
        int exponent = 0;
        const double radius = sh::direction(p, u, &exponent);
        EXPECT_NEAR(std::ldexp(radius, exponent - e), 5.0, 1e-14);
        EXPECT_NEAR(u[0], 0.6, 1e-15);
        EXPECT_NEAR(u[1], 0.8, 1e-15);
        EXPECT_EQ(u[2], 0);
    }
}

template <bool Angular>
void check_scale(double scale)
{
    const double q[3] = {0.3, 0.5, -0.4};
    const double p[3] = {scale * q[0], scale * q[1], scale * q[2]};
    for (int lm = 0; lm < 100; ++lm)
    {
        const int l = static_cast<int>(std::sqrt(lm));
        double a[10] = {};
        double b[10] = {};
        ModuleBase::harmonics::channel<double, 2, Angular>(l, lm, q, a);
        ModuleBase::harmonics::channel<double, 2, Angular>(l, lm, p, b);
        for (int d = 0; d < 10; ++d)
        {
            const int order = d == 0 ? 0 : (d < 4 ? 1 : 2);
            EXPECT_NEAR(a[d], b[d] * std::pow(scale, order - (Angular ? 0 : l)), 1e-11);
        }
    }
}

TEST(YlmTest, SolidHarmonicHomogeneity) { check_scale<false>(2.5); }

TEST(YlmTest, AngularScaling)
{
    check_scale<true>(1e-12);
    check_scale<true>(1e120);
}

TEST(YlmTest, ParityAndNormalization)
{
    check_scale<false>(-1);
    // Four Gauss-Legendre nodes and eight azimuths integrate all products through l=3.
    const double z[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
    const double w[4] = {0.3478548451374539, 0.6521451548625461, 0.6521451548625461, 0.3478548451374539};
    double gram[16][16] = {};
    std::vector<double> v;
    for (int i = 0; i < 4; ++i)
    {
        const double rho = std::sqrt(1 - z[i] * z[i]);
        for (int j = 0; j < 8; ++j)
        {
            Ylm::sph_harm(3, rho * std::cos(j * pi / 4), rho * std::sin(j * pi / 4), z[i], v);
            for (int a = 0; a < 16; ++a)
            {
                for (int b = 0; b < 16; ++b)
                {
                    gram[a][b] += w[i] * pi / 4 * v[a] * v[b];
                }
            }
        }
    }
    for (int a = 0; a < 16; ++a)
    {
        for (int b = 0; b < 16; ++b)
        {
            EXPECT_NEAR(gram[a][b], a == b ? 1 : 0, 1e-14);
        }
    }
}

} // namespace
