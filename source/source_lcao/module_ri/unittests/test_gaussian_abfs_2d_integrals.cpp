#include "../gaussian_abfs_2d_integrals.h"

#include "source_base/constants.h"

#include <cmath>
#include <complex>
#include <cstdlib>

#include <gtest/gtest.h>

namespace
{
// N_l / sqrt(pi / 2) for l = 1, see the normalization of the Gaussians.
const double l1_coefficient = std::sqrt(3.0 / (4.0 * ModuleBase::PI));

// Integral of exp(-beta k^2) cos(k tau) / (q^2 + k^2) over k by the
// trapezoidal rule.
double i2_by_quadrature(const double q, const double tau, const double beta)
{
    const int n = 200000;
    const double kmax = 12.0;
    const double step = 2.0 * kmax / n;
    double sum = 0.0;
    for (int i = 0; i <= n; ++i)
    {
        const double k = -kmax + i * step;
        const double value = std::exp(-beta * k * k) * std::cos(k * tau) / (q * q + k * k);
        sum += (i == 0 || i == n) ? value : 2.0 * value;
    }
    return 0.5 * step * sum;
}

TEST(GaussianAbfs2dIntegrals, I2IsTheIntegralOverTheNonPeriodicDirection)
{
    for (const double beta : {0.5, 1.0, 2.0})
    {
        for (const double tau : {0.0, 0.7, 3.0})
        {
            const double q = 0.3;
            EXPECT_NEAR(GaussianAbfs2D::i2(q, tau, beta), i2_by_quadrature(q, tau, beta),
                        1e-9 * std::abs(i2_by_quadrature(q, tau, beta)));
        }
    }
}

TEST(GaussianAbfs2dIntegrals, InPlaneL1KernelMatchesTheClosedForm)
{
    const double q = 0.06029258;
    const double expected = -l1_coefficient * ModuleBase::PI * std::exp(q * q) * std::erfc(q);
    EXPECT_NEAR(GaussianAbfs2D::coulomb_l1(1, q, 0.0, 0.0, 1.0).real(), expected, 1e-13);
    EXPECT_NEAR(GaussianAbfs2D::coulomb_l1(2, 0.0, q, 0.0, 1.0).real(), expected, 1e-13);
    // The small-q limit of the in-plane kernels is finite.
    EXPECT_NEAR(GaussianAbfs2D::coulomb_l1(1, 1e-8, 0.0, 0.0, 1.0).real(),
                -l1_coefficient * ModuleBase::PI,
                2e-8);
}

TEST(GaussianAbfs2dIntegrals, DerivativeOfI2MatchesFiniteDifferences)
{
    const double q = 0.10048763;
    const double tau = 0.7;
    const double step = 1e-5;
    const double finite_difference
        = (GaussianAbfs2D::i2(q, tau + step, 1.0) - GaussianAbfs2D::i2(q, tau - step, 1.0)) / (2.0 * step);
    EXPECT_NEAR(GaussianAbfs2D::di2_dtau(q, tau, 1.0), finite_difference, 2e-9);
    EXPECT_NEAR(GaussianAbfs2D::coulomb_l1(0, q, 0.0, tau, 1.0).imag(),
                -l1_coefficient * finite_difference,
                2e-9);
}

TEST(GaussianAbfs2dIntegrals, LimitQToZeroOfTheL1Kernel)
{
    for (const double beta : {0.5, 1.0, 2.0})
    {
        for (const double tau_z : {-5.9304, -2.9652, 2.9652, 5.9304})
        {
            const double expected = -ModuleBase::PI * std::erf(tau_z / (2.0 * std::sqrt(beta)));
            EXPECT_NEAR(GaussianAbfs2D::di2_dtau(0.0, tau_z, beta), expected, 1e-14);
            const std::complex<double> k10 = GaussianAbfs2D::coulomb_l1(0, 0.0, 0.0, tau_z, beta);
            EXPECT_NEAR(k10.real(), 0.0, 1e-14);
            EXPECT_NEAR(k10.imag(), -l1_coefficient * expected, 1e-14);
            EXPECT_NEAR(std::abs(GaussianAbfs2D::coulomb_l1(1, 0.0, 0.0, tau_z, beta)), 0.0, 1e-13);
            EXPECT_NEAR(std::abs(GaussianAbfs2D::coulomb_l1(2, 0.0, 0.0, tau_z, beta)), 0.0, 1e-13);
        }
    }
    EXPECT_NEAR(GaussianAbfs2D::di2_dtau(0.0, 0.0, 1.0), 0.0, 1e-14);
    EXPECT_NEAR(std::abs(GaussianAbfs2D::coulomb_l1(0, 0.0, 0.0, 0.0, 1.0)), 0.0, 1e-14);
}

TEST(GaussianAbfs2dIntegrals, L2CoulombIntegralsMatchTheClosedForms)
{
    const double qx = 0.08;
    const double qy = 0.06;
    const double q = std::hypot(qx, qy);
    const double tau = 3.7;
    const double i2_value = GaussianAbfs2D::i2(q, tau, 1.0);
    const double di2_value = GaussianAbfs2D::di2_dtau(q, tau, 1.0);
    // Integral of exp(-k^2) cos(k tau) over k.
    const double j0 = std::sqrt(ModuleBase::PI) * std::exp(-tau * tau / 4.0);
    // Integral of k^2 exp(-k^2) cos(k tau) over k.
    const double j2 = j0 * (0.5 - tau * tau / 4.0);

    const double y20_prefactor = std::sqrt(5.0 / (16.0 * ModuleBase::PI));
    const std::complex<double> expected_y20 = y20_prefactor * (2.0 * j0 - 3.0 * q * q * i2_value);
    EXPECT_LT(std::abs(GaussianAbfs2D::integral_lm(2, 0, -2.0, qx, qy, tau, 1.0) - expected_y20), 2e-13);

    const double y21_prefactor = std::sqrt(15.0 / (4.0 * ModuleBase::PI));
    const std::complex<double> expected_y21(0.0, y21_prefactor * qx * di2_value);
    EXPECT_LT(std::abs(GaussianAbfs2D::integral_lm(2, 1, -2.0, qx, qy, tau, 1.0) - expected_y21), 2e-13);

    const double y22_prefactor = std::sqrt(15.0 / (16.0 * ModuleBase::PI));
    const std::complex<double> expected_y22 = y22_prefactor * (qx * qx - qy * qy) * i2_value;
    EXPECT_LT(std::abs(GaussianAbfs2D::integral_lm(2, 3, -2.0, qx, qy, tau, 1.0) - expected_y22), 2e-13);

    const std::complex<double> expected_y20_power0 = y20_prefactor * (2.0 * j2 - q * q * j0);
    EXPECT_LT(std::abs(GaussianAbfs2D::integral_lm(2, 0, 0.0, qx, qy, tau, 1.0) - expected_y20_power0),
              2e-13);
}

// At q = 0 and M = 0 the integral reduces to one moment of the Gaussian.
std::complex<double> moment_at_zero(const int l, const int power, const double tau, const double beta)
{
    const int degree = l + power;
    const double x = 0.5 * tau / std::sqrt(beta);
    double hm2 = 1.0;
    double hm1 = 2.0 * x;
    double hermite = degree == 0 ? hm2 : hm1;
    for (int n = 2; n <= degree; ++n)
    {
        hermite = 2.0 * x * hm1 - 2.0 * (n - 1) * hm2;
        hm2 = hm1;
        hm1 = hermite;
    }
    const std::complex<double> i_power = std::polar(1.0, 0.5 * ModuleBase::PI * static_cast<double>(degree));
    return std::sqrt(static_cast<double>(2 * l + 1) / (4.0 * ModuleBase::PI))
           * std::pow(beta, -0.5 * static_cast<double>(degree + 1)) * std::sqrt(ModuleBase::PI)
           / std::pow(2.0, degree) * hermite * std::exp(-tau * tau / (4.0 * beta)) * i_power;
}

TEST(GaussianAbfs2dIntegrals, ZeroWaveVectorMatchesTheGaussianMoments)
{
    const double tau = 3.7;
    for (const double beta : {0.5, 1.0, 2.0})
    {
        for (int power = 0; power <= 14; power += 2)
        {
            for (int l = 0; l <= 12; ++l)
            {
                const std::complex<double> expected = moment_at_zero(l, power, tau, beta);
                EXPECT_LT(std::abs(GaussianAbfs2D::integral_lm(l, 0, static_cast<double>(power), 0.0, 0.0, tau, beta)
                                   - expected),
                          5e-10 * std::max(1.0, std::abs(expected)));
            }
        }
        // The Coulomb kernel itself, which carries the power -2.
        EXPECT_LT(std::abs(GaussianAbfs2D::integral_lm(2, 0, -2.0, 0.0, 0.0, tau, beta)
                           - moment_at_zero(2, -2, tau, beta)),
                  1e-10 * std::max(1.0, std::abs(moment_at_zero(2, -2, tau, beta))));
    }
}

TEST(GaussianAbfs2dIntegrals, InvalidInputsAreRejected)
{
    EXPECT_THROW(GaussianAbfs2D::integral_lm(0, 0, -1.0, 0.0, 0.0, 0.0, 1.0), std::invalid_argument);
    EXPECT_THROW(GaussianAbfs2D::integral_lm(0, 0, -2.0, 0.0, 0.0, 0.0, 0.0), std::invalid_argument);
    EXPECT_THROW(GaussianAbfs2D::integral_lm(0, 1, -2.0, 0.0, 0.0, 0.0, 1.0), std::invalid_argument);
    EXPECT_THROW(GaussianAbfs2D::i2(0.3, 0.0, 0.0), std::invalid_argument);
}

// A small exx_ewald_lambda makes beta = 1 / lambda large. The separate
// factors exp(x^2) and erfc(x) then overflow / underflow while their product
// stays of order 1 / x.
TEST(GaussianAbfs2dIntegrals, ScaledExpressionsStayFiniteForLargeGaussianExponents)
{
    const double q = std::sqrt(2.0) * ModuleBase::PI / 4.0;
    const double beta = 1000.0;
    const double x = std::sqrt(beta) * q;
    ASSERT_GT(x, 26.0);
    // The closed form contains exp(beta q^2) erfc(x), whose factors overflow
    // and underflow separately. The defining integral is the stable reference;
    // its leading asymptotic term alone misses the 1 / (2 x^2) correction.
    const double expected = i2_by_quadrature(q, 0.0, beta);
    EXPECT_TRUE(std::isfinite(GaussianAbfs2D::i2(q, 0.0, beta)));
    EXPECT_NEAR(GaussianAbfs2D::i2(q, 0.0, beta), expected, 1e-8 * expected);
    EXPECT_TRUE(std::isfinite(GaussianAbfs2D::i2(q, 0.3, beta)));
    EXPECT_TRUE(std::isfinite(GaussianAbfs2D::di2_dtau(q, 0.3, beta)));
    const std::complex<double> l1 = GaussianAbfs2D::coulomb_l1(0, q, 0.0, 0.3, beta);
    EXPECT_TRUE(std::isfinite(l1.real()) && std::isfinite(l1.imag()));

    // The other extreme: a wide Gaussian and two well separated planes.
    const double wide_beta = 0.001;
    const double value = GaussianAbfs2D::i2(1.11, 10.0, wide_beta);
    EXPECT_TRUE(std::isfinite(value));
    EXPECT_GT(value, 0.0);
    EXPECT_NEAR(value, ModuleBase::PI / 1.11 * std::exp(-1.11 * 10.0), 0.1 * value);
}
} // namespace
