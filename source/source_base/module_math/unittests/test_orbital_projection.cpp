#include "source_base/module_math/orbital_projection.h"

#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>

TEST(OrbitalProjection, HermitianPowersReconstructTheMetricAndInverse)
{
    const std::complex<double> off(0.3, 0.4);
    const std::vector<std::complex<double>> s = {2.0, std::conj(off), off, 1.0};
    const std::vector<std::complex<double>> root = ModuleBase::overlap_power(s, 2, 0.5);
    const std::vector<std::complex<double>> inverse = ModuleBase::overlap_power(s, 2, -0.5);
    const std::vector<std::complex<double>> dual = ModuleBase::overlap_power(s, 2, -1.0);
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            std::complex<double> square = 0.0;
            std::complex<double> identity = 0.0;
            std::complex<double> dual_identity = 0.0;
            for (int k = 0; k < 2; ++k)
            {
                square += root[i + 2 * k] * root[k + 2 * j];
                identity += root[i + 2 * k] * inverse[k + 2 * j];
                dual_identity += s[i + 2 * k] * dual[k + 2 * j];
            }
            const double expected = i == j ? 1.0 : 0.0;
            EXPECT_NEAR(std::abs(square - s[i + 2 * j]), 0.0, 1.0e-13);
            EXPECT_NEAR(std::abs(identity - expected), 0.0, 1.0e-13);
            EXPECT_NEAR(std::abs(dual_identity - expected), 0.0, 1.0e-13);
        }
    }
}

TEST(OrbitalProjection, AnalyticComplexWeightsKeepMullikenSign)
{
    const std::complex<double> b(0.0, 0.5);
    const std::complex<double> c(0.0, -0.25);
    EXPECT_DOUBLE_EQ(ModuleBase::orbital_projection_weight(b, c, 2.0, ModuleBase::PdosMethod::Direct), 0.125);
    EXPECT_DOUBLE_EQ(ModuleBase::orbital_projection_weight(b, c, 2.0, ModuleBase::PdosMethod::Mulliken), -0.125);
    EXPECT_DOUBLE_EQ(ModuleBase::orbital_projection_weight(b, c, 2.0, ModuleBase::PdosMethod::Lowdin), 0.25);
}

TEST(OrbitalProjection, BadMetricsAndNonfiniteWeightsAreRejected)
{
    const std::vector<std::complex<double>> singular = {1.0, 1.0, 1.0, 1.0};
    const std::vector<std::complex<double>> indefinite = {1.0, 2.0, 2.0, 1.0};
    const std::vector<std::complex<double>> nonhermitian = {1.0, 0.2, 0.5, 1.0};
    const std::vector<std::complex<double>> near_singular = {1.0, 0.0, 0.0, 1.0e-16};
    EXPECT_THROW(ModuleBase::overlap_power(singular, 2, -0.5), std::runtime_error);
    EXPECT_THROW(ModuleBase::overlap_power(indefinite, 2, -0.5), std::runtime_error);
    EXPECT_THROW(ModuleBase::overlap_power(near_singular, 2, -0.5), std::runtime_error);
    EXPECT_THROW(ModuleBase::overlap_power(nonhermitian, 2, -0.5), std::invalid_argument);
    EXPECT_THROW(ModuleBase::overlap_power(singular, 3, -0.5), std::invalid_argument);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<std::complex<double>> nonfinite = {nan};
    EXPECT_THROW(ModuleBase::overlap_power(nonfinite, 1, -0.5), std::invalid_argument);
    EXPECT_THROW(ModuleBase::orbital_projection_weight(1.0, 0.0, 0.0, ModuleBase::PdosMethod::Direct), std::invalid_argument);
    EXPECT_THROW(ModuleBase::orbital_projection_weight(nan, 0.0, 1.0, ModuleBase::PdosMethod::Lowdin), std::runtime_error);
}
