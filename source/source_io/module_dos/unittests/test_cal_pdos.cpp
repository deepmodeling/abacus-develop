#include "../cal_pdos.h"
#include "source_base/constants.h"
#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>

TEST(CalPdos, GaussianHasExistingLcaoWidthAndKWeight)
{
    std::vector<double> gaussian(3);
    ModuleIO::cal_pdos_gaussian(gaussian, 1.5, 1.0, 0.5, 0.5, 2.0);
    const double peak = 2.0 / (std::sqrt(ModuleBase::TWO_PI) * 0.5);
    EXPECT_DOUBLE_EQ(gaussian[1], peak);
    EXPECT_NEAR(gaussian[0], peak * std::exp(-0.5), 1e-15);
    EXPECT_DOUBLE_EQ(gaussian[0], gaussian[2]);
}

TEST(CalPdos, GaussianIntegratesToKWeightIncludingEmptyStates)
{
    std::vector<double> gaussian(2001);
    ModuleIO::cal_pdos_gaussian(gaussian, 10.0, 0.0, 0.01, 0.7, 0.125);
    double integral = 0.0;
    for (const double value : gaussian) { integral += value * 0.01; }
    EXPECT_NEAR(integral, 0.125, 1e-14);
}

TEST(CalPdos, RejectsZeroNegativeAndNonfiniteWidth)
{
    std::vector<double> gaussian(3);
    const std::vector<double> invalid = {0.0, -0.1, std::numeric_limits<double>::quiet_NaN(),
                                        std::numeric_limits<double>::infinity()};
    for (const double sigma : invalid)
    {
        EXPECT_THROW(ModuleIO::cal_pdos_gaussian(gaussian, 0.0, -1.0, 0.1, sigma, 1.0),
                     std::invalid_argument);
    }
}
