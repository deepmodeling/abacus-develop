#include "source_hsolver/module_linalg/orthonormal.h"

#include <gtest/gtest.h>
#include <limits>

namespace
{
using Complex = std::complex<double>;

TEST(WeightedLowdin, EqualOccupationsGiveSymmetricLowdin)
{
    const std::vector<Complex> gram{1.0, {0, -0.5}, {0, 0.5}, 1.25};
    std::vector<Complex> expected;
    std::vector<Complex> result;
    ASSERT_TRUE(hsolver::orth_transform(gram, 2, hsolver::OrthMethod::lowdin, &expected));
    ASSERT_TRUE(hsolver::weighted_lowdin(gram, {0.25, 0.25}, result));
    EXPECT_EQ(result, expected);
    ASSERT_TRUE(hsolver::weighted_lowdin(gram, {1.0, 2e-12}, result));
    EXPECT_NEAR(std::abs(result[1]), 1e-12, 2e-15);
    std::vector<Complex> scaled;
    ASSERT_TRUE(hsolver::weighted_lowdin(gram, {0.25, 0.5e-12}, scaled));
    EXPECT_EQ(result, scaled);
}

TEST(WeightedLowdin, RejectsBadMetricOrWeights)
{
    std::vector<Complex> result;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(hsolver::weighted_lowdin({1.0}, {0.0}, result));
    EXPECT_FALSE(hsolver::weighted_lowdin({1.0}, {nan}, result));
    EXPECT_FALSE(hsolver::weighted_lowdin({nan}, {0.5}, result));
    EXPECT_FALSE(hsolver::weighted_lowdin({1.0, 1.0, 1.0, 1.0}, {1.0, 0.2}, result));
    EXPECT_FALSE(hsolver::weighted_lowdin({1.0, 0.0, 0.0, 1e-13}, {1.0, 0.2}, result));
}
} // namespace
