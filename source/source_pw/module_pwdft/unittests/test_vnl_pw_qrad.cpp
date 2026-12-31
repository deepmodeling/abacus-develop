#include "source_base/parallel_cell.h"
#include "source_base/parallel_comm.h"
#include "source_pw/module_pwdft/vnl_pw_qrad.h"

#include <cmath>
#include <gtest/gtest.h>

TEST(UsppRadial, PoolRejectsOneOutOfRangePartition)
{
    ModuleBase::CommunicationDomain pool;
#ifdef __MPI
    pool.initialize(POOL_WORLD);
#endif
    std::vector<double> lengths;
    if (pool.rank() == 0)
    {
        lengths.push_back(9.989);
    }
    EXPECT_TRUE(pw::uspp::radial_table_covers_pool(1002, 0.01, lengths));
    if (pool.rank() == 0)
    {
        lengths.push_back(9.99);
    }
    // All peers, including those with no plane waves, must see the error.
    EXPECT_FALSE(pw::uspp::radial_table_covers_pool(1002, 0.01, lengths));
    EXPECT_TRUE(pw::uspp::radial_table_covers_pool(1003, 0.01, lengths));
}

TEST(UsppRadial, PackedIndicesAreSymmetric)
{
    const int expected[3][3] = {{0, 1, 3}, {1, 2, 4}, {3, 4, 5}};
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            EXPECT_EQ(pw::uspp::radial_pair(i, j), expected[i][j]);
        }
    }
}

TEST(UsppRadial, CubicValueAndPhysicalDerivative)
{
    const double step = 0.25;
    double samples[8];
    for (int k = 0; k < 8; ++k)
    {
        const double q = k * step;
        samples[k] = 3.0 - 2.0 * q + q * q - 4.0 * q * q * q;
    }
    // Includes a knot, the origin, and the final valid four-point stencil.
    for (double q : {0.0, 0.175, 0.5, 0.92, 1.19})
    {
        const pw::uspp::RadialSample sample = pw::uspp::interpolate(samples, 8, step, q);
        const double expected = 3.0 - 2.0 * q + q * q - 4.0 * q * q * q;
        const double slope = -2.0 + 2.0 * q - 12.0 * q * q;
        EXPECT_NEAR(sample.value, expected, 1e-14);
        EXPECT_NEAR(sample.slope, slope, 1e-14);
    }
}

TEST(UsppRadial, SlopeMatchesFiniteDifferenceOnNonPolynomialTable)
{
    const double samples[] = {0.1, 0.02, -0.23, 0.78, 1.23, 0.15, -0.01};
    const double delta = 1e-6;
    for (double q : {0.03, 0.11, 0.26, 0.37})
    {
        const double left = q - delta;
        const double right = q + delta;
        const double lower = pw::uspp::interpolate(samples, 7, 0.1, left).value;
        const double upper = pw::uspp::interpolate(samples, 7, 0.1, right).value;
        const double slope = pw::uspp::interpolate(samples, 7, 0.1, q).slope;
        const double finite_difference = (upper - lower) / (2.0 * delta);
        EXPECT_NEAR(slope, finite_difference, 3e-9);
    }
}
