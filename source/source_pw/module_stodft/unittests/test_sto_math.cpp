#include "../sto_math.h"
#include <gtest/gtest.h>

TEST(StochasticDot, DifferentOperandsAndStrides)
{
    const double x[] = {1, 99, 2, 99, -3};
    const double y[] = {4, 88, 88, -5, 88, 88, 6};
    const double result = stochastic_dot<double, base_device::DEVICE_CPU>(3, x, 2, y, 3);
    EXPECT_DOUBLE_EQ(result, -24.0);
    const double contiguous[] = {4, -5, 6};
    const double mixed = stochastic_dot<double, base_device::DEVICE_CPU>(3, x, 2, contiguous, 1);
    EXPECT_DOUBLE_EQ(mixed, result);
}
