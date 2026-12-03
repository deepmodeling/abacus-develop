#include "source_pw/module_dfpt/dfpt_convergence.h"
#include "gtest/gtest.h"

TEST(DFPTConvergence, ZeroOutputRequiresZeroDefect)
{
    EXPECT_DOUBLE_EQ(ModuleDFPT::response_relative_residual(0.0, 0.0), 0.0);
    EXPECT_TRUE(std::isinf(ModuleDFPT::response_relative_residual(1.0, 0.0)));
    EXPECT_DOUBLE_EQ(ModuleDFPT::response_relative_residual(1.0, 4.0), 0.5);
}

TEST(DFPTConvergence, InvalidNormsCannotConverge)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (const double invalid : {nan, inf, -1.0})
    {
        EXPECT_TRUE(std::isinf(ModuleDFPT::response_relative_residual(invalid, 1.0)));
        EXPECT_TRUE(std::isinf(ModuleDFPT::response_relative_residual(1.0, invalid)));
    }
}
