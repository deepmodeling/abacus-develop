#include "source_pw/module_dfpt/dfpt_convergence.h"
#include "gtest/gtest.h"

TEST(DFPTConvergence, ZeroOutputIsAFiniteUnconvergedIterate)
{
    EXPECT_DOUBLE_EQ(ModuleDFPT::response_relative_residual(0.0, 0.0), 0.0);
    // A zero output from a nonzero input has defect == ||input||; the
    // input-normalized residual is 1 and the iterate keeps iterating.
    EXPECT_DOUBLE_EQ(ModuleDFPT::response_relative_residual(1.0, 0.0), 1.0);
    EXPECT_DOUBLE_EQ(ModuleDFPT::response_relative_residual(1.0, 4.0), 0.5);
}

TEST(DFPTConvergence, AlternatingSignMapKeepsIterating)
{
    // F(x) = 1 - 2x with plain beta = 1/2 and x0 = 0 produces a zero
    // output on step two although the mixed map T(x) = 1/2 - x/2
    // contracts toward 1/3. The outer loop must continue on the finite
    // zero-output iterate instead of exiting as non-finite, and must
    // converge on the mixed map within a modest budget.
    const double beta = 0.5;
    double x = 0.0;           // input
    double y = 1.0 - 2.0 * x; // output
    bool saw_zero_output = false;
    bool exited_as_nonfinite = false;
    double residual = 0.0;
    for (int iter = 0; iter < 200; ++iter)
    {
        const double defect_squared = (y - x) * (y - x);
        const double output_squared = y * y;
        residual = ModuleDFPT::response_relative_residual(defect_squared, output_squared);
        if (!std::isfinite(residual))
        {
            exited_as_nonfinite = true;
            break;
        }
        if (output_squared == 0.0)
        {
            saw_zero_output = true;
        }
        if (residual < 1e-12)
        {
            break;
        }
        x = beta * y + (1.0 - beta) * x; // plain mixing
        y = 1.0 - 2.0 * x;
    }
    EXPECT_FALSE(exited_as_nonfinite);
    EXPECT_TRUE(saw_zero_output);
    EXPECT_LT(residual, 1e-12);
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
