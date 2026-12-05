#include "source_pw/module_dfpt/dfpt_stern.h"
#include "gtest/gtest.h"
#include <cmath>
#include <iostream>
#include <limits>

namespace
{
class StatusOperator : public ModuleDFPT::DFPT_Stern::LinearOperator
{
  public:
    StatusOperator(int dimension, double first, double second) : dimension_(dimension), first_(first), second_(second)
    {
    }
    int dimension() const override { return dimension_; }
    void apply(const std::complex<double> *x, std::complex<double> *y) const override
    {
        for (int i = 0; i < dimension_; ++i)
        {
            const double coefficient = i == 0 ? first_ : second_;
            y[i] = coefficient * x[i];
        }
    }

  private:
    int dimension_;
    double first_;
    double second_;
};
using Status = ModuleDFPT::DFPT_Stern::Status;
} // namespace

TEST(DFPTSternStatus, SuccessOnFinalAllowedIteration)
{
    StatusOperator op(2, 2.0, 2.0);
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution;
    const std::vector<std::complex<double>> rhs{1.0, 2.0};
    const ModuleDFPT::DFPT_Stern::Result r = solver.solve_report(op, {}, rhs, 1, 1e-12, solution);
    EXPECT_EQ(r.status, Status::Converged);
    EXPECT_EQ(r.iterations, 1);
    EXPECT_DOUBLE_EQ(r.residual, 0.0);
    ASSERT_EQ(solution.size(), 2u);
    EXPECT_DOUBLE_EQ(solution[0].real(), 0.5);
    EXPECT_DOUBLE_EQ(solution[1].real(), 1.0);
}

TEST(DFPTSternStatus, IterationLimitReportsTrueResidual)
{
    StatusOperator op(2, 1.0, 4.0);
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution;
    const std::vector<std::complex<double>> rhs{1.0, 1.0};
    const ModuleDFPT::DFPT_Stern::Result r = solver.solve_report(op, {}, rhs, 1, 1e-12, solution);
    EXPECT_EQ(r.status, Status::IterationLimit);
    EXPECT_EQ(r.iterations, 1);
    EXPECT_TRUE(r.residual_available);
    EXPECT_NEAR(r.residual, 0.6, 1e-14);
}

TEST(DFPTSternStatus, HomogeneousProjectionIsLegitimateZeroStepSuccess)
{
    StatusOperator op(2, 1.0, 4.0);
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution;
    const std::vector<std::vector<std::complex<double>>> occupied{{1.0, 0.0}};
    const std::vector<std::complex<double>> rhs{2.0, 0.0};
    const ModuleDFPT::DFPT_Stern::Result r = solver.solve_report(op, occupied, rhs, 1, 1e-12, solution);
    EXPECT_EQ(r.status, Status::Converged);
    EXPECT_EQ(r.iterations, 0);
    EXPECT_TRUE(r.residual_available);
    EXPECT_DOUBLE_EQ(r.residual, 0.0);
}

TEST(DFPTSternStatus, RejectsDimensionsAndEffectiveParametersBeforeAllocation)
{
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution{42.0};
    const std::vector<std::complex<double>> rhs{1.0, 1.0};
    for (const int dimension : {-1, 0, 3})
    {
        StatusOperator op(dimension, 1.0, 2.0);
        const ModuleDFPT::DFPT_Stern::Result r = solver.solve_report(op, {}, rhs, 1, 1e-8, solution);
        EXPECT_EQ(r.status, Status::InvalidInput);
        EXPECT_FALSE(r.residual_available);
        EXPECT_TRUE(solution.empty());
    }
    StatusOperator op(2, 1.0, 2.0);
    EXPECT_EQ(solver.solve_report(op, {}, rhs, 0, 1e-8, solution).status, Status::InvalidInput);
    for (const double threshold : {0.0, -1.0, std::numeric_limits<double>::infinity()})
    {
        EXPECT_EQ(solver.solve_report(op, {}, rhs, 2, threshold, solution).status, Status::InvalidInput);
    }
    const std::vector<std::vector<std::complex<double>>> wrong{{1.0}};
    EXPECT_EQ(solver.solve_report(op, wrong, rhs, 2, 1e-8, solution).status, Status::InvalidInput);
}

TEST(DFPTSternStatus, DistinguishesBreakdownAndNonFinite)
{
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution;
    const std::vector<std::complex<double>> rhs{1.0, 1.0};
    StatusOperator negative(2, -1.0, -1.0);
    const ModuleDFPT::DFPT_Stern::Result broken = solver.solve_report(negative, {}, rhs, 2, 1e-8, solution);
    EXPECT_EQ(broken.status, Status::Breakdown);
    EXPECT_DOUBLE_EQ(broken.residual, 1.0);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    StatusOperator invalid(2, nan, 1.0);
    EXPECT_EQ(solver.solve_report(invalid, {}, rhs, 2, 1e-8, solution).status, Status::NonFinite);
    StatusOperator normal(2, 1.0, 2.0);
    const std::vector<std::complex<double>> bad_rhs{nan, 1.0};
    EXPECT_EQ(solver.solve_report(normal, {}, bad_rhs, 2, 1e-8, solution).status, Status::NonFinite);
}

TEST(DFPTSternStatus, AdapterCannotLoseFailureStatus)
{
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            StatusOperator op(2, 1.0, 4.0);
            ModuleDFPT::DFPT_Stern solver;
            std::vector<std::complex<double>> solution;
            double residual = 0.0;
            const std::vector<std::complex<double>> rhs(2, 1.0);
            solver.solve(op, {}, rhs, 1, 1e-12, solution, residual);
        },
        ::testing::ExitedWithCode(1), "reason=IterationLimit");
}

TEST(DFPTSternStatus, SquaredNormUnderflowIsNotHomogeneousSuccess)
{
    StatusOperator op(2, 1.0, 1.0);
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution;
    const std::vector<std::complex<double>> rhs{1e-200, 0.0};
    const ModuleDFPT::DFPT_Stern::Result result = solver.solve_report(op, {}, rhs, 1, 1e-8, solution);
    EXPECT_EQ(result.status, Status::Breakdown);
    EXPECT_DOUBLE_EQ(result.residual, 1.0);
}
