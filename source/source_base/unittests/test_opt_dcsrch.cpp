#include "source_base/opt_dcsrch.h"

#include <cmath>
#include <string>

#include "gtest/gtest.h"

namespace
{

void evaluate_quartic(const double alpha, double& f, double& g)
{
    const double shifted = alpha - 1.5;
    const double sq = shifted * shifted;
    f = sq * sq;
    g = 4.0 * shifted * sq;
}

void evaluate_more_thuente_phi1(const double alpha, const double beta, double& f, double& g)
{
    const double denom = alpha * alpha + beta;
    f = -alpha / denom;
    const double numer = alpha * alpha - beta;
    const double denom_sq = denom * denom;
    g = numer / denom_sq;
}

void evaluate_inflection_quartic(const double alpha, double& f, double& g)
{
    const double a2 = alpha * alpha;
    const double a3 = a2 * alpha;
    const double a4 = a2 * a2;
    f = -alpha - 0.5 * a3 + 0.25 * a4;
    g = -1.0 - 1.5 * a2 + a3;
}

void evaluate_shallow_armijo_trap(const double alpha, double& f, double& g)
{
    // f(0) = 0, f'(0) = -1, f(1) = -0.05 < f(0) yet > -0.2*1 when ftol = 0.2.
    f = -alpha + 0.95 * alpha * alpha;
    g = -1.0 + 1.9 * alpha;
}

} // namespace

TEST(OptDCsrch, ConvergenceAndRestart)
{
    ModuleBase::Opt_DCsrch search;
    search.set_paras();
    std::string task;
    for (int run = 0; run < 2; ++run)
    {
        double f = 1.0;
        double g = -2.0;
        double step = 1.0;
        task = "START";
        search.dcSrch(f, g, step, task);
        ASSERT_EQ(task, "FG");
        EXPECT_EQ(task.size(), 2u);
        f = (step - 1.0) * (step - 1.0);
        g = 2.0 * (step - 1.0);
        search.dcSrch(f, g, step, task);
        EXPECT_EQ(task, "CONVERGENCE");
        EXPECT_EQ(task.size(), 11u);
        EXPECT_DOUBLE_EQ(step, 1.0);
    }
}

TEST(OptDCsrch, ErrorReplacesStatus)
{
    ModuleBase::Opt_DCsrch search;
    search.set_paras();
    double f = 1.0;
    double g = 1.0;
    double step = 1.0;
    std::string task = "START";
    search.dcSrch(f, g, step, task);
    const std::string expected_error = "ERROR: INITIAL G .GE. ZERO";
    EXPECT_EQ(task, expected_error);
    EXPECT_EQ(task.size(), expected_error.size());

    task = "START";
    g = -2.0;
    search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "FG");
    EXPECT_EQ(task.size(), 2u);
}

TEST(OptDCsrch, WarningAtMaximumStep)
{
    ModuleBase::Opt_DCsrch search;
    search.set_paras(1e-4, 0.2, 1e-12, 0.0, 0.1);
    double f = 1.0;
    double g = -2.0;
    double step = 0.1;
    std::string task = "START";
    search.dcSrch(f, g, step, task);
    ASSERT_EQ(task, "FG");
    f = (step - 1.0) * (step - 1.0);
    g = 2.0 * (step - 1.0);
    search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "WARNING: STP = STPMAX");
    EXPECT_DOUBLE_EQ(step, 0.1);
}

TEST(OptDCsrch, AllInvalidInputsReturnExpectedError)
{
    ModuleBase::Opt_DCsrch search;
    double f = 0.0;
    double g = -1.0;
    double step = 0.5;
    std::string task;

    search.set_paras(1e-4, 0.2, 1e-12, 0.2, 2.0);
    step = 0.1;
    task = "START";
    search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "ERROR: STP .LT. STPMIN");

    step = 2.5;
    task = "START";
    search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "ERROR: STP .GT. STPMAX");

    step = 0.5;
    g = 0.0;
    task = "START";
    search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "ERROR: INITIAL G .GE. ZERO");

    g = -1.0;
    search.set_paras(-1e-4, 0.2, 1e-12, 0.0, 2.0);
    task = "START";
    search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "ERROR: FTOL .LT. ZERO");

    search.set_paras(1e-4, -0.2, 1e-12, 0.0, 2.0);
    task = "START";
    search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "ERROR: GTOL .LT. ZERO");

    search.set_paras(1e-4, 0.2, -1e-12, 0.0, 2.0);
    task = "START";
    search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "ERROR: XTOL .LT. ZERO");

    search.set_paras(1e-4, 0.2, 1e-12, -0.1, 2.0);
    task = "START";
    search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "ERROR: STPMIN .LT. ZERO");

    search.set_paras(1e-4, 0.2, 1e-12, 2.0, 1.0);
    step = 1.5;
    task = "START";
    search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "ERROR: STPMAX .LT. STPMIN");
}

TEST(OptDCsrch, QuarticOvershootAndBracketConvergence)
{
    const double ftol = 1e-4;
    const double gtol = 1e-2;
    ModuleBase::Opt_DCsrch search;
    search.set_paras(ftol, gtol, 1e-12, 0.0, 10.0);

    double f0 = 0.0;
    double g0 = 0.0;
    evaluate_quartic(0.0, f0, g0);

    double f = f0;
    double g = g0;
    double step = 4.0;
    std::string task = "START";

    int iter = 0;
    while (iter < 50)
    {
        search.dcSrch(f, g, step, task);
        if (task == "FG")
        {
            evaluate_quartic(step, f, g);
            ++iter;
            continue;
        }
        break;
    }

    EXPECT_EQ(task, "CONVERGENCE");
    const double armijo_rhs = f0 + step * ftol * g0;
    EXPECT_LE(f, armijo_rhs);
    const double abs_g = std::abs(g);
    const double curv_rhs = gtol * (-g0);
    EXPECT_LE(abs_g, curv_rhs);
    EXPECT_NEAR(step, 1.5, 0.5);
}

TEST(OptDCsrch, MoreThuentePhi1ExtrapolationAndInterpolation)
{
    const double beta = 2.0;
    const double ftol = 1e-3;
    const double gtol = 1e-3;
    ModuleBase::Opt_DCsrch search;
    search.set_paras(ftol, gtol, 1e-12, 0.0, 20.0);

    double f0 = 0.0;
    double g0 = 0.0;
    evaluate_more_thuente_phi1(0.0, beta, f0, g0);

    double f = f0;
    double g = g0;
    double step = 0.2;
    std::string task = "START";

    int iter = 0;
    while (iter < 50)
    {
        search.dcSrch(f, g, step, task);
        if (task == "FG")
        {
            evaluate_more_thuente_phi1(step, beta, f, g);
            ++iter;
            continue;
        }
        break;
    }

    EXPECT_EQ(task, "CONVERGENCE");
    const double armijo_rhs = f0 + step * ftol * g0;
    EXPECT_LE(f, armijo_rhs);
    const double abs_g = std::abs(g);
    const double curv_rhs = gtol * (-g0);
    EXPECT_LE(abs_g, curv_rhs);
    const double exact_minimizer = std::sqrt(beta);
    EXPECT_NEAR(step, exact_minimizer, 1e-2);
}

TEST(OptDCsrch, NonDecreasingSlopeMagnitudeCase4)
{
    const double ftol = 1e-4;
    const double gtol = 1e-3;
    ModuleBase::Opt_DCsrch search;
    search.set_paras(ftol, gtol, 1e-12, 0.0, 10.0);

    double f0 = 0.0;
    double g0 = 0.0;
    evaluate_inflection_quartic(0.0, f0, g0);

    double f = f0;
    double g = g0;
    double step = 0.5;
    std::string task = "START";

    int iter = 0;
    while (iter < 50)
    {
        search.dcSrch(f, g, step, task);
        if (task == "FG")
        {
            evaluate_inflection_quartic(step, f, g);
            ++iter;
            continue;
        }
        break;
    }

    EXPECT_EQ(task, "CONVERGENCE");
    const double armijo_rhs = f0 + step * ftol * g0;
    EXPECT_LE(f, armijo_rhs);
    const double abs_g = std::abs(g);
    const double curv_rhs = gtol * (-g0);
    EXPECT_LE(abs_g, curv_rhs);
}

TEST(OptDCsrch, StageOneModifiedFunctionEnforcesArmijoAndCopySafety)
{
    const double ftol = 0.2;
    const double gtol = 0.3;
    ModuleBase::Opt_DCsrch search;
    search.set_paras(ftol, gtol, 1e-12, 0.0, 5.0);

    double f0 = 0.0;
    double g0 = 0.0;
    evaluate_shallow_armijo_trap(0.0, f0, g0);

    double f = f0;
    double g = g0;
    double step = 1.0;
    std::string task = "START";
    search.dcSrch(f, g, step, task);
    ASSERT_EQ(task, "FG");

    // First evaluation violates Armijo while decreasing f, triggering Stage 1 psi
    // interpolation (exact psi minimizer 8/19, distinct from raw-f minimizer 10/19).
    evaluate_shallow_armijo_trap(step, f, g);
    search.dcSrch(f, g, step, task);
    ASSERT_EQ(task, "FG");
    const double expected_psi_step = 8.0 / 19.0;
    EXPECT_NEAR(step, expected_psi_step, 1e-12);

    // Copy active bracketed search state mid-run to verify value semantics.
    ModuleBase::Opt_DCsrch copied_search(search);
    ModuleBase::Opt_DCsrch assigned_search;
    assigned_search = copied_search;

    double f_copy = f;
    double g_copy = g;
    double step_copy = step;
    std::string task_copy = task;

    for (int iter = 0; iter < 30 && task == "FG"; ++iter)
    {
        evaluate_shallow_armijo_trap(step, f, g);
        search.dcSrch(f, g, step, task);
    }
    for (int iter = 0; iter < 30 && task_copy == "FG"; ++iter)
    {
        evaluate_shallow_armijo_trap(step_copy, f_copy, g_copy);
        assigned_search.dcSrch(f_copy, g_copy, step_copy, task_copy);
    }

    EXPECT_EQ(task, "CONVERGENCE");
    EXPECT_EQ(task_copy, "CONVERGENCE");
    EXPECT_DOUBLE_EQ(step, step_copy);
    EXPECT_NEAR(step, expected_psi_step, 1e-12);
    const double armijo_rhs = f0 + step * ftol * g0;
    EXPECT_LE(f, armijo_rhs);
    const double abs_g = std::abs(g);
    const double curv_rhs = gtol * (-g0);
    EXPECT_LE(abs_g, curv_rhs);
}

TEST(OptDCsrch, WarningAtMinimumStepAndXtol)
{
    // 1. Minimum step warning when even stpmin violates Armijo.
    ModuleBase::Opt_DCsrch min_search;
    min_search.set_paras(1e-2, 0.1, 1e-12, 0.5, 2.0);
    double f = 0.0;
    double g = -1.0;
    double step = 0.5;
    std::string task = "START";
    min_search.dcSrch(f, g, step, task);
    ASSERT_EQ(task, "FG");
    f = 1.0;
    g = 2.0;
    min_search.dcSrch(f, g, step, task);
    EXPECT_EQ(task, "WARNING: STP = STPMIN");
    EXPECT_DOUBLE_EQ(step, 0.5);

    // 2. XTOL warning on a V-shaped absolute-value function |alpha - 1| - 1
    // where |g| == 1 everywhere so |g| <= gtol * |g0| (0.1) is unreachable.
    ModuleBase::Opt_DCsrch xtol_search;
    xtol_search.set_paras(1e-4, 0.1, 1e-6, 0.0, 5.0);
    f = 0.0;
    g = -1.0;
    step = 2.0;
    task = "START";
    for (int iter = 0; iter < 100; ++iter)
    {
        xtol_search.dcSrch(f, g, step, task);
        if (task == "FG")
        {
            const double diff = step - 1.0;
            f = std::abs(diff) - 1.0;
            g = (diff >= 0.0) ? 1.0 : -1.0;
            continue;
        }
        break;
    }
    EXPECT_EQ(task, "WARNING: XTOL TEST SATISFIED");
    EXPECT_NEAR(step, 1.0, 1e-5);
}
