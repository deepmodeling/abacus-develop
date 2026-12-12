#include "dfpt_response_fixture.h"

#include <iostream>

namespace ModuleDFPT
{
TEST_F(DFPTResponseTest, DisplacementConvergesAndCachesAResponse)
{
    const double residual = impl().solve_displacement(0, 0, 0);
    EXPECT_LT(residual, 1e-6);
    EXPECT_FALSE(data().get_vsc_r(0, 0).empty());
    EXPECT_FALSE(data().get_dpsi_disp(0, 0).empty());
}

TEST_F(DFPTResponseTest, JointDisplacementPassConvergesThroughTheRealDispatch)
{
    prepare_joint_response();
    const double residual = run_displacement_pass();
    EXPECT_LT(residual, 1e-6);
    EXPECT_TRUE(data().get_converged(0, 0));
}

TEST_F(DFPTResponseTest, JointDisplacementPassRejectsOuterBudgetExhaustion)
{
    prepare_joint_response();
    driver_.set_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            run_displacement_pass();
        },
        exited_with_failure, "joint response did not converge");
}

TEST_F(DFPTResponseTest, JointDisplacementPassRejectsInnerFailure)
{
    prepare_joint_response();
    driver_.set_lin_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            run_displacement_pass();
        },
        exited_with_failure, "stage=displacement_inner");
}

TEST_F(DFPTResponseTest, DisplacementRejectsInnerFailureEvenWithALooseOuterThreshold)
{
    driver_.set_lin_max_iter(1);
    driver_.set_conv_thr(2.0);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            impl().solve_displacement(0, 0, 0);
        },
        exited_with_failure, "stage=displacement_inner");
}

TEST_F(DFPTResponseTest, DisplacementRejectsOuterBudgetExhaustion)
{
    driver_.set_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            impl().solve_displacement(0, 0, 0);
        },
        exited_with_failure, "stage=displacement q_index=0");
}

TEST_F(DFPTResponseTest, PublicRunRejectsTheFirstUnqualifiedResponse)
{
    driver_.set_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            driver_.run();
        },
        exited_with_failure, "stage=displacement q_index=0");
}

TEST_F(DFPTResponseTest, FiniteQConvergesWithAdequateBudgets)
{
    impl().build_occ_kq(1);
    EXPECT_LT(impl().solve_displacement(1, 0, 0), 1e-6);
    ASSERT_FALSE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_EQ(data().get_dpsi_disp(0, 0).at(0).at(0), data().get_dpsi(1, 0, 0));
}

TEST_F(DFPTResponseTest, FiniteQRejectsInnerFailure)
{
    impl().build_occ_kq(1);
    driver_.set_lin_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            impl().solve_displacement(1, 0, 0);
        },
        exited_with_failure, "stage=displacement_inner q_index=1");
}

TEST_F(DFPTResponseTest, FiniteQRejectsOuterBudgetExhaustion)
{
    impl().build_occ_kq(1);
    driver_.set_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            impl().solve_displacement(1, 0, 0);
        },
        exited_with_failure, "stage=displacement q_index=1");
}
} // namespace ModuleDFPT
