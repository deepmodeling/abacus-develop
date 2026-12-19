#include "dfpt_test_tool.h"
#include "source_pw/module_dfpt/dfpt_pw_impl.h"

#include <iostream>

namespace ModuleDFPT
{
TEST_F(DFPTResponseTest, DisplacementConvergesAndCachesAResponse)
{
    const DFPT_PW::ResponseResult result = impl().solve_displacement(0, 0, 0);
    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_LT(result.residual, 1e-6);
    EXPECT_FALSE(data().get_vsc_r(0, 0).empty());
    EXPECT_FALSE(data().get_dpsi_disp(0, 0).empty());
}

TEST_F(DFPTResponseTest, JointDisplacementPassConvergesThroughTheRealDispatch)
{
    prepare_joint_response();
    testing::internal::CaptureStdout();
    const DFPT_PW::ResponseResult result = run_displacement_pass();
    const std::string trace = testing::internal::GetCapturedStdout();
    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_NE(trace.find("DFPT displacement orbit iter=1 residual="), std::string::npos);
    EXPECT_LT(result.residual, 1e-6);
    EXPECT_TRUE(data().get_converged(0, 0));
}

TEST_F(DFPTResponseTest, JointDisplacementPassRejectsOuterBudgetExhaustion)
{
    prepare_joint_response();
    driver_.set_max_iter(1);
    const DFPT_PW::ResponseResult result = run_displacement_pass();
    expect_failure(result, "joint response did not converge");
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_TRUE(data().get_vsc_r(0, 0).empty());
}

TEST_F(DFPTResponseTest, JointDisplacementPassRejectsInnerFailure)
{
    prepare_joint_response();
    driver_.set_lin_max_iter(1);
    const DFPT_PW::ResponseResult result = run_displacement_pass();
    expect_failure(result, "stage=displacement_inner");
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_TRUE(data().get_vsc_r(0, 0).empty());
}

TEST_F(DFPTResponseTest, DisplacementRejectsInnerFailureEvenWithALooseOuterThreshold)
{
    driver_.set_lin_max_iter(1);
    driver_.set_conv_thr(2.0);
    const DFPT_PW::ResponseResult result = impl().solve_displacement(0, 0, 0);
    expect_failure(result, "stage=displacement_inner");
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_TRUE(data().get_vsc_r(0, 0).empty());
}

TEST_F(DFPTResponseTest, DisplacementRejectsOuterBudgetExhaustion)
{
    driver_.set_max_iter(1);
    const DFPT_PW::ResponseResult result = impl().solve_displacement(0, 0, 0);
    expect_failure(result, "stage=displacement q_index=0");
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_TRUE(data().get_vsc_r(0, 0).empty());
}

TEST_F(DFPTResponseTest, PublicRunRejectsTheFirstUnqualifiedResponse)
{
    driver_.set_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            driver_.run();
        },
        ::testing::ExitedWithCode(1), "stage=displacement q_index=0");
}

TEST_F(DFPTResponseTest, FiniteQConvergesWithAdequateBudgets)
{
    ASSERT_TRUE(impl().build_occ_kq(1).ok);
    const DFPT_PW::ResponseResult result = impl().solve_displacement(1, 0, 0);
    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_LT(result.residual, 1e-6);
    ASSERT_FALSE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_EQ(data().get_dpsi_disp(0, 0).at(0).at(0), data().get_dpsi(1, 0, 0));
}

TEST_F(DFPTResponseTest, FiniteQRejectsInnerFailure)
{
    ASSERT_TRUE(impl().build_occ_kq(1).ok);
    driver_.set_lin_max_iter(1);
    const DFPT_PW::ResponseResult result = impl().solve_displacement(1, 0, 0);
    expect_failure(result, "stage=displacement_inner q_index=1");
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_TRUE(data().get_vsc_r(0, 0).empty());
}

TEST_F(DFPTResponseTest, FiniteQRejectsOuterBudgetExhaustion)
{
    ASSERT_TRUE(impl().build_occ_kq(1).ok);
    driver_.set_max_iter(1);
    const DFPT_PW::ResponseResult result = impl().solve_displacement(1, 0, 0);
    expect_failure(result, "stage=displacement q_index=1");
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_TRUE(data().get_vsc_r(0, 0).empty());
}
TEST_F(DFPTResponseTest, FailedRunStopsBeforeAssemblyAndTheNextQ)
{
    driver_.set_max_iter(1);
    const DFPT_PW::ResponseResult result = driver_.run_report();
    expect_failure(result, "stage=displacement q_index=0");
    EXPECT_FALSE(data().get_converged(0, 0));
    EXPECT_TRUE(data().get_phon_freq(0).empty());
    EXPECT_EQ(data().get_current_iter(1, 0), 0);
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_FALSE(driver_.verify_response_qualification().ok);
}

TEST_F(DFPTResponseTest, FailedInnerSolveCannotReusePreviouslyVerifiedResults)
{
    set_complete_results();
    driver_.set_lin_max_iter(1);
    const DFPT_PW::ResponseResult result = driver_.run_report();
    expect_failure(result, "stage=displacement_inner");
    EXPECT_FALSE(data().get_converged(1, 0));
    EXPECT_FALSE(driver_.verify_response_qualification().ok);
}
} // namespace ModuleDFPT
