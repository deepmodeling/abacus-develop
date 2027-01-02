#include "dfpt_test_tool.h"
#include "source_pw/module_dfpt/dfpt_pw_impl.h"

namespace ModuleDFPT
{
TEST_F(DFPTResponseTest, PositionAndElectricFieldConvergeWithAdequateBudgets)
{
    ASSERT_TRUE(impl().solve_pos_resp(0).ok);
    ASSERT_FALSE(data().get_pos_resp(0).empty());
    ASSERT_TRUE(impl().solve_efield_resp(0).ok);
    EXPECT_FALSE(data().get_dpsi_efield(0).empty());
    EXPECT_FALSE(data().get_dpsi_efield(1).empty());
    EXPECT_FALSE(data().get_dpsi_efield(2).empty());
}

TEST_F(DFPTResponseTest, PositionRejectsAnUnqualifiedInnerSolve)
{
    driver_.set_lin_max_iter(1);
    const DFPT_PW::ResponseResult result = impl().solve_pos_resp(0);
    expect_failure(result, "stage=position");
    EXPECT_TRUE(data().get_pos_resp(0).empty());
}

TEST_F(DFPTResponseTest, ElectricFieldRejectsAnUnqualifiedInnerSolve)
{
    ASSERT_TRUE(impl().solve_pos_resp(0).ok);
    driver_.set_lin_max_iter(1);
    const DFPT_PW::ResponseResult result = impl().solve_efield_resp(0);
    expect_failure(result, "stage=efield_inner");
    EXPECT_TRUE(data().get_dpsi_efield(0).empty());
}

TEST_F(DFPTResponseTest, ElectricFieldRejectsOuterBudgetExhaustion)
{
    ASSERT_TRUE(impl().solve_pos_resp(0).ok);
    const int one_step = 1;
    const int gamma_q = 0;
    data().set_max_iter(one_step);
    const DFPT_PW::ResponseResult result = impl().solve_efield_resp(gamma_q);
    expect_failure(result, "stage=efield q_index=0");
    EXPECT_TRUE(data().get_dpsi_efield(0).empty());
}

TEST_F(DFPTResponseTest, JointElectricFieldConvergesWithAdequateBudgets)
{
    ASSERT_TRUE(impl().solve_pos_resp(0).ok);
    prepare_joint_response();
    testing::internal::CaptureStdout();
    const DFPT_PW::ResponseResult result = run_gamma_field();
    const std::string trace = testing::internal::GetCapturedStdout();
    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_NE(trace.find("DFPT efield orbit iter=1 residual="), std::string::npos);
    EXPECT_LT(result.residual, 1e-6);
}

TEST_F(DFPTResponseTest, JointElectricFieldRejectsOuterBudgetExhaustion)
{
    ASSERT_TRUE(impl().solve_pos_resp(0).ok);
    prepare_joint_response();
    driver_.set_max_iter(1);
    const DFPT_PW::ResponseResult result = run_gamma_field();
    expect_failure(result, "joint response did not converge");
    EXPECT_TRUE(data().get_dpsi_efield(0).empty());
}
TEST_F(DFPTResponseTest, MissingPositionLegBlocksElectricField)
{
    const DFPT_PW::ResponseResult result = impl().solve_efield_resp(0);
    expect_failure(result, "Missing position-response legs");
    EXPECT_TRUE(data().get_dpsi_efield(0).empty());
}

TEST_F(DFPTResponseTest, PositionFailureStopsBeforeDielectricAndDisplacements)
{
    driver_.set_compute_q0(true);
    driver_.set_lin_max_iter(1);
    const DFPT_PW::ResponseResult result = driver_.run_report();
    expect_failure(result, "stage=position");
    EXPECT_TRUE(data().get_pos_resp(0).empty());
    EXPECT_TRUE(data().get_dpsi_efield(0).empty());
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_EQ(data().get_current_iter(0, 0), 0);
    EXPECT_FALSE(driver_.verify_response_qualification().ok);
}
} // namespace ModuleDFPT
