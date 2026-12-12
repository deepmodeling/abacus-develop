#include "dfpt_response_fixture.h"

#include <iostream>

namespace ModuleDFPT
{
TEST_F(DFPTResponseTest, PositionAndElectricFieldConvergeWithAdequateBudgets)
{
    impl().solve_pos_resp(0);
    ASSERT_FALSE(data().get_pos_resp(0).empty());
    impl().solve_efield_resp(0);
    EXPECT_FALSE(data().get_dpsi_efield(0).empty());
    EXPECT_FALSE(data().get_dpsi_efield(1).empty());
    EXPECT_FALSE(data().get_dpsi_efield(2).empty());
}

TEST_F(DFPTResponseTest, PositionRejectsAnUnqualifiedInnerSolve)
{
    driver_.set_lin_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            impl().solve_pos_resp(0);
        },
        exited_with_failure, "stage=position");
}

TEST_F(DFPTResponseTest, ElectricFieldRejectsAnUnqualifiedInnerSolve)
{
    impl().solve_pos_resp(0);
    driver_.set_lin_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            impl().solve_efield_resp(0);
        },
        exited_with_failure, "stage=efield_inner");
}

TEST_F(DFPTResponseTest, ElectricFieldRejectsOuterBudgetExhaustion)
{
    impl().solve_pos_resp(0);
    driver_.set_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            impl().solve_efield_resp(0);
        },
        exited_with_failure, "stage=efield q_index=0");
}

TEST_F(DFPTResponseTest, JointElectricFieldConvergesWithAdequateBudgets)
{
    impl().solve_pos_resp(0);
    prepare_joint_response();
    const double residual = run_field_orbit();
    EXPECT_LT(residual, 1e-6);
}

TEST_F(DFPTResponseTest, JointElectricFieldRejectsOuterBudgetExhaustion)
{
    impl().solve_pos_resp(0);
    prepare_joint_response();
    driver_.set_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            run_field_orbit();
        },
        exited_with_failure, "joint response did not converge");
}
} // namespace ModuleDFPT
