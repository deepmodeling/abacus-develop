#include "source_io/module_parameter/parameter.h"
#include "source_relax/bfgs_basic.h"
#include "source_relax/ions_move_basic.h"
#include "source_relax/relax_data.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <algorithm>
/************************************************
 *  unit tests of class BFGS_Basic
 ***********************************************/

class BFGSBasicTest : public ::testing::Test
{
  public:
    int test_relax_method = 0;

  protected:
    void SetUp() override
    {
        // Initialize variables before each test
    }

    void TearDown() override
    {
        // Clean up after each test
    }

    BFGS_Basic bfgs;
};

// Test whether the allocate_basic() function can correctly allocate memory space
TEST_F(BFGSBasicTest, TestAllocate)
{
    Ions_Move_Basic::dim = 4;
    bfgs.allocate_basic_for_testing();

    // Check if allocated vectors are not empty
    EXPECT_EQ(bfgs.get_pos().size(), 4U);
    EXPECT_EQ(bfgs.get_pos_p().size(), 4U);
    EXPECT_EQ(bfgs.get_grad().size(), 4U);
    EXPECT_EQ(bfgs.get_grad_p().size(), 4U);
    EXPECT_EQ(bfgs.get_move().size(), 4U);
    EXPECT_EQ(bfgs.get_move_p().size(), 4U);
}

// Test if a dimension less than or equal to 0 results in an assertion error
TEST_F(BFGSBasicTest, TestAllocateWithZeroDimension)
{
    Ions_Move_Basic::dim = 0;
    ASSERT_DEATH(bfgs.allocate_basic_for_testing(), "");
}

// Test function update_inverse_hessian() assert death
TEST_F(BFGSBasicTest, UpdateInverseHessianDeath)
{
    Ions_Move_Basic::dim = 0;
    double lat0 = 1.0;
    std::ofstream ofs("test_log_update_inverse_hessian_death.log");
    ASSERT_DEATH(bfgs.update_inverse_hessian_for_testing(lat0, ofs), "");
    ofs.close();
    std::remove("test_log_update_inverse_hessian_death.log");
}

// Test function update_inverse_hessian() when sdoty = 0
TEST_F(BFGSBasicTest, UpdateInverseHessianCase1)
{
    Ions_Move_Basic::dim = 3;
    double lat0 = 1.0;
    bfgs.allocate_basic_for_testing();

    std::ofstream ofs("test_log_update_inverse_hessian_case1.log");
    bfgs.update_inverse_hessian_for_testing(lat0, ofs);
    ofs.close();

    std::string expected_output =
        " WARINIG: unexpected behaviour in update_inverse_hessian\n Resetting bfgs history \n";
    std::ifstream ifs("test_log_update_inverse_hessian_case1.log");
    std::string output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("test_log_update_inverse_hessian_case1.log");

    EXPECT_EQ(expected_output, output);
}

// Test function update_inverse_hessian()
TEST_F(BFGSBasicTest, UpdateInverseHessianCase2)
{
    Ions_Move_Basic::dim = 3;
    double lat0 = 1.0;
    bfgs.allocate_basic_for_testing();
    bfgs.get_pos()[0] = 1.0;
    bfgs.get_move_p()[0] = 1.0;
    bfgs.get_grad()[0] = 2.0;

    std::ofstream ofs("test_log_update_inverse_hessian_case2.log");
    bfgs.update_inverse_hessian_for_testing(lat0, ofs);
    ofs.close();

    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 0), 0.5);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 1), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 2), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 0), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 1), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 2), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(2, 0), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(2, 1), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(2, 2), 0.0);
    std::remove("test_log_update_inverse_hessian_case2.log");
}

// Test function check_wolfe_conditions()
TEST_F(BFGSBasicTest, CheckWolfeConditions)
{
    Ions_Move_Basic::dim = 3;
    test_relax_method = 1;
    bfgs.allocate_basic_for_testing();
    bfgs.get_pos()[0] = 2.0;
    bfgs.get_grad()[0] = 2.0;
    bfgs.get_move()[0] = 1.0;
    std::vector<double> etot_info = {10.0, 0.0};

    std::ofstream ofs("test_log_check_wolfe_conditions.log");
    bfgs.check_wolfe_conditions_for_testing(ofs, etot_info);
    ofs.close();

    std::string expected_output =
        "                            etot - etot_p = 10\n                    relax_bfgs_w1 * dot_p = -0\n            "
        "                          dot = 0\n                    relax_bfgs_w2 * dot_p = -0\n                         "
        "   relax_bfgs_w1 = -1\n                            relax_bfgs_w2 = -1\n                                   "
        "wolfe1 = 0\n                                   wolfe2 = 0\n                            etot - etot_p = 10\n "
        "                   relax_bfgs_w1 * dot_p = -0\n                                   wolfe1 = 0\n              "
        "                     wolfe2 = 0\n                wolfe condition satisfied = 0\n";

    std::ifstream ifs("test_log_check_wolfe_conditions.log");
    std::string output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("test_log_check_wolfe_conditions.log");

    EXPECT_EQ(bfgs.get_wolfe_flag(), false);
    EXPECT_EQ(expected_output, output);
}

TEST_F(BFGSBasicTest, StrongWolfeUsesCompleteDisplacement)
{
    Ions_Move_Basic::dim = 3;
    bfgs.allocate_basic_for_testing();
    const double saved_w1 = BFGS_Basic::relax_bfgs_w1;
    const double saved_w2 = BFGS_Basic::relax_bfgs_w2;
    BFGS_Basic::relax_bfgs_w1 = 0.1;
    BFGS_Basic::relax_bfgs_w2 = 0.5;
    bfgs.get_move_p()[0] = 0.25;
    bfgs.get_grad_p()[0] = -2.0;
    bfgs.get_grad()[0] = -0.5;
    std::vector<double> etot_info = {0.9, 1.0};
    const std::string log_path = testing::TempDir() + "bfgs_strong_wolfe.log";
    std::ofstream ofs(log_path);

    bfgs.check_wolfe_conditions_for_testing(ofs, etot_info);
    EXPECT_TRUE(bfgs.get_wolfe_flag());

    bfgs.get_grad()[0] = -1.5;
    bfgs.check_wolfe_conditions_for_testing(ofs, etot_info);
    EXPECT_FALSE(bfgs.get_wolfe_flag());

    bfgs.get_grad()[0] = -0.5;
    etot_info[0] = 0.99;
    bfgs.check_wolfe_conditions_for_testing(ofs, etot_info);
    EXPECT_FALSE(bfgs.get_wolfe_flag());

    BFGS_Basic::relax_bfgs_w1 = saved_w1;
    BFGS_Basic::relax_bfgs_w2 = saved_w2;
    ofs.close();
    std::remove(log_path.c_str());
}

TEST_F(BFGSBasicTest, InverseHessianSatisfiesCartesianSecantEquation)
{
    Ions_Move_Basic::dim = 3;
    bfgs.allocate_basic_for_testing();
    bfgs.reset_hessian_for_testing();
    bfgs.get_move_p()[0] = 0.8;
    bfgs.get_move_p()[1] = 0.4;
    bfgs.get_grad()[0] = 1.6;
    bfgs.get_grad()[1] = 1.2;
    const double lat0 = 10.0;
    const std::string log_path = testing::TempDir() + "bfgs_cartesian_secant.log";
    std::ofstream ofs(log_path);
    bfgs.update_inverse_hessian_for_testing(lat0, ofs);

    for (int i = 0; i < 3; ++i)
    {
        double hy = 0.0;
        for (int j = 0; j < 3; ++j)
        {
            hy += bfgs.get_inv_hess()(i, j) * bfgs.get_grad()[j];
        }
        EXPECT_NEAR(hy, bfgs.get_move_p()[i], 1e-12);
    }
    ofs.close();
    std::remove(log_path.c_str());
}

// Test function reset_hessian()
TEST_F(BFGSBasicTest, ResetHessian)
{
    Ions_Move_Basic::dim = 3;
    bfgs.allocate_basic_for_testing();

    bfgs.reset_hessian_for_testing();

    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 0), 1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 1), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 2), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 0), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 1), 1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 2), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(2, 0), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(2, 1), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(2, 2), 1.0);
}

// Test function save_bfgs()
TEST_F(BFGSBasicTest, SaveBfgs)
{
    Ions_Move_Basic::dim = 2;
    bfgs.get_save_flag() = false;
    bfgs.allocate_basic_for_testing();
    bfgs.get_pos()[0] = 1.0;
    bfgs.get_pos()[1] = 2.0;
    bfgs.get_grad()[0] = 3.0;
    bfgs.get_grad()[1] = 4.0;
    bfgs.get_move()[0] = 5.0;
    bfgs.get_move()[1] = 6.0;

    bfgs.save_bfgs_for_testing();

    EXPECT_EQ(bfgs.get_save_flag(), true);
    EXPECT_DOUBLE_EQ(bfgs.get_pos()[0], 1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_pos()[1], 2.0);
    EXPECT_DOUBLE_EQ(bfgs.get_grad()[0], 3.0);
    EXPECT_DOUBLE_EQ(bfgs.get_grad()[1], 4.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[0], 5.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[1], 6.0);
}

// Test function new_step() when update_iter == 1
TEST_F(BFGSBasicTest, NewStepCase1)
{
    Ions_Move_Basic::dim = 2;
    int update_iter = 0;
    Ions_Move_Basic::largest_grad = 0.0;
    Ions_Move_Basic::relax_bfgs_init = 0.3;
    Ions_Move_Basic::best_xxx = -0.4;
    bfgs.get_bfgs_ndim() = 1;
    bfgs.allocate_basic_for_testing();
    bfgs.get_grad()[0] = 1.0;
    bfgs.get_grad()[1] = 2.0;
    bfgs.get_inv_hess()(0, 0) = -3.0;
    bfgs.get_inv_hess()(0, 1) = -4.0;
    bfgs.get_inv_hess()(1, 0) = -5.0;
    bfgs.get_inv_hess()(1, 1) = -6.0;

    double lat0 = 1.0;
    std::ofstream ofs("test_log.log");
    std::vector<double> etot_info(2, 0.0);
    bfgs.new_step_for_testing(lat0, update_iter, ofs, etot_info, test_relax_method);

    EXPECT_EQ(update_iter, 1);
    EXPECT_EQ(bfgs.get_tr_min_hit(), false);
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::relax_bfgs_init, 0.2);
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::best_xxx, 0.4);
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, 0.2);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[0], -1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[1], -2.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 0), 1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 1), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 0), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 1), 1.0);
}

// Test function new_step() when update_iter > 1
TEST_F(BFGSBasicTest, NewStepCase2)
{
    Ions_Move_Basic::dim = 2;
    int update_iter = 2;
    Ions_Move_Basic::largest_grad = 0.0;
    Ions_Move_Basic::relax_bfgs_init = 0.3;
    Ions_Move_Basic::best_xxx = -0.4;
    bfgs.get_bfgs_ndim() = 1;
    bfgs.allocate_basic_for_testing();
    bfgs.get_grad()[0] = 1.0;
    bfgs.get_grad()[1] = 2.0;
    bfgs.get_inv_hess()(0, 0) = -3.0;
    bfgs.get_inv_hess()(0, 1) = -4.0;
    bfgs.get_inv_hess()(1, 0) = -5.0;
    bfgs.get_inv_hess()(1, 1) = -6.0;

    double lat0 = 1.0;
    std::ofstream ofs("test_log.log");
    std::vector<double> etot_info(2, 0.0);
    bfgs.new_step_for_testing(lat0, update_iter, ofs, etot_info, test_relax_method);

    EXPECT_EQ(update_iter, 3);
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, -1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[0], -1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[1], -2.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 0), 1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 1), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 0), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 1), 1.0);
}

// Test function new_step() when bfgs_ndim > 1
TEST_F(BFGSBasicTest, NewStepWarningQuit)
{
    Ions_Move_Basic::dim = 2;
    int update_iter = 0;
    bfgs.get_bfgs_ndim() = 2;
    bfgs.allocate_basic_for_testing();
    double lat0 = 1.0;
    std::ofstream ofs("test_log.log");
    std::vector<double> etot_info(2, 0.0);

    testing::internal::CaptureStdout();
    EXPECT_EXIT(
        bfgs.new_step_for_testing(lat0, update_iter, ofs, etot_info, test_relax_method), ::testing::ExitedWithCode(1),
        "");
    std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("bfgs_ndim > 1 not implemented yet"));
}

// Test function compute_trust_radius() case 1
TEST_F(BFGSBasicTest, ComputeTrustRadiusCase1)
{
    Ions_Move_Basic::dim = 2;
    bfgs.allocate_basic_for_testing();
    bfgs.get_grad_p()[0] = 1.0;
    bfgs.get_move_p()[1] = 2.0;
    bfgs.get_inv_hess()(0, 0) = -3.0;
    bfgs.get_inv_hess()(0, 1) = -4.0;
    bfgs.get_inv_hess()(1, 0) = -5.0;
    bfgs.get_inv_hess()(1, 1) = -6.0;
    bfgs.get_wolfe_flag() = true;
    bfgs.relax_bfgs_w1 = 1.0;
    std::vector<double> etot_info = {0.0, 0.0, 0.0};

    std::ofstream ofs("test_log.log");
    bfgs.compute_trust_radius_for_testing(ofs, etot_info, test_relax_method);

    EXPECT_EQ(bfgs.get_tr_min_hit(), false);
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, -1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[0], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[1], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 0), -3.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 1), -4.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 0), -5.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 1), -6.0);
}

// Test function compute_trust_radius() case 2
TEST_F(BFGSBasicTest, ComputeTrustRadiusCase2)
{
    Ions_Move_Basic::dim = 2;
    Ions_Move_Basic::trust_radius_old = 0.0;
    Ions_Move_Basic::relax_bfgs_rmin = 100.0;
    test_relax_method = 1;
    bfgs.allocate_basic_for_testing();
    bfgs.get_grad_p()[0] = 1.0;
    bfgs.get_move()[1] = 200.0;
    bfgs.get_move_p()[0] = 2.0;
    bfgs.get_inv_hess()(0, 0) = -3.0;
    bfgs.get_inv_hess()(0, 1) = -4.0;
    bfgs.get_inv_hess()(1, 0) = -5.0;
    bfgs.get_inv_hess()(1, 1) = -6.0;
    bfgs.get_wolfe_flag() = false;
    bfgs.relax_bfgs_w1 = 1.0;
    bfgs.get_tr_min_hit() = false;
    std::vector<double> etot_info = {0.0, 0.0, 0.0};

    std::ofstream ofs("test_log.log");
    bfgs.compute_trust_radius_for_testing(ofs, etot_info, test_relax_method);

    EXPECT_EQ(bfgs.get_tr_min_hit(), true);
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[0], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[1], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 0), 1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 1), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 0), 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(1, 1), 1.0);
}

TEST_F(BFGSBasicTest, ResetRadiusUsesNewDirectionLength)
{
    const double saved_min = Ions_Move_Basic::relax_bfgs_rmin;
    const double saved_max = Ions_Move_Basic::relax_bfgs_rmax;
    const double saved_old = Ions_Move_Basic::trust_radius_old;
    const double saved_radius = Ions_Move_Basic::trust_radius;
    Ions_Move_Basic::dim = 2;
    Ions_Move_Basic::relax_bfgs_rmin = 1e-5;
    Ions_Move_Basic::relax_bfgs_rmax = 0.8;
    Ions_Move_Basic::trust_radius_old = 0.0;
    bfgs.allocate_basic_for_testing();
    std::vector<double> etot_info = {0.0, 0.0};
    const std::string log_path = testing::TempDir() + "bfgs_reset_radius.log";
    std::ofstream ofs(log_path);

    for (const double gradient : {8e-6, 2e-5})
    {
        bfgs.get_grad()[0] = gradient;
        bfgs.get_move()[0] = -2e-5;
        bfgs.get_inv_hess()(0, 0) = 0.5;
        bfgs.get_tr_min_hit() = false;
        bfgs.compute_trust_radius_for_testing(ofs, etot_info, test_relax_method);
        const double expected_radius = std::min(1e-5, gradient);
        EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, expected_radius);
        EXPECT_DOUBLE_EQ(bfgs.get_move()[0], -gradient);
        EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 0), 1.0);
        EXPECT_TRUE(bfgs.get_tr_min_hit());
    }

    ofs.close();
    std::remove(log_path.c_str());
    Ions_Move_Basic::relax_bfgs_rmin = saved_min;
    Ions_Move_Basic::relax_bfgs_rmax = saved_max;
    Ions_Move_Basic::trust_radius_old = saved_old;
    Ions_Move_Basic::trust_radius = saved_radius;
}

TEST_F(BFGSBasicTest, ShortNewtonStepPreservesHistory)
{
    const double saved_min = Ions_Move_Basic::relax_bfgs_rmin;
    const double saved_max = Ions_Move_Basic::relax_bfgs_rmax;
    const double saved_old = Ions_Move_Basic::trust_radius_old;
    const double saved_radius = Ions_Move_Basic::trust_radius;
    Ions_Move_Basic::dim = 1;
    Ions_Move_Basic::relax_bfgs_rmin = 1e-5;
    Ions_Move_Basic::relax_bfgs_rmax = 0.8;
    bfgs.allocate_basic_for_testing();
    bfgs.get_move()[0] = -4e-6;
    bfgs.get_grad()[0] = 8e-6;
    bfgs.get_inv_hess()(0, 0) = 0.5;
    std::vector<double> etot_info = {0.0, 0.0};
    const std::string log_path = testing::TempDir() + "bfgs_short_newton.log";
    std::ofstream ofs(log_path);

    for (const double old_radius : {0.1, 2e-6})
    {
        Ions_Move_Basic::trust_radius_old = old_radius;
        for (const bool wolfe : {false, true})
        {
            bfgs.get_wolfe_flag() = wolfe;
            bfgs.get_tr_min_hit() = true;
            bfgs.compute_trust_radius_for_testing(ofs, etot_info, test_relax_method);
            EXPECT_GT(Ions_Move_Basic::trust_radius, 0.0);
            EXPECT_LE(Ions_Move_Basic::trust_radius, 4e-6);
            EXPECT_DOUBLE_EQ(bfgs.get_move()[0], -4e-6);
            EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 0), 0.5);
            EXPECT_FALSE(bfgs.get_tr_min_hit());
        }
    }

    ofs.close();
    std::remove(log_path.c_str());
    Ions_Move_Basic::relax_bfgs_rmin = saved_min;
    Ions_Move_Basic::relax_bfgs_rmax = saved_max;
    Ions_Move_Basic::trust_radius_old = saved_old;
    Ions_Move_Basic::trust_radius = saved_radius;
}

// Test function compute_trust_radius() warning_quit
TEST_F(BFGSBasicTest, ComputeTrustRadiusWarningQuit)
{
    Ions_Move_Basic::dim = 2;
    Ions_Move_Basic::trust_radius_old = 0.0;
    Ions_Move_Basic::relax_bfgs_rmin = 100.0;
    test_relax_method = 1;
    bfgs.allocate_basic_for_testing();
    bfgs.get_grad_p()[0] = 1.0;
    bfgs.get_move()[1] = 200.0;
    bfgs.get_move_p()[0] = 2.0;
    bfgs.get_inv_hess()(0, 0) = -3.0;
    bfgs.get_inv_hess()(0, 1) = -4.0;
    bfgs.get_inv_hess()(1, 0) = -5.0;
    bfgs.get_inv_hess()(1, 1) = -6.0;
    bfgs.get_wolfe_flag() = false;
    bfgs.relax_bfgs_w1 = 1.0;
    bfgs.get_tr_min_hit() = true;
    std::vector<double> etot_info = {0.0, 0.0, 0.0};

    std::ofstream ofs("test_log.log");
    testing::internal::CaptureStdout();
    EXPECT_EXIT(
        bfgs.compute_trust_radius_for_testing(ofs, etot_info, test_relax_method), ::testing::ExitedWithCode(1), "");
    std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("bfgs history already reset at previous step, we got trapped!"));
}

TEST_F(BFGSBasicTest, InitialRadiusPreservesShortNewtonStep)
{
    const double saved_init = Ions_Move_Basic::relax_bfgs_init;
    const double saved_best = Ions_Move_Basic::best_xxx;
    const double saved_largest_grad = Ions_Move_Basic::largest_grad;
    const double saved_radius = Ions_Move_Basic::trust_radius;
    Ions_Move_Basic::dim = 2;
    Ions_Move_Basic::relax_bfgs_init = 0.3;
    Ions_Move_Basic::best_xxx = 1.0;
    Ions_Move_Basic::largest_grad = 0.1;
    bfgs.allocate_basic_for_testing();
    bfgs.reset_hessian_for_testing();
    bfgs.get_grad()[0] = 0.006;
    bfgs.get_grad()[1] = 0.008;
    int update_iter = 0;
    const double lat0 = 10.0;
    std::vector<double> etot_info(2, 0.0);
    const std::string log_path = testing::TempDir() + "bfgs_initial_step_limit.log";
    std::ofstream ofs(log_path);

    bfgs.new_step_for_testing(lat0, update_iter, ofs, etot_info, test_relax_method);
    EXPECT_NEAR(Ions_Move_Basic::trust_radius, 0.01, 1e-14);

    // A longer Newton vector is still limited by the initial radius.
    bfgs.get_grad()[0] = 0.6;
    bfgs.get_grad()[1] = 0.8;
    update_iter = 0;
    bfgs.new_step_for_testing(lat0, update_iter, ofs, etot_info, test_relax_method);
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, 0.3);

    // The length must be measured after replacing an uphill direction.
    bfgs.get_inv_hess() *= -100.0;
    bfgs.get_grad()[0] = 0.006;
    bfgs.get_grad()[1] = 0.008;
    update_iter = 0;
    bfgs.new_step_for_testing(lat0, update_iter, ofs, etot_info, test_relax_method);
    EXPECT_NEAR(Ions_Move_Basic::trust_radius, 0.01, 1e-14);

    Ions_Move_Basic::relax_bfgs_init = saved_init;
    Ions_Move_Basic::best_xxx = saved_best;
    Ions_Move_Basic::largest_grad = saved_largest_grad;
    Ions_Move_Basic::trust_radius = saved_radius;
    ofs.close();
    std::remove(log_path.c_str());
}

TEST_F(BFGSBasicTest, RadiusLimitsNewtonStepWithAndWithoutWolfe)
{
    const double saved_w1 = BFGS_Basic::relax_bfgs_w1;
    const double saved_rmin = Ions_Move_Basic::relax_bfgs_rmin;
    const double saved_rmax = Ions_Move_Basic::relax_bfgs_rmax;
    const double saved_old_radius = Ions_Move_Basic::trust_radius_old;
    const double saved_radius = Ions_Move_Basic::trust_radius;
    Ions_Move_Basic::dim = 2;
    Ions_Move_Basic::relax_bfgs_rmin = 1e-5;
    Ions_Move_Basic::relax_bfgs_rmax = 10.0;
    Ions_Move_Basic::trust_radius_old = 0.1;
    BFGS_Basic::relax_bfgs_w1 = 0.01;
    bfgs.allocate_basic_for_testing();
    bfgs.get_grad_p()[0] = -1.0;
    bfgs.get_move_p()[0] = 0.1;
    bfgs.get_move()[0] = 0.006;
    bfgs.get_move()[1] = 0.008;
    std::vector<double> etot_info = {0.8, 1.0};
    const std::string log_path = testing::TempDir() + "bfgs_wolfe_step_limit.log";
    std::ofstream ofs(log_path);

    for (const bool wolfe : {false, true})
    {
        bfgs.get_wolfe_flag() = wolfe;
        bfgs.compute_trust_radius_for_testing(ofs, etot_info, test_relax_method);
        EXPECT_NEAR(Ions_Move_Basic::trust_radius, 0.01, 1e-14);
    }

    // Preserve the existing growth factors when the new vector is long enough.
    Ions_Move_Basic::trust_radius_old = 1.0;
    bfgs.get_move_p()[0] = 1.0;
    bfgs.get_move()[0] = 4.0;
    bfgs.get_move()[1] = 0.0;
    bfgs.get_wolfe_flag() = false;
    bfgs.compute_trust_radius_for_testing(ofs, etot_info, test_relax_method);
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, 1.5);
    bfgs.get_wolfe_flag() = true;
    bfgs.compute_trust_radius_for_testing(ofs, etot_info, test_relax_method);
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, 3.0);

    Ions_Move_Basic::relax_bfgs_rmax = 0.8;
    bfgs.compute_trust_radius_for_testing(ofs, etot_info, test_relax_method);
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, 0.8);

    BFGS_Basic::relax_bfgs_w1 = saved_w1;
    Ions_Move_Basic::relax_bfgs_rmin = saved_rmin;
    Ions_Move_Basic::relax_bfgs_rmax = saved_rmax;
    Ions_Move_Basic::trust_radius_old = saved_old_radius;
    Ions_Move_Basic::trust_radius = saved_radius;
    ofs.close();
    std::remove(log_path.c_str());
}
