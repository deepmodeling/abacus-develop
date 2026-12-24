#include "for_test.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_relax/ions_move_basic.h"
#include "source_relax/ions_move_bfgs.h"
#include "source_relax/relax_criteria.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

class IonsMoveBFGSTest : public ::testing::Test
{
  protected:
    Ions_Move_BFGS bfgs;
    Relax_Criteria criteria;
    int update_iter = 0;
    std::vector<double> etot_info = {0.0, 0.0};
    std::ostringstream log_output;
    std::ofstream ofs;
    UnitCell ucell;
    std::unique_ptr<Atom[]> atoms;
    ModuleBase::matrix force{2, 3};

    void SetUp() override
    {
        // The mock UnitCell in for_test.h allocates atoms but has an empty destructor.
        atoms.reset(ucell.atoms);
        ucell.GT = ucell.latvec.Inverse();
        atoms[0].tau[0] = {0.25, 0.25, 0.25};
        atoms[0].tau[1] = {0.75, 0.75, 0.75};
        criteria.force_thr = 1e-6;
        criteria.out_level = "m";

        std::ostream &log_stream = ofs;
        std::streambuf *buffer = log_output.rdbuf();
        log_stream.rdbuf(buffer);

        const Input_para defaults;
        Ions_Move_Basic::dim = 6;
        Ions_Move_Basic::relax_bfgs_init = defaults.relax_bfgs_init;
        Ions_Move_Basic::relax_bfgs_rmax = defaults.relax_bfgs_rmax;
        Ions_Move_Basic::relax_bfgs_rmin = defaults.relax_bfgs_rmin;
        Ions_Move_Basic::best_xxx = 1.0;
        Ions_Move_Basic::trust_radius = 0.0;
        Ions_Move_Basic::trust_radius_old = 0.0;
        Ions_Move_Basic::largest_grad = 0.0;
        BFGS_Basic::relax_bfgs_w1 = defaults.relax_bfgs_w1;
        BFGS_Basic::relax_bfgs_w2 = defaults.relax_bfgs_w2;
    }

    bool harmonic_step(const int istep, const double curvature)
    {
        const double x = (atoms[0].tau[0].x - 0.25) * ucell.lat0;
        const double energy = 0.5 * curvature * x * x;
        force(0, 0) = -curvature * x;
        return bfgs.start(ucell, force, energy, istep, update_iter, ofs, etot_info, criteria);
    }

    void propose_step(const int istep)
    {
        bfgs.bfgs_routine_for_testing(
            1.0, istep, update_iter, ofs, etot_info, criteria.out_level, criteria.test_relax_method);
    }

    void set_accepted_point()
    {
        for (int i = 0; i < Ions_Move_Basic::dim; ++i)
        {
            bfgs.get_grad_p()[i] = i;
            bfgs.get_pos_p()[i] = i;
        }
    }

    void expect_identity_hessian()
    {
        for (int i = 0; i < Ions_Move_Basic::dim; ++i)
        {
            for (int j = 0; j < Ions_Move_Basic::dim; ++j)
            {
                const double expected = i == j ? 1.0 : 0.0;
                EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(i, j), expected);
            }
        }
    }
};

TEST_F(IonsMoveBFGSTest, AllocateCase1)
{
    bfgs.get_init_done() = true;
    bfgs.get_save_flag() = true;
    bfgs.allocate();
    EXPECT_TRUE(bfgs.get_init_done());
    EXPECT_TRUE(bfgs.get_save_flag());
}

TEST_F(IonsMoveBFGSTest, AllocateCase2)
{
    bfgs.get_init_done() = false;
    bfgs.get_save_flag() = true;
    bfgs.allocate();
    EXPECT_TRUE(bfgs.get_init_done());
    EXPECT_FALSE(bfgs.get_save_flag());
}

TEST_F(IonsMoveBFGSTest, StartCase1)
{
    bfgs.allocate();
    const bool converged = bfgs.start(ucell, force, 0.0, 1, update_iter, ofs, etot_info, criteria);
    EXPECT_TRUE(converged);
    EXPECT_THAT(log_output.str(), testing::HasSubstr("update iteration"));
}

TEST_F(IonsMoveBFGSTest, FirstStepLimitsTheFullDisplacementByRmax)
{
    criteria.force_thr = 1.0e-3;
    criteria.force_thr_ev = criteria.force_thr * 13.6058 / 0.529177;
    criteria.test_relax_method = 1;
    criteria.out_level = "ie";
    force(0, 0) = 10.0;
    force(1, 1) = 7.5;
    bfgs.allocate();
    const bool converged = bfgs.start(ucell, force, 0.0, 1, update_iter, ofs, etot_info, criteria);
    EXPECT_FALSE(converged);
    EXPECT_THAT(log_output.str(), testing::Not(testing::HasSubstr("Ion relaxation is not converged yet")));
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::largest_grad, 10.0);

    // Both atoms share the default 0.2 Bohr limit, even though init is 0.5 Bohr.
    const double dx = (atoms[0].tau[0].x - 0.25) * ucell.lat0;
    const double dy = (atoms[0].tau[1].y - 0.75) * ucell.lat0;
    EXPECT_NEAR(bfgs.get_move()[0], 0.16, 1e-14);
    EXPECT_NEAR(bfgs.get_move()[4], 0.12, 1e-14);
    EXPECT_NEAR(dx, 0.16, 1e-14);
    EXPECT_NEAR(dy, 0.12, 1e-14);
}

TEST_F(IonsMoveBFGSTest, RestartBfgsCase1)
{
    criteria.test_relax_method = 1;
    bfgs.allocate();
    bfgs.get_save_flag() = true;
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        bfgs.get_move_p()[i] = 1.0;
        bfgs.get_pos()[i] = 1.0;
        bfgs.get_pos_p()[i] = i;
    }

    bfgs.restart_bfgs_for_testing(1.0, update_iter, ofs, criteria.test_relax_method);

    EXPECT_THAT(log_output.str(), testing::HasSubstr("                  trust_radius_old (bohr) = 5.56776\n"));
    const double expected_radius = std::sqrt(31.0);
    EXPECT_NEAR(Ions_Move_Basic::trust_radius_old, expected_radius, 1e-12);
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        const double expected_move = 1.0 - i;
        EXPECT_DOUBLE_EQ(bfgs.get_move_p()[i], expected_move);
    }
}

TEST_F(IonsMoveBFGSTest, QuadraticBacktrackingAcrossSkewCellBoundary)
{
    ucell.lat0 = 5.0;
    ucell.latvec = ModuleBase::Matrix3(2.0, 0.0, 0.0, 0.5, 1.5, 0.0, 0.0, 0.0, 1.0);
    ucell.GT = ucell.latvec.Inverse();
    ucell.atoms[0].tau[0] = ModuleBase::Vector3<double>(1.8, 0.0, 0.0);
    ucell.atoms[0].tau[1] = ModuleBase::Vector3<double>(0.4, 0.2, 0.3);
    Ions_Move_Basic::relax_bfgs_init = 3.0;
    Ions_Move_Basic::best_xxx = 3.0;
    Ions_Move_Basic::relax_bfgs_rmin = 1e-6;
    Ions_Move_Basic::relax_bfgs_rmax = 4.0;
    bfgs.allocate();

    // For E(x) = 2 * (x - 10)^2 the initial Newton vector exceeds the three-Bohr radius.
    force(0, 0) = 4.0;
    bool converged = bfgs.start(ucell, force, 2.0, 1, update_iter, ofs, etot_info, criteria);
    EXPECT_FALSE(converged);
    EXPECT_NEAR(bfgs.get_pos()[0], 12.0, 1e-12);
    EXPECT_NEAR(ucell.atoms[0].tau[0].x, 0.4, 1e-12);

    // The three-Bohr trial overshoots the minimum one Bohr away.
    force(0, 0) = -8.0;
    converged = bfgs.start(ucell, force, 8.0, 2, update_iter, ofs, etot_info, criteria);
    EXPECT_FALSE(converged);
    EXPECT_NEAR(Ions_Move_Basic::trust_radius_old, 3.0, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[0], 1.0, 1e-12);
    EXPECT_NEAR(bfgs.get_pos()[0], 10.0, 1e-12);
    EXPECT_NEAR(bfgs.get_grad_p()[0], -4.0, 1e-12);

    force(0, 0) = 0.0;
    converged = bfgs.start(ucell, force, 0.0, 3, update_iter, ofs, etot_info, criteria);
    EXPECT_TRUE(converged);
}

TEST_F(IonsMoveBFGSTest, RestartBfgsCase2)
{
    bfgs.allocate();
    criteria.test_relax_method = 1;
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        bfgs.get_move_p()[i] = 1.0;
        bfgs.get_pos()[i] = i;
        bfgs.get_pos_p()[i] = i;
    }

    bfgs.restart_bfgs_for_testing(1.0, update_iter, ofs, criteria.test_relax_method);

    EXPECT_EQ(update_iter, 0);
    EXPECT_FALSE(bfgs.get_tr_min_hit());
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        EXPECT_DOUBLE_EQ(bfgs.get_pos_p()[i], 0.0);
        EXPECT_DOUBLE_EQ(bfgs.get_grad_p()[i], 0.0);
        EXPECT_DOUBLE_EQ(bfgs.get_move_p()[i], 0.0);
    }
    expect_identity_hessian();
}

TEST_F(IonsMoveBFGSTest, ShortNewtonStepReachesHarmonicMinimum)
{
    Ions_Move_Basic::dim = 1;
    Ions_Move_Basic::relax_bfgs_rmax = 0.8;
    Ions_Move_Basic::trust_radius_old = 96e-6;
    BFGS_Basic::relax_bfgs_w1 = 0.01;
    BFGS_Basic::relax_bfgs_w2 = 0.05;
    bfgs.allocate();
    bfgs.get_pos()[0] = 4e-6;
    bfgs.get_pos_p()[0] = 100e-6;
    bfgs.get_grad()[0] = 8e-6;
    bfgs.get_grad_p()[0] = 200e-6;
    bfgs.get_move_p()[0] = -96e-6;
    bfgs.get_inv_hess()(0, 0) = 0.5;
    bfgs.get_tr_min_hit() = true;
    update_iter = 1;
    etot_info = {16e-12, 1e-8};

    propose_step(2);
    const double new_position = bfgs.get_pos()[0] + bfgs.get_move()[0];
    const double new_gradient = 2.0 * new_position;
    const double new_energy = new_position * new_position;
    EXPECT_TRUE(bfgs.get_wolfe_flag());
    EXPECT_FALSE(bfgs.get_tr_min_hit());
    EXPECT_NEAR(bfgs.get_inv_hess()(0, 0), 0.5, 1e-14);
    EXPECT_NEAR(Ions_Move_Basic::trust_radius, 4e-6, 1e-18);
    EXPECT_NEAR(new_gradient, 0.0, 1e-18);
    EXPECT_LT(new_energy, etot_info[0]);
}

TEST_F(IonsMoveBFGSTest, BacktrackingResetShortensARejectedSubminimumStep)
{
    Ions_Move_Basic::dim = 1;
    Ions_Move_Basic::relax_bfgs_init = 0.3;
    Ions_Move_Basic::trust_radius_old = 1e-6;
    bfgs.allocate();

    for (const double gradient : {2e-7, 8e-6, 0.6})
    {
        etot_info = {1.0, 0.9};
        bfgs.get_grad_p()[0] = gradient;
        bfgs.get_grad()[0] = -gradient;
        bfgs.get_pos_p()[0] = 0.0;
        bfgs.get_move_p()[0] = -1e-6;
        bfgs.get_tr_min_hit() = false;
        propose_step(1);
        const double expected_radius = std::min(0.5e-6, gradient);
        EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, expected_radius);
        EXPECT_NEAR(bfgs.get_move()[0], -expected_radius, 1e-15);
        EXPECT_DOUBLE_EQ(bfgs.get_grad()[0], gradient);
        EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 0), 1.0);
        EXPECT_DOUBLE_EQ(etot_info[0], 0.9);
        EXPECT_TRUE(bfgs.get_tr_min_hit());
    }
}

TEST_F(IonsMoveBFGSTest, RejectedTrialRestartsFromAcceptedPoint)
{
    // The interpolated minimum is 8e-6 Bohr from the accepted point, below rmin.
    const double curvature = 5e4;
    const double inverse_curvature = 1.0 / curvature;
    atoms[0].tau[0].x += 8e-6 / ucell.lat0;
    bfgs.allocate();
    ASSERT_FALSE(harmonic_step(1, curvature));
    const double initial_energy = etot_info[0];
    ASSERT_FALSE(harmonic_step(2, curvature));
    const double retry_position = (atoms[0].tau[0].x - 0.25) * ucell.lat0;
    EXPECT_TRUE(bfgs.get_tr_min_hit());
    EXPECT_EQ(update_iter, 1);
    EXPECT_DOUBLE_EQ(etot_info[0], initial_energy);
    EXPECT_NEAR(bfgs.get_grad_p()[0], 0.4, 1e-10);
    EXPECT_NEAR(bfgs.get_move()[0], -1e-5, 1e-14);
    EXPECT_NEAR(retry_position, -2e-6, 1e-14);

    ASSERT_FALSE(harmonic_step(3, curvature));
    EXPECT_FALSE(bfgs.get_tr_min_hit());
    EXPECT_NEAR(bfgs.get_inv_hess()(0, 0), inverse_curvature, 1e-14);
    EXPECT_TRUE(harmonic_step(4, curvature));
}

TEST_F(IonsMoveBFGSTest, ZeroSlopeBacktrackingHalvesTheTrial)
{
    Ions_Move_Basic::relax_bfgs_rmin = 0.0;
    Ions_Move_Basic::trust_radius_old = 0.1;
    bfgs.allocate();
    bfgs.get_move_p()[0] = 0.1;
    bfgs.get_grad_p()[1] = 0.2;
    etot_info = {1.0, 0.9};

    propose_step(2);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[0], 0.05);
    EXPECT_FALSE(bfgs.get_tr_min_hit());
}

TEST_F(IonsMoveBFGSTest, BfgsRoutineCase1)
{
    bfgs.allocate();
    criteria.test_relax_method = 1;
    criteria.out_level = "ie";
    etot_info = {1.0, 0.9};
    Ions_Move_Basic::relax_bfgs_rmin = 1.0;
    Ions_Move_Basic::relax_bfgs_init = 1.0;
    Ions_Move_Basic::relax_bfgs_rmax = 2.0;
    Ions_Move_Basic::trust_radius_old = 2.0;
    set_accepted_point();
    bfgs.get_move_p()[1] = -2.0;

    testing::internal::CaptureStdout();
    propose_step(1);
    const std::string stdout_output = testing::internal::GetCapturedStdout();
    const std::string ofs_output = log_output.str();

    EXPECT_THAT(ofs_output, testing::HasSubstr("interpolated trust radius"));
    EXPECT_THAT(ofs_output, testing::HasSubstr("trust_radius < relax_bfgs_rmin, reset bfgs history."));
    EXPECT_EQ(stdout_output, " BFGS TRUST (Bohr)    : 1\n");

    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, 1.0);
    EXPECT_DOUBLE_EQ(etot_info[0], 0.9);
    EXPECT_TRUE(bfgs.get_tr_min_hit());
    const double gradient_norm = std::sqrt(55.0);
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        const double expected_step = -i / gradient_norm;
        EXPECT_NEAR(bfgs.get_move()[i], expected_step, 1e-12);
        EXPECT_DOUBLE_EQ(bfgs.get_pos()[i], i);
        EXPECT_DOUBLE_EQ(bfgs.get_grad()[i], i);
    }
    expect_identity_hessian();
}

TEST_F(IonsMoveBFGSTest, BfgsRoutineCase2)
{
    bfgs.allocate();
    criteria.out_level = "none";
    etot_info = {1.0, 0.9};
    const double trial_length = std::sqrt(55.0);
    Ions_Move_Basic::trust_radius_old = trial_length;
    Ions_Move_Basic::relax_bfgs_rmax = 8.0;
    set_accepted_point();
    bfgs.get_move_p() = bfgs.get_grad_p();

    testing::internal::CaptureStdout();
    propose_step(1);
    const std::string stdout_output = testing::internal::GetCapturedStdout();
    const std::string ofs_output = log_output.str();

    EXPECT_THAT(ofs_output, testing::HasSubstr(" quadratic interpolation is impossible.\n"));
    EXPECT_TRUE(stdout_output.empty());

    const double half_step = 0.5 * trial_length;
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, half_step);
    EXPECT_DOUBLE_EQ(etot_info[0], 0.9);
    EXPECT_FALSE(bfgs.get_tr_min_hit());
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        const double expected_step = 0.5 * i;
        EXPECT_NEAR(bfgs.get_move()[i], expected_step, 1e-12);
        EXPECT_DOUBLE_EQ(bfgs.get_pos()[i], i);
        EXPECT_DOUBLE_EQ(bfgs.get_grad()[i], i);
        for (int j = 0; j < Ions_Move_Basic::dim; ++j)
        {
            EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(i, j), 0.0);
        }
    }
}

TEST_F(IonsMoveBFGSTest, BfgsRoutineCase3)
{
    etot_info = {0.9, 1.0};
    Ions_Move_Basic::relax_bfgs_init = 0.3;
    Ions_Move_Basic::best_xxx = -0.4;
    bfgs.allocate();
    bfgs.get_grad()[0] = 1.0;
    bfgs.get_grad()[1] = 2.0;
    bfgs.get_inv_hess()(0, 0) = -3.0;
    bfgs.get_inv_hess()(0, 1) = -4.0;
    bfgs.get_inv_hess()(1, 0) = -5.0;
    bfgs.get_inv_hess()(1, 1) = -6.0;

    propose_step(1);
    const std::string expected_ofs = " check the norm of new move 410 (Bohr)\n Uphill move : resetting bfgs history\n";

    EXPECT_THAT(log_output.str(), testing::HasSubstr(expected_ofs));
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, 0.2);
    EXPECT_DOUBLE_EQ(etot_info[0], 0.9);
    EXPECT_FALSE(bfgs.get_tr_min_hit());
    EXPECT_NEAR(bfgs.get_move()[0], -0.089442719099991588, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[1], -0.17888543819998318, 1e-12);
    EXPECT_DOUBLE_EQ(bfgs.get_grad()[0], 1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_grad()[1], 2.0);
    ASSERT_EQ(bfgs.get_pos().size(), 6U);
    EXPECT_THAT(bfgs.get_pos(), testing::Each(0.0));
    for (int i = 2; i < Ions_Move_Basic::dim; ++i)
    {
        EXPECT_DOUBLE_EQ(bfgs.get_move()[i], 0.0);
        EXPECT_DOUBLE_EQ(bfgs.get_grad()[i], 0.0);
    }
}

TEST_F(IonsMoveBFGSTest, BfgsRoutineWarningQuit1)
{
    bfgs.allocate();
    bfgs.get_tr_min_hit() = true;
    criteria.test_relax_method = 1;
    criteria.out_level = "ie";
    etot_info = {1.0, 0.9};
    Ions_Move_Basic::relax_bfgs_rmin = 1.0;
    set_accepted_point();

    testing::internal::CaptureStdout();
    EXPECT_EXIT(propose_step(1), testing::ExitedWithCode(1), "");
    const std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("trust radius is too small! Break down."));
}

TEST_F(IonsMoveBFGSTest, BfgsRoutineWarningQuit2)
{
    bfgs.allocate();
    criteria.test_relax_method = 1;
    criteria.out_level = "ie";
    etot_info = {1.0, 0.9};
    Ions_Move_Basic::relax_bfgs_rmin = 1.0;

    testing::internal::CaptureStdout();
    EXPECT_EXIT(propose_step(1), testing::ExitedWithCode(1), "");
    const std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("BFGS: move-length unreasonably short"));
}
