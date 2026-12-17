#include "for_test.h"
#include "source_io/module_parameter/parameter.h"
#include "source_relax/ions_move_basic.h"
#include "source_relax/ions_move_bfgs.h"
#include "source_relax/relax_criteria.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>

/************************************************
 *  unit tests of class Ions_Move_BFGS
 ***********************************************/

// Define a fixture for the tests
class IonsMoveBFGSTest : public ::testing::Test
{
  public:
    Relax_Criteria criteria;

  protected:
    Ions_Move_BFGS bfgs;
    int update_iter;

    virtual void SetUp()
    {
        // Initialize variables before each test
        Ions_Move_Basic::dim = 6;
        update_iter = 0;
    }

    virtual void TearDown()
    {
        // Clean up after each test
    }
};

// Test the allocate() function case 1
TEST_F(IonsMoveBFGSTest, AllocateCase1)
{
    // Initilize data
    bfgs.get_init_done() = true;
    bfgs.get_save_flag() = true;

    // Call the function being tested
    bfgs.allocate();

    // Check that the expected results
    EXPECT_EQ(bfgs.get_init_done(), true);
    EXPECT_EQ(bfgs.get_save_flag(), true);
}

// Test the allocate() function case 2
TEST_F(IonsMoveBFGSTest, AllocateCase2)
{
    // Initilize data
    bfgs.get_init_done() = false;
    bfgs.get_save_flag() = true;

    // Call the function being tested
    bfgs.allocate();

    // Check that the expected results
    EXPECT_EQ(bfgs.get_init_done(), true);
    EXPECT_EQ(bfgs.get_save_flag(), false);
}

// Test the start() function case 1
TEST_F(IonsMoveBFGSTest, StartCase1)
{
    // Initilize data
    UnitCell ucell;
    ModuleBase::matrix force(2, 3);
    double energy_in = 0.0;
    const int istep = 1;
    bfgs.get_init_done() = false;
    bfgs.get_save_flag() = true;
    std::vector<double> etot_info(2, 0.0);

    // Call the function being tested
    bfgs.allocate();
    std::ofstream ofs("test_start_case1.log");
    bfgs.start(ucell, force, energy_in, istep, update_iter, ofs, etot_info, criteria);
    ofs.close();

    // Check the results
    std::ifstream ifs("test_start_case1.log");
    std::string output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("test_start_case1.log");

    EXPECT_THAT(output, testing::HasSubstr("update iteration"));
}

// Test the start() function case 2
TEST_F(IonsMoveBFGSTest, StartCase2)
{
    // Initilize data
    UnitCell ucell;
    // Initialize UnitCell with 2 atoms
    ucell.ntype = 1;
    ucell.nat = 2;
    ucell.atoms = new Atom[ucell.ntype];
    ucell.atoms[0].na = 2;
    ucell.atoms[0].tau = std::vector<ModuleBase::Vector3<double>>(2);
    ucell.atoms[0].taud = std::vector<ModuleBase::Vector3<double>>(2);
    ucell.atoms[0].mbl = std::vector<ModuleBase::Vector3<int>>(2, {1, 1, 1});
    ucell.atoms[0].tau[0].x = 0.0;
    ucell.atoms[0].tau[0].y = 0.0;
    ucell.atoms[0].tau[0].z = 0.0;
    ucell.atoms[0].tau[1].x = 1.0;
    ucell.atoms[0].tau[1].y = 0.0;
    ucell.atoms[0].tau[1].z = 0.0;
    ucell.lat0 = 1.0;
    ucell.set_atom_flag = true;

    // Initialize PARAM
    criteria.force_thr = 1.0e-3;
    criteria.force_thr_ev = criteria.force_thr * 13.6058 / 0.529177;
    criteria.test_relax_method = 1;
    criteria.out_level = "ie";

    // Initialize istep
    const int istep = 1;

    ModuleBase::matrix force(2, 3);
    force(0, 0) = 10.0;
    double energy_in = 0.0;
    bfgs.get_init_done() = false;
    bfgs.get_save_flag() = true;
    std::vector<double> etot_info(2, 0.0);

    // Call the function being tested
    bfgs.allocate();
    std::ofstream ofs("test_start_case2.log");
    bfgs.start(ucell, force, energy_in, istep, update_iter, ofs, etot_info, criteria);
    ofs.close();

    // Check the results
    std::ifstream ifs("test_start_case2.log");
    std::string output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("test_start_case2.log");

    // Reporting moved to IonCellOptimizer::relax_step; check_converged no longer
    // prints convergence info to the log. Assert state instead.
    EXPECT_THAT(output, testing::Not(testing::HasSubstr("Ion relaxation is not converged yet")));
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::largest_grad, 10.0);

    // Clean up
    delete[] ucell.atoms;
}

// Test the restart_bfgs() function case 1
TEST_F(IonsMoveBFGSTest, RestartBfgsCase1)
{
    // Initilize data
    bfgs.get_init_done() = false;
    criteria.test_relax_method = 1;
    double lat0 = 1.0;
    bfgs.allocate();
    bfgs.get_save_flag() = true;
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        bfgs.get_move_p()[i] = 1.0;
        bfgs.get_pos()[i] = 1.0;
        bfgs.get_pos_p()[i] = i;
    }

    // Call the function being tested
    std::ofstream ofs("test_restart_bfgs_case1.log");
    bfgs.restart_bfgs_for_testing(lat0, update_iter, ofs, criteria.test_relax_method);
    ofs.close();

    // Check the results
    std::ifstream ifs("test_restart_bfgs_case1.log");
    std::string output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("test_restart_bfgs_case1.log");

    std::string expected_output = "                  trust_radius_old (bohr) = 5.56776\n";

    EXPECT_THAT(output, testing::HasSubstr(expected_output));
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
    const double saved_init = Ions_Move_Basic::relax_bfgs_init;
    const double saved_best = Ions_Move_Basic::best_xxx;
    const double saved_rmin = Ions_Move_Basic::relax_bfgs_rmin;
    const double saved_rmax = Ions_Move_Basic::relax_bfgs_rmax;
    const double saved_radius = Ions_Move_Basic::trust_radius;
    const double saved_old_radius = Ions_Move_Basic::trust_radius_old;
    const double saved_largest_grad = Ions_Move_Basic::largest_grad;
    UnitCell ucell;
    ucell.lat0 = 5.0;
    ucell.latvec = ModuleBase::Matrix3(2.0, 0.0, 0.0, 0.5, 1.5, 0.0, 0.0, 0.0, 1.0);
    ucell.GT = ucell.latvec.Inverse();
    ucell.atoms[0].tau[0] = ModuleBase::Vector3<double>(1.8, 0.0, 0.0);
    ucell.atoms[0].tau[1] = ModuleBase::Vector3<double>(0.4, 0.2, 0.3);
    Ions_Move_Basic::relax_bfgs_init = 3.0;
    Ions_Move_Basic::best_xxx = 3.0;
    Ions_Move_Basic::relax_bfgs_rmin = 1e-6;
    Ions_Move_Basic::relax_bfgs_rmax = 4.0;
    criteria.force_thr = 1e-6;
    bfgs.allocate();
    ModuleBase::matrix force(2, 3);
    std::vector<double> etot_info(2, 0.0);
    const std::string log_path = testing::TempDir() + "bfgs_periodic_quadratic.log";
    std::ofstream ofs(log_path);

    // E(x) = 2 * (x - 10)^2; the initial Newton vector exceeds the three-Bohr radius.
    force(0, 0) = 4.0;
    bool converged = bfgs.start(ucell, force, 2.0, 1, update_iter, ofs, etot_info, criteria);
    EXPECT_FALSE(converged);
    EXPECT_NEAR(bfgs.get_pos()[0], 12.0, 1e-12);
    EXPECT_NEAR(ucell.atoms[0].tau[0].x, 0.4, 1e-12);

    // The three-Bohr trial overshoots; the quadratic minimum is one Bohr away.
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
    Ions_Move_Basic::relax_bfgs_init = saved_init;
    Ions_Move_Basic::best_xxx = saved_best;
    Ions_Move_Basic::relax_bfgs_rmin = saved_rmin;
    Ions_Move_Basic::relax_bfgs_rmax = saved_rmax;
    Ions_Move_Basic::trust_radius = saved_radius;
    Ions_Move_Basic::trust_radius_old = saved_old_radius;
    Ions_Move_Basic::largest_grad = saved_largest_grad;
    ofs.close();
    std::remove(log_path.c_str());
}

// Test the restart_bfgs() function case 2
TEST_F(IonsMoveBFGSTest, RestartBfgsCase2)
{
    // Initilize data
    bfgs.get_init_done() = false;
    bfgs.allocate();
    criteria.test_relax_method = 1;
    double lat0 = 1.0;
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        bfgs.get_move_p()[i] = 1.0;
        bfgs.get_pos()[i] = i;
        bfgs.get_pos_p()[i] = i;
    }

    // Call the function being tested
    std::ofstream ofs("test_restart_bfgs_case2.log");
    bfgs.restart_bfgs_for_testing(lat0, update_iter, ofs, criteria.test_relax_method);
    ofs.close();
    std::remove("test_restart_bfgs_case2.log");

    // Check the results
    EXPECT_DOUBLE_EQ(update_iter, 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_tr_min_hit(), false);
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        EXPECT_DOUBLE_EQ(bfgs.get_pos_p()[i], 0.0);
        EXPECT_DOUBLE_EQ(bfgs.get_grad_p()[i], 0.0);
        EXPECT_DOUBLE_EQ(bfgs.get_move_p()[i], 0.0);
        for (int j = 0; j < Ions_Move_Basic::dim; ++j)
        {
            if (i == j)
            {
                EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(i, j), 1.0);
            }
            else
            {
                EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(i, j), 0.0);
            }
        }
    }
}

TEST_F(IonsMoveBFGSTest, ShortNewtonStepReachesHarmonicMinimum)
{
    const double saved_min = Ions_Move_Basic::relax_bfgs_rmin;
    const double saved_max = Ions_Move_Basic::relax_bfgs_rmax;
    const double saved_old = Ions_Move_Basic::trust_radius_old;
    const double saved_radius = Ions_Move_Basic::trust_radius;
    const double saved_w1 = BFGS_Basic::relax_bfgs_w1;
    const double saved_w2 = BFGS_Basic::relax_bfgs_w2;
    Ions_Move_Basic::dim = 1;
    Ions_Move_Basic::relax_bfgs_rmin = 1e-5;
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
    std::vector<double> etot_info = {16e-12, 1e-8};
    const double lat0 = 1.0;
    const int istep = 2;
    const std::string out_level = "m";
    const std::string log_path = testing::TempDir() + "bfgs_harmonic_minimum.log";
    std::ofstream ofs(log_path);

    bfgs.bfgs_routine_for_testing(
        lat0, istep, update_iter, ofs, etot_info, out_level, criteria.test_relax_method);
    const double new_position = bfgs.get_pos()[0] + bfgs.get_move()[0];
    const double new_gradient = 2.0 * new_position;
    const double new_energy = new_position * new_position;
    EXPECT_TRUE(bfgs.get_wolfe_flag());
    EXPECT_FALSE(bfgs.get_tr_min_hit());
    EXPECT_NEAR(bfgs.get_inv_hess()(0, 0), 0.5, 1e-14);
    EXPECT_NEAR(Ions_Move_Basic::trust_radius, 4e-6, 1e-18);
    EXPECT_NEAR(new_gradient, 0.0, 1e-18);
    EXPECT_LT(new_energy, etot_info[0]);

    ofs.close();
    std::remove(log_path.c_str());
    Ions_Move_Basic::relax_bfgs_rmin = saved_min;
    Ions_Move_Basic::relax_bfgs_rmax = saved_max;
    Ions_Move_Basic::trust_radius_old = saved_old;
    Ions_Move_Basic::trust_radius = saved_radius;
    BFGS_Basic::relax_bfgs_w1 = saved_w1;
    BFGS_Basic::relax_bfgs_w2 = saved_w2;
}

TEST_F(IonsMoveBFGSTest, BacktrackingResetLimitsNewDirectionByInitialRadius)
{
    const double saved_min = Ions_Move_Basic::relax_bfgs_rmin;
    const double saved_init = Ions_Move_Basic::relax_bfgs_init;
    const double saved_old = Ions_Move_Basic::trust_radius_old;
    const double saved_radius = Ions_Move_Basic::trust_radius;
    Ions_Move_Basic::dim = 1;
    Ions_Move_Basic::relax_bfgs_rmin = 1e-5;
    Ions_Move_Basic::relax_bfgs_init = 0.3;
    Ions_Move_Basic::trust_radius_old = 1e-6;
    bfgs.allocate();
    const double lat0 = 1.0;
    const int istep = 1;
    const std::string out_level = "m";
    const std::string log_path = testing::TempDir() + "bfgs_backtracking_reset.log";
    std::ofstream ofs(log_path);

    for (const double gradient : {8e-6, 0.6})
    {
        std::vector<double> etot_info = {1.0, 0.9};
        bfgs.get_grad_p()[0] = gradient;
        bfgs.get_grad()[0] = -gradient;
        bfgs.get_pos_p()[0] = 0.0;
        bfgs.get_move_p()[0] = -1e-6;
        bfgs.get_tr_min_hit() = false;
        bfgs.bfgs_routine_for_testing(
            lat0, istep, update_iter, ofs, etot_info, out_level, criteria.test_relax_method);
        const double expected_radius = std::min(0.3, gradient);
        EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, expected_radius);
        EXPECT_NEAR(bfgs.get_move()[0], -expected_radius, 1e-15);
        EXPECT_DOUBLE_EQ(bfgs.get_grad()[0], gradient);
        EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(0, 0), 1.0);
        EXPECT_DOUBLE_EQ(etot_info[0], 0.9);
        EXPECT_TRUE(bfgs.get_tr_min_hit());
    }

    ofs.close();
    std::remove(log_path.c_str());
    Ions_Move_Basic::relax_bfgs_rmin = saved_min;
    Ions_Move_Basic::relax_bfgs_init = saved_init;
    Ions_Move_Basic::trust_radius_old = saved_old;
    Ions_Move_Basic::trust_radius = saved_radius;
}

// Test the bfgs_routine() function case 1
TEST_F(IonsMoveBFGSTest, BfgsRoutineCase1)
{
    // Initilize data
    bfgs.get_init_done() = false;
    bfgs.allocate();
    bfgs.get_tr_min_hit() = false;
    criteria.test_relax_method = 1;
    criteria.out_level = "ie";
    double lat0 = 1.0;
    const int istep = 1;
    std::vector<double> etot_info = {1.0, 0.9, 0.1};
    Ions_Move_Basic::relax_bfgs_rmin = 1.0;
    const double saved_init = Ions_Move_Basic::relax_bfgs_init;
    Ions_Move_Basic::relax_bfgs_init = 1.0;
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        bfgs.get_move_p()[i] = 0.0;
        bfgs.get_grad_p()[i] = i;
        bfgs.get_pos_p()[i] = i;
    }

    // Call the function being tested
    std::ofstream ofs("test_bfgs_routine_case1.log");
    testing::internal::CaptureStdout();
    bfgs.bfgs_routine_for_testing(
        lat0, istep, update_iter, ofs, etot_info, criteria.out_level, criteria.test_relax_method);
    std::string std_outout = testing::internal::GetCapturedStdout();
    ofs.close();

    // Check the results
    std::ifstream ifs("test_bfgs_routine_case1.log");
    std::string ofs_output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("test_bfgs_routine_case1.log");

    std::string expected_ofs =
        "                                     dE0s = 0\n                                      den = 0.1\n            "
        "    interpolated trust radius = 0\ntrust_radius = 0\nrelax_bfgs_rmin = 1\nrelax_bfgs_rmax = -1\n "
        "trust_radius < relax_bfgs_rmin, reset bfgs history.\n";
    std::string expected_std = " BFGS TRUST (Bohr)    : 1\n";

    EXPECT_THAT(ofs_output, ::testing::HasSubstr(expected_ofs));
    EXPECT_EQ(expected_std, std_outout);

    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, 1.0);
    EXPECT_DOUBLE_EQ(etot_info[0], 0.9);
    EXPECT_DOUBLE_EQ(bfgs.get_tr_min_hit(), true);
    EXPECT_NEAR(bfgs.get_move()[0], 0.0, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[1], -0.13483997249264842, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[2], -0.26967994498529685, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[3], -0.40451991747794525, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[4], -0.5393598899705937, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[5], -0.67419986246324215, 1e-12);
    Ions_Move_Basic::relax_bfgs_init = saved_init;
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        EXPECT_DOUBLE_EQ(bfgs.get_pos()[i], i);
        EXPECT_DOUBLE_EQ(bfgs.get_grad()[i], i);
        for (int j = 0; j < Ions_Move_Basic::dim; ++j)
        {
            if (i == j)
            {
                EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(i, j), 1.0);
            }
            else
            {
                EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(i, j), 0.0);
            }
        }
    }
}

// Test the bfgs_routine() function case 2
TEST_F(IonsMoveBFGSTest, BfgsRoutineCase2)
{
    // Initilize data
    bfgs.get_init_done() = false;
    bfgs.allocate();
    bfgs.get_tr_min_hit() = false;
    criteria.test_relax_method = 0;
    criteria.out_level = "none";
    double lat0 = 1.0;
    const int istep = 1;
    std::vector<double> etot_info = {1.0, 0.9, 0.1};
    Ions_Move_Basic::relax_bfgs_rmin = -1.0;
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        bfgs.get_move_p()[i] = i;
        bfgs.get_grad_p()[i] = i;
        bfgs.get_pos_p()[i] = i;
    }

    // Call the function being tested
    std::ofstream ofs("test_bfgs_routine_case2.log");
    testing::internal::CaptureStdout();
    bfgs.bfgs_routine_for_testing(
        lat0, istep, update_iter, ofs, etot_info, criteria.out_level, criteria.test_relax_method);
    std::string std_outout = testing::internal::GetCapturedStdout();
    ofs.close();

    // Check the results
    std::ifstream ifs("test_bfgs_routine_case2.log");
    std::string ofs_output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("test_bfgs_routine_case2.log");

    std::string expected_ofs = " quadratic interpolation is impossible.\n";
    std::string expected_std = "";

    EXPECT_THAT(ofs_output, ::testing::HasSubstr(expected_ofs));
    EXPECT_EQ(expected_std, std_outout);

    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, -0.5);
    EXPECT_DOUBLE_EQ(etot_info[0], 0.9);
    EXPECT_DOUBLE_EQ(bfgs.get_tr_min_hit(), false);
    EXPECT_NEAR(bfgs.get_move()[0], 0.0, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[1], 0.067419986246324212, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[2], 0.13483997249264842, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[3], 0.20225995873897262, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[4], 0.26967994498529685, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[5], 0.33709993123162107, 1e-12);
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        EXPECT_DOUBLE_EQ(bfgs.get_pos()[i], i);
        EXPECT_DOUBLE_EQ(bfgs.get_grad()[i], i);
        for (int j = 0; j < Ions_Move_Basic::dim; ++j)
        {
            EXPECT_DOUBLE_EQ(bfgs.get_inv_hess()(i, j), 0.0);
        }
    }
}

// Test the bfgs_routine() function case 3
TEST_F(IonsMoveBFGSTest, BfgsRoutineCase3)
{
    // Initilize data
    double lat0 = 1.0;
    const int istep = 1;
    std::vector<double> etot_info = {0.9, 1.0, -0.1};
    update_iter = 0;
    Ions_Move_Basic::largest_grad = 0.0;
    Ions_Move_Basic::relax_bfgs_init = 0.3;
    Ions_Move_Basic::best_xxx = -0.4;
    bfgs.get_init_done() = false;
    bfgs.allocate();
    bfgs.get_bfgs_ndim() = 1;
    bfgs.get_grad()[0] = 1.0;
    bfgs.get_grad()[1] = 2.0;
    bfgs.get_inv_hess()(0, 0) = -3.0;
    bfgs.get_inv_hess()(0, 1) = -4.0;
    bfgs.get_inv_hess()(1, 0) = -5.0;
    bfgs.get_inv_hess()(1, 1) = -6.0;

    // Call the function being tested
    std::ofstream ofs("test_bfgs_routine_case3.log");
    bfgs.bfgs_routine_for_testing(
        lat0, istep, update_iter, ofs, etot_info, criteria.out_level, criteria.test_relax_method);
    ofs.close();

    // Check the results
    std::ifstream ifs("test_bfgs_routine_case3.log");
    std::string ofs_output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("test_bfgs_routine_case3.log");

    std::string expected_ofs = " check the norm of new move 410 (Bohr)\n Uphill move : resetting bfgs history\n";

    EXPECT_THAT(ofs_output, ::testing::HasSubstr(expected_ofs));
    EXPECT_DOUBLE_EQ(Ions_Move_Basic::trust_radius, 0.2);
    EXPECT_DOUBLE_EQ(etot_info[0], 0.9);
    EXPECT_DOUBLE_EQ(bfgs.get_tr_min_hit(), false);
    EXPECT_NEAR(bfgs.get_move()[0], -0.089442719099991588, 1e-12);
    EXPECT_NEAR(bfgs.get_move()[1], -0.17888543819998318, 1e-12);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[2], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[3], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[4], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_move()[5], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_pos()[0], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_pos()[1], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_pos()[2], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_pos()[3], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_pos()[4], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_pos()[5], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_grad()[0], 1.0);
    EXPECT_DOUBLE_EQ(bfgs.get_grad()[1], 2.0);
    EXPECT_DOUBLE_EQ(bfgs.get_grad()[2], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_grad()[3], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_grad()[4], 0.0);
    EXPECT_DOUBLE_EQ(bfgs.get_grad()[5], 0.0);
}

// Test the bfgs_routine() function warning quit 1
TEST_F(IonsMoveBFGSTest, BfgsRoutineWarningQuit1)
{
    // Initilize data
    bfgs.get_init_done() = false;
    bfgs.allocate();
    bfgs.get_tr_min_hit() = true;
    criteria.test_relax_method = 1;
    criteria.out_level = "ie";
    double lat0 = 1.0;
    const int istep = 1;
    std::vector<double> etot_info = {1.0, 0.9, 0.1};
    Ions_Move_Basic::relax_bfgs_rmin = 1.0;
    for (int i = 0; i < Ions_Move_Basic::dim; ++i)
    {
        bfgs.get_move_p()[i] = 0.0;
        bfgs.get_grad_p()[i] = i;
        bfgs.get_pos_p()[i] = i;
    }

    // Check the results
    std::ofstream ofs("test_bfgs_routine_warning_quit1.log");
    testing::internal::CaptureStdout();
    EXPECT_EXIT(
        bfgs.bfgs_routine_for_testing(
            lat0, istep, update_iter, ofs, etot_info, criteria.out_level, criteria.test_relax_method),
        ::testing::ExitedWithCode(1), "");
    std::string output = testing::internal::GetCapturedStdout();
    ofs.close();
    std::remove("test_bfgs_routine_warning_quit1.log");
    EXPECT_THAT(output, testing::HasSubstr("trust radius is too small! Break down."));
}

// Test the bfgs_routine() function warning quit 2
TEST_F(IonsMoveBFGSTest, BfgsRoutineWarningQuit2)
{
    // Initilize data
    bfgs.get_init_done() = false;
    bfgs.allocate();
    bfgs.get_tr_min_hit() = false;
    criteria.test_relax_method = 1;
    criteria.out_level = "ie";
    double lat0 = 1.0;
    const int istep = 1;
    std::vector<double> etot_info = {1.0, 0.9, 0.1};
    Ions_Move_Basic::relax_bfgs_rmin = 1.0;

    // Check the results
    std::ofstream ofs("test_bfgs_routine_warning_quit2.log");
    testing::internal::CaptureStdout();
    EXPECT_EXIT(
        bfgs.bfgs_routine_for_testing(
            lat0, istep, update_iter, ofs, etot_info, criteria.out_level, criteria.test_relax_method),
        ::testing::ExitedWithCode(1), "");
    std::string output = testing::internal::GetCapturedStdout();
    ofs.close();
    std::remove("test_bfgs_routine_warning_quit2.log");
    EXPECT_THAT(output, testing::HasSubstr("BFGS: move-length unreasonably short"));
}
