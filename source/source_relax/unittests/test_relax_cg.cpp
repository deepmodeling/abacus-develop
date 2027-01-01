#include "../relax_cg.h"
#include "relax_test.h"
#include "source_base/constants.h"
#include "source_io/module_parameter/input_parameter.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>

namespace
{
class RelaxCG : public RelaxTest
{
  protected:
    Relax cg;
    Input_para inp;
    ModuleBase::matrix force;
    ModuleBase::matrix stress;

    void prepare(std::initializer_list<int> counts)
    {
        make_cell(counts);
        force.create(ucell.nat, 3);
        stress.create(3, 3);
        inp.calculation = "cell-relax";
        inp.force_thr = 0.0;
        inp.stress_thr = 0.0;
    }

    void prepare_two_types()
    {
        prepare({1, 2});
        ucell.latvec *= 2.0;
        ucell.omega = 8.0;
    }

    bool step(double energy) { return cg.relax_step(ucell, force, stress, energy, log); }

    void expect_lattice(const double (&expected)[9], double tolerance)
    {
        const ModuleBase::matrix lattice = ucell.latvec.to_matrix();
        for (int i = 0; i < 9; ++i)
        {
            EXPECT_NEAR(lattice.c[i], expected[i], tolerance) << "lattice component " << i;
        }
    }
};

TEST_F(RelaxCG, ConstrainedGradients)
{
    prepare({3});
    inp.force_thr = 0.001;
    inp.stress_thr = 0.5;
    atoms[0].mbl = {{0, 0, 1}, {0, 1, 0}, {1, 0, 0}};
    for (int row = 0; row < 3; ++row)
    {
        for (int col = row; col < 3; ++col)
        {
            force(row, col) = 0.1;
            stress(row, col) = 1.0;
        }
    }

    const double positions[3][3] = {
        {0, 0, 0.24293434145},
        {0, 0.242934341453, 0},
        {0, 0, 0},
    };
    const double lattices[4][9] = {
        {1.2267616333, 0.2267616333, 0.22676163333, 0, 1.2267616333, 0.2267616333, 0, 0, 1.22676163333},
        {1.3677603495, 0, 0, 0, 1.36776034956, 0, 0, 0, 1.36776034956},
        {1.3677603495, 0.3633367476, 0.36333674766, 0, 1.3677603495, 0.36333674766, 0, 0, 1.3677603495},
        {1, 0, 0, 0, 1, 0, 0, 0, 1},
    };
    const char *constraints[] = {"None", "shape", "volume", "a"};
    for (int i = 0; i < 4; ++i)
    {
        SCOPED_TRACE(constraints[i]);
        ucell.latvec.Identity();
        inp.fixed_axes = constraints[i];
        if (i == 3)
        {
            inp.fixed_ibrav = true;
            ucell.latName = "sc";
            ucell.lat_axis_free = {0, 0, 0};
        }
        cg.init_relax(ucell.nat, inp);
        EXPECT_FALSE(step(0.0));
        expect_lattice(lattices[i], 1e-8);
        if (i == 0)
        {
            for (int ia = 0; ia < ucell.nat; ++ia)
            {
                for (int axis = 0; axis < 3; ++axis)
                {
                    EXPECT_NEAR(atoms[0].taud[ia][axis], positions[ia][axis], 1e-8);
                }
            }
        }
    }
}

TEST_F(RelaxCG, ThreeStepTrajectory)
{
    prepare({1, 1, 3});
    inp.force_thr = 0.001;
    inp.fixed_axes = "a";
    inp.stress_thr = 0.01;
    ucell.omega = 452.590903143121;
    ucell.lat0 = 1.8897259886;
    ucell.latvec = {3.96, 0, 0, 0, 3.96, 0, 0, 0, 4.2768};
    atoms[0].taud[0] = {0.5, 0.5, 0.00413599999956205};
    atoms[1].taud[0] = {0, 0, 0.524312999999893};
    atoms[2].taud[0] = {0, 0.5, 0.479348999999274};
    atoms[2].taud[1] = {0.5, 0, 0.479348999999274};
    atoms[2].taud[2] = {0, 0, 0.958854000000429};

    // Original three SCF steps and all 72 reference components, in atom order.
    const double forces[3][15] = {
        {4.56e-08, -8.74e-08, 4.0671950e-03, -5.59e-08, 1.479e-07, 1.81171376e-02, 2.942e-07, -5.56e-08, -1.7979905e-03,
            -1.691e-07, 1.612e-07, -1.7977699e-03, -1.149e-07, -1.660e-07, -1.85885722e-02},
        {6.73e-08, 5.90e-08, 4.8608620e-03, -1.632e-07, -1.833e-07, -2.24081615e-02, 4.93e-08, 1.246e-07,
            -1.8938742e-03, 9.84e-08, 4.34e-08, -1.8939930e-03, -5.19e-08, -4.38e-08, 2.13351667e-02},
        {8.25e-08, 2.095e-07, 4.5297162e-03, -5.19e-08, 3.57e-08, -3.6659292e-03, 4.95e-08, -1.654e-07, -1.8863808e-03,
            4.14e-08, 2.440e-07, -1.8870376e-03, -1.215e-07, -3.239e-07, 2.9096315e-03},
    };
    const double stresses[3][9] = {
        {4.79987e-05, -2.0e-10, 6.0e-10, -2.0e-10, 4.80038e-05, -4.0e-10, 6.0e-10, -4.0e-10, -2.751687e-04},
        {1.040725e-04, 2.0e-10, -1.6e-09, 2.0e-10, 1.040682e-04, -7.0e-10, -1.6e-09, -7.0e-10, 1.982021e-04},
        {8.00586e-05, 1.0e-10, -1.0e-09, 1.0e-10, 8.00526e-05, 2.8e-09, -1.0e-09, 2.8e-09, -6.4010e-06},
    };
    const double energies[3] = {4.79987e-05, -2.0e-10, 6.0e-10};
    const double positions[3][15] = {
        {0.5000000586, 0.4999998876, 0.009364595811, 0.9999999281, 1.901333279e-07, 0.5476035454, 3.782097706e-07,
            0.4999999285, 0.4770375874, 0.4999997826, 2.072311863e-07, 0.477037871, 0.9999998523, 0.9999997866,
            0.9349574003},
        {0.5000000566, 0.4999998916, 0.009177239183, 0.9999999308, 1.832935626e-07, 0.5467689737, 3.647769323e-07,
            0.4999999311, 0.4771204124, 0.4999997903, 1.998879545e-07, 0.4771206859, 0.9999998574, 0.9999997943,
            0.9358136888},
        {0.500000082, 0.4999999574, 0.01057784352, 0.9999999149, 1.939640249e-07, 0.5455830599, 3.795967781e-07,
            0.4999998795, 0.4765373919, 0.4999998037, 2.756298268e-07, 0.4765374602, 0.9999998196, 0.9999996936,
            0.9367652445},
    };
    const double lattices[3][9] = {
        {4.006349654, -1.93128788e-07, 5.793863639e-07, -1.93128788e-07, 4.006354579, -3.86257576e-07, 6.757962549e-07,
            -4.505308366e-07, 3.966870038},
        {3.999761277, -1.656764727e-07, 4.97029418e-07, -1.656764727e-07, 3.999765501, -3.313529453e-07,
            5.797351131e-07, -3.864900754e-07, 4.010925071},
        {4.017733155, -1.420363309e-07, 2.637046077e-07, -1.420364243e-07, 4.017735987, 3.126225134e-07,
            3.479123171e-07, 2.578467568e-07, 4.011674933},
    };
    cg.init_relax(ucell.nat, inp);
    for (int i = 0; i < 3; ++i)
    {
        SCOPED_TRACE(i);
        std::copy_n(forces[i], 15, force.c);
        std::copy_n(stresses[i], 9, stress.c);
        EXPECT_FALSE(step(energies[i]));
        for (int iat = 0; iat < ucell.nat; ++iat)
        {
            const ModuleBase::Vector3<double> &taud = atoms[ucell.iat2it[iat]].taud[ucell.iat2ia[iat]];
            for (int axis = 0; axis < 3; ++axis)
            {
                EXPECT_NEAR(taud[axis], positions[i][3 * iat + axis], 1e-8);
            }
        }
        expect_lattice(lattices[i], 1e-8);
    }
}

class RelaxSummary : public RelaxCG
{
  protected:
    std::string path;

    void SetUp() override
    {
        prepare({1});
        inp.calculation = "relax";
        inp.force_thr = 0.001;
        inp.force_thr_ev = inp.force_thr * 13.6058 / 0.529177;
        inp.stress_thr = 0.5;
        force(0, 0) = 1.0e-4;
        const testing::TestInfo *info = testing::UnitTest::GetInstance()->current_test_info();
        path = testing::TempDir() + "relax_cg_" + info->name() + ".log";
        log.open(path);
        ASSERT_TRUE(log);
    }

    std::string summary()
    {
        log.close();
        std::ifstream input(path);
        return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
    }

    void TearDown() override
    {
        if (log.is_open())
        {
            log.close();
        }
        std::remove(path.c_str());
        RelaxTest::TearDown();
    }
};

TEST_F(RelaxSummary, ConvergedPrintsSummary)
{
    cg.init_relax(ucell.nat, inp);
    EXPECT_TRUE(step(0.0));
    const std::string text = summary();
    EXPECT_THAT(text, testing::HasSubstr(" Relaxation method: cg"));
    EXPECT_THAT(text, testing::HasSubstr(" Relaxation converged in 1 step(s)."));
    EXPECT_THAT(text, testing::HasSubstr(" Largest force per step (eV/Angstrom):"));
    EXPECT_THAT(text, testing::HasSubstr("\n Relaxation is converged!"));
    EXPECT_TRUE(cg.get_max_stress_history().empty());
}

TEST_F(RelaxSummary, TwoStepConvergence)
{
    cg.init_relax(ucell.nat, inp);
    force(0, 0) = 0.01;
    EXPECT_FALSE(step(0.0));
    force(0, 0) = 1.0e-4;
    EXPECT_TRUE(step(0.0));
    const std::string text = summary();
    EXPECT_THAT(text, testing::HasSubstr("\n Relaxation is not converged yet!"));
    EXPECT_THAT(text, testing::HasSubstr(" Relaxation converged in 2 step(s)."));
    EXPECT_THAT(text, testing::HasSubstr("\n Relaxation is converged!"));
    EXPECT_EQ(cg.get_max_force_history().size(), 2u);
}

TEST_F(RelaxSummary, CellRelaxConvergedPrintsStressHistory)
{
    inp.calculation = "cell-relax";
    cg.init_relax(ucell.nat, inp);
    EXPECT_TRUE(step(0.0));
    const std::string text = summary();
    EXPECT_THAT(text, testing::HasSubstr(" Largest stress is "));
    EXPECT_THAT(text, testing::HasSubstr(" Largest stress per step (kbar):"));
    EXPECT_THAT(text, testing::HasSubstr("\n Relaxation is converged!"));
}

TEST_F(RelaxCG, ProjectedForceAndStressInSkewCell)
{
    prepare_two_types();
    atoms[0].mbl[0] = {0, 0, 0};
    ucell.latvec.e21 = 1.0;
    ucell.GT = ucell.latvec.Inverse();
    ucell.lat_axis_free[0] = 0;
    inp.fixed_axes = "a";
    inp.force_thr = 0.002;
    inp.force_thr_ev = inp.force_thr * ModuleBase::Ry_to_eV / ModuleBase::BOHR_TO_A;
    inp.stress_thr = 3.0;
    force(0, 0) = 0.1;
    force(1, 2) = -0.001;
    stress(0, 0) = 3.0e-5;
    cg.init_relax(ucell.nat, inp);
    EXPECT_TRUE(step(0.0));

    // Masking the first lattice row leaves only half the stress in (1, 0).
    const double to_kbar = ModuleBase::RYDBERG_SI / std::pow(ModuleBase::BOHR_RADIUS_SI, 3) * 1.0e-8;
    const double expected_force = 0.001 * ModuleBase::Ry_to_eV / ModuleBase::BOHR_TO_A;
    const double expected_stress = 1.5e-5 * to_kbar;
    EXPECT_THAT(cg.get_max_force_history(), testing::ElementsAre(testing::DoubleEq(expected_force)));
    EXPECT_THAT(cg.get_max_stress_history(), testing::ElementsAre(testing::DoubleEq(expected_stress)));
}

TEST_F(RelaxCG, UsesOldReciprocalCellAndNewLattice)
{
    prepare_two_types();
    ucell.latvec.e21 = 1.0;
    ucell.GT = ucell.latvec.Inverse();
    atoms[0].taud[0] = {0.25, 0.25, 0.25};
    inp.relax_scale_force = 10.0;
    // Translate by 0.2 Bohr along Cartesian y and expand the lattice by 1/8.
    force(0, 1) = 0.2 * ModuleBase::BOHR_TO_A * ModuleBase::BOHR_TO_A / ModuleBase::Ry_to_eV;
    for (int axis = 0; axis < 3; ++axis)
    {
        stress(axis, axis) = 0.125 * ucell.nat / (ucell.omega * ModuleBase::Ry_to_eV);
    }
    cg.init_relax(ucell.nat, inp);
    EXPECT_FALSE(step(0.0));
    const Atom &atom = atoms[0];
    EXPECT_DOUBLE_EQ(atom.taud[0].x, 0.20);
    EXPECT_DOUBLE_EQ(atom.taud[0].y, 0.35);
    EXPECT_DOUBLE_EQ(atom.taud[0].z, 0.25);
    EXPECT_DOUBLE_EQ(atom.tau[0].x, 0.84375);
    EXPECT_DOUBLE_EQ(atom.tau[0].y, 0.7875);
    EXPECT_DOUBLE_EQ(atom.tau[0].z, 0.5625);
}

TEST_F(RelaxCG, SymmetryPreservesSearchStateForCorrection)
{
    prepare_two_types();
    atoms[0].mbl[0] = {0, 0, 0};
    atoms[1].mbl = {{0, 0, 0}, {0, 0, 0}};
    ucell.GT = ucell.latvec.Inverse();
    ucell.G = ucell.GT.Transpose();
    // Identity and a twofold rotation about z remove the xz and yz components.
    ModuleSymmetry::Symmetry::symm_flag = 1;
    ucell.symm.all_mbl = false;
    ucell.symm.nrotk = 2;
    ucell.symm.gmatrix[1].e11 = -1.0;
    ucell.symm.gmatrix[1].e22 = -1.0;
    inp.relax_scale_force = 10.0;
    const double shear = ucell.nat / (8.0 * ucell.omega * ModuleBase::Ry_to_eV);
    stress(0, 1) = shear;
    stress(0, 2) = shear;
    stress(1, 0) = 2.0 * shear;

    cg.init_relax(ucell.nat, inp);
    EXPECT_FALSE(step(0.0));
    EXPECT_NEAR(ucell.latvec.e12, 0.25, 1.0e-12);
    EXPECT_NEAR(ucell.latvec.e21, 0.50, 1.0e-12);
    EXPECT_NEAR(ucell.latvec.e13, 0.00, 1.0e-12);

    // The slope uses the transposed, symmetrized trial direction. Opposite
    // slopes at equal energies give a half-step back along the original line.
    stress.zero_out();
    stress(0, 1) = -3.0 * ucell.nat / (8.0 * ucell.omega * ModuleBase::Ry_to_eV);
    EXPECT_FALSE(step(0.0));
    EXPECT_NEAR(ucell.latvec.e12, 0.00, 1.0e-12);
    EXPECT_NEAR(ucell.latvec.e21, 0.375, 1.0e-12);
    EXPECT_NEAR(ucell.latvec.e11, 2.00, 1.0e-12);
    EXPECT_NEAR(ucell.latvec.e22, 2.00, 1.0e-12);
}

TEST_F(RelaxCG, FixedShapeIsotropicScale)
{
    prepare_two_types();
    inp.fixed_axes = "shape";
    force(0, 0) = 0.01;
    stress(0, 0) = 1.0;
    stress(1, 1) = 2.0;
    stress(2, 2) = 3.0;
    stress(0, 1) = 0.5;
    cg.init_relax(ucell.nat, inp);
    EXPECT_FALSE(step(0.0));
    const double length = ucell.latvec.e11;
    EXPECT_GT(length, 2.0);
    const double expected[] = {length, 0, 0, 0, length, 0, 0, 0, length};
    expect_lattice(expected, 1e-12);
    EXPECT_NEAR(ucell.latvec.e22, ucell.latvec.e33, 1e-12);
}

TEST_F(RelaxCG, GeometryMovedAndNotConverged)
{
    prepare({1});
    inp.calculation = "relax";
    force(0, 0) = 0.01;
    cg.init_relax(ucell.nat, inp);
    EXPECT_FALSE(step(0.0));
    EXPECT_NE(atoms[0].taud[0].x, 0.0);
    EXPECT_TRUE(ucell.ionic_position_updated);
    EXPECT_FALSE(ucell.cell_parameter_updated);
}

TEST_F(RelaxCG, ClearsPreviousGeometryUpdate)
{
    prepare({1});
    inp.force_thr = 0.01;
    inp.force_thr_ev = 1.0;
    inp.stress_thr = 0.5;
    force(0, 0) = 0.1;
    cg.init_relax(ucell.nat, inp);
    EXPECT_FALSE(step(0.0));
    EXPECT_TRUE(ucell.ionic_position_updated);
    EXPECT_TRUE(ucell.cell_parameter_updated);
    force.zero_out();
    EXPECT_TRUE(step(0.0));
    EXPECT_FALSE(ucell.ionic_position_updated);
    EXPECT_FALSE(ucell.cell_parameter_updated);
}

TEST_F(RelaxCG, FixedVolumePreservesOmega)
{
    prepare_two_types();
    inp.fixed_axes = "volume";
    force(0, 0) = 0.01;
    stress(0, 0) = 1.0;
    stress(1, 1) = -0.5;
    stress(0, 1) = 0.3;
    const double omega = ucell.omega;
    cg.init_relax(ucell.nat, inp);
    EXPECT_FALSE(step(0.0));
    EXPECT_NEAR(std::abs(ucell.latvec.Det()), omega, 1e-8);
    EXPECT_NEAR(ucell.omega, omega, 1e-8);
}

TEST_F(RelaxCG, PartialAxisFreeKeepsLockedRows)
{
    prepare_two_types();
    ucell.lat_axis_free = {1, 0, 0};
    force(0, 0) = 0.01;
    stress(0, 0) = 1.0;
    stress(1, 1) = 1.0;
    stress(2, 2) = 1.0;
    stress(0, 1) = 0.2;
    stress(1, 0) = 0.2;
    cg.init_relax(ucell.nat, inp);
    EXPECT_FALSE(step(0.0));
    EXPECT_GT(ucell.latvec.e11, 2.0);
    EXPECT_NEAR(ucell.latvec.e21, 0.0, 1e-12);
    EXPECT_NEAR(ucell.latvec.e22, 2.0, 1e-12);
    EXPECT_NEAR(ucell.latvec.e23, 0.0, 1e-12);
    EXPECT_NEAR(ucell.latvec.e31, 0.0, 1e-12);
    EXPECT_NEAR(ucell.latvec.e32, 0.0, 1e-12);
    EXPECT_NEAR(ucell.latvec.e33, 2.0, 1e-12);
}

TEST_F(RelaxCG, MixedMblMovesOnlyFreeComponents)
{
    prepare_two_types();
    inp.calculation = "relax";
    atoms[0].mbl[0] = {1, 0, 0};
    atoms[1].mbl = {{0, 1, 0}, {0, 0, 1}};
    force.fill_out(0.05);
    cg.init_relax(ucell.nat, inp);
    EXPECT_FALSE(step(0.0));
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        const ModuleBase::Vector3<double> &taud = atoms[ucell.iat2it[iat]].taud[ucell.iat2ia[iat]];
        for (int axis = 0; axis < 3; ++axis)
        {
            if (axis == iat)
            {
                EXPECT_NE(taud[axis], 0.0);
            }
            else
            {
                EXPECT_NEAR(taud[axis], 0.0, 1e-12);
            }
        }
    }
}

TEST_F(RelaxCG, SkipsNonRelaxationSteps)
{
    prepare({1});
    inp.calculation = "scf";
    force(0, 0) = 0.01;
    cg.init_relax(ucell.nat, inp);
    EXPECT_TRUE(step(0.0));
    EXPECT_TRUE(cg.get_max_force_history().empty());
    EXPECT_FALSE(ucell.ionic_position_updated);
}

TEST_F(RelaxCG, ContinuesAnUnfinishedLineSearch)
{
    prepare({1});
    inp.calculation = "relax";
    cg.init_relax(ucell.nat, inp);
    force(0, 0) = 0.01;
    EXPECT_FALSE(step(0.0));
    const double trial = atoms[0].dis[0].x;
    // Equal and opposite slopes bracket the minimum at half the trial step.
    force(0, 0) = -0.01;
    EXPECT_FALSE(step(0.0));
    EXPECT_NEAR(atoms[0].dis[0].x, -0.5 * trial, 1e-14);
    force(0, 0) = 0.01;
    EXPECT_FALSE(step(0.0));
    EXPECT_NEAR(atoms[0].dis[0].x, 0.25 * trial, 1e-14);
}

TEST_F(RelaxCG, RestartsAfterInsufficientMinimization)
{
    prepare({1});
    inp.calculation = "relax";
    inp.force_thr = 0.001;
    cg.init_relax(ucell.nat, inp);
    force(0, 0) = 0.01;
    EXPECT_FALSE(step(0.0));
    const double trial = atoms[0].dis[0].x;
    force(0, 0) = -0.01;
    EXPECT_FALSE(step(0.0));
    // The energy tolerance ends the line search, but the gradient still
    // opposes the trial. Restart along that gradient with the adjusted step.
    EXPECT_FALSE(step(0.0));
    EXPECT_NEAR(atoms[0].dis[0].x, -0.9 * trial, 1e-14);
}
} // namespace
