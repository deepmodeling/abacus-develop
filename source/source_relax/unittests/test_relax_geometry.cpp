#include "../relax_geometry.h"
#include "relax_test.h"
#include "source_base/constants.h"
#include "source_base/parallel_cell.h"

#include "gtest/gtest.h"

#include <cmath>

// These tests exercise the lattice broadcast. Atomic data are identical on every rank.
void Atom::bcast_atom() {}
void Atom::bcast_atom2() {}

class RelaxGeometry : public RelaxTest
{
  protected:
    void SetUp() override
    {
        make_cell({1});
        ucell.magnet.start_mag.resize(1);
        ucell.pseudo_fn.resize(1);
        ucell.pseudo_type.resize(1);
        ucell.orbital_fn.resize(1);
    }
};

TEST_F(RelaxGeometry, RefreshUsesRootLatticeBeforeComputingReciprocalCell)
{
    const ModuleBase::Matrix3 lattice(2, 1, 0, 0, 3, 1, 1, 0, 4);
    if (ModuleBase::world_comm_domain().rank() == 0)
    {
        ucell.latvec = lattice;
    }
    ucell.lat0 = 2.0;
    atoms[0].taud[0] = {0.25, 0.5, 0.75};
    relax_geometry::refresh_cell(ucell, 1, log);

    const ModuleBase::Matrix3 gt = lattice.Inverse();
    const ModuleBase::Matrix3 g = gt.Transpose();
    const ModuleBase::Matrix3 ggt = g * gt;
    EXPECT_EQ(ucell.latvec, lattice);
    EXPECT_DOUBLE_EQ(ucell.omega, 200.0);
    EXPECT_DOUBLE_EQ(ucell.a1.y, 1.0);
    EXPECT_DOUBLE_EQ(ucell.a2.z, 1.0);
    EXPECT_DOUBLE_EQ(ucell.a3.x, 1.0);
    EXPECT_EQ(ucell.GT, gt);
    EXPECT_EQ(ucell.G, g);
    EXPECT_EQ(ucell.GGT, ggt);
    EXPECT_EQ(ucell.invGGT, ggt.Inverse());
    EXPECT_DOUBLE_EQ(atoms[0].tau[0].x, 1.25);
}

TEST_F(RelaxGeometry, LockedComponentsDoNotCountTowardsConvergence)
{
    atoms[0].mbl[0] = {0, 1, 0};
    ModuleBase::matrix force(1, 3);
    force(0, 0) = 1.0;
    force(0, 1) = -0.25;
    ModuleBase::matrix projected;
    const double largest = relax_geometry::project_ionic_forces(ucell, force, projected);
    const double expected = 0.25 * ModuleBase::Ry_to_eV / ModuleBase::BOHR_TO_A;
    EXPECT_DOUBLE_EQ(largest, expected);
    EXPECT_DOUBLE_EQ(projected(0, 0), 0.0);
    EXPECT_DOUBLE_EQ(projected(0, 1), -expected);
    EXPECT_DOUBLE_EQ(force(0, 0), 1.0);

    ucell.lat_axis_free = {1, 0, 0};
    ModuleBase::matrix stress(3, 3);
    stress(1, 0) = 1.0;
    stress(2, 1) = 2.0;
    ModuleBase::matrix virial;
    const double residual = relax_geometry::project_cell_stress(ucell, stress, "bc", virial);
    EXPECT_DOUBLE_EQ(residual, 0.0);
    EXPECT_DOUBLE_EQ(virial.absmax(), 0.0);
}

TEST_F(RelaxGeometry, ShapeAndVolumeKeepComplementaryPartsOfStress)
{
    ModuleBase::matrix stress(3, 3);
    stress(0, 0) = 1.0;
    stress(1, 1) = 2.0;
    stress(2, 2) = 3.0;
    stress(0, 2) = -4.0;
    ModuleBase::matrix virial;
    const double to_kbar = ModuleBase::RYDBERG_SI / std::pow(ModuleBase::BOHR_RADIUS_SI, 3) * 1.0e-8;
    const double pressure = relax_geometry::project_cell_stress(ucell, stress, "shape", virial);
    EXPECT_DOUBLE_EQ(pressure, 2.0 * to_kbar);
    EXPECT_DOUBLE_EQ(virial(0, 2), 0.0);
    EXPECT_DOUBLE_EQ(virial(0, 0), 2.0 * ModuleBase::Ry_to_eV);

    const double shear = relax_geometry::project_cell_stress(ucell, stress, "volume", virial);
    EXPECT_DOUBLE_EQ(shear, 4.0 * to_kbar);
    EXPECT_DOUBLE_EQ(virial(0, 2), -4.0 * ModuleBase::Ry_to_eV);
    EXPECT_NEAR(virial.trace_on(), 0.0, 1e-13);
}

TEST_F(RelaxGeometry, CorrectionMovesAllComponentsOfTheFreeLatticeVector)
{
    ucell.lat_axis_free = {1, 0, 0};
    const ModuleBase::Matrix3 direction(1, 2, 3, 4, 5, 6, 7, 8, 9);
    relax_geometry::apply_lattice_step(ucell, direction, -0.25, false, false);
    const ModuleBase::Matrix3 expected(0.75, -0.5, -0.75, 0, 1, 0, 0, 0, 1);
    EXPECT_EQ(ucell.latvec, expected);
}

TEST_F(RelaxGeometry, MasksRowsBeforeRestoringVolumeAndBravaisType)
{
    ucell.lat_axis_free = {0, 1, 1};
    ucell.latName = "sc";
    const ModuleBase::Matrix3 direction(3, 2, 1, 0, 2, 0, 0, 0, 6);
    // After masking and scaling the diagonal is (1, 2, 4). Rescaling to
    // unit volume gives (0.5, 1, 2), then sc takes the first vector's length.
    relax_geometry::apply_lattice_step(ucell, direction, 0.5, true, true);
    EXPECT_NEAR(ucell.latvec.e11, 0.5, 1e-14);
    EXPECT_NEAR(ucell.latvec.e22, 0.5, 1e-14);
    EXPECT_NEAR(ucell.latvec.e33, 0.5, 1e-14);
}

TEST_F(RelaxGeometry, SymmetrizesOnlyFullyMovableIons)
{
    ModuleSymmetry::Symmetry::symm_flag = 1;
    relax_geometry::refresh_cell(ucell, 1, log);
    ucell.itia2iat.create(1, 1);
    const int repr[] = {0, 6};
    ucell.symm.analy_sys(
        ucell.lat, ucell.atoms, ucell.nat, ucell.ntype, ucell.iat2it, ucell.iat2ia, ucell.itia2iat, log, 1e-6, 1,
        "relax", repr);
    ASSERT_GT(ucell.symm.nrotk, 1);
    ModuleBase::matrix shift(1, 3);
    shift(0, 0) = 0.5 * ModuleBase::BOHR_TO_A;
    shift(0, 1) = 0.25 * ModuleBase::BOHR_TO_A;
    // Inversion fixes the single site at the origin.
    relax_geometry::apply_ionic_step(ucell, ucell.GT, shift, 0.5);
    EXPECT_NEAR(atoms[0].dis[0].x, 0.0, 1e-14);
    EXPECT_NEAR(atoms[0].dis[0].y, 0.0, 1e-14);

    atoms[0].mbl[0].y = 0;
    ucell.symm.all_mbl = false;
    relax_geometry::apply_ionic_step(ucell, ucell.GT, shift, -0.5);
    EXPECT_DOUBLE_EQ(atoms[0].dis[0].x, -0.25);
    EXPECT_DOUBLE_EQ(atoms[0].dis[0].y, 0.0);
    EXPECT_DOUBLE_EQ(atoms[0].taud[0].x, 0.75);
}
