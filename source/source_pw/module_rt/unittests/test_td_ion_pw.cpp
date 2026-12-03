#include "source_pw/module_rt/td_ion_pw.h"

#include <cmath>
#include <gtest/gtest.h>

TEST(TDIonPath, SamplesTheOriginalDriftAcrossPeriodicBoundaries)
{
    UnitCell cell;
    cell.lat0 = 3.0;
    cell.latvec = ModuleBase::Matrix3(1, 0, 0, 0.3, 1, 0, 0.2, 0.1, 1);
    cell.ntype = 1;
    cell.nat = 1;
    cell.atoms = new Atom[1];
    cell.set_atom_flag = true;
    Atom &atom = cell.atoms[0];
    atom.na = 1;
    atom.taud = {{0.99, 0.2, 0.3}};
    atom.tau = {atom.taud[0] * cell.latvec};
    atom.vel = {{0.12, 0.0, -0.03}};
    atom.mbl = {{1, 0, 1}};
    const unitcell::IonicState origin = unitcell::capture_ions(cell, 5.0);
    const ModuleBase::Vector3<double> accel(0.04, 0.0, 0.02);
    const double dt = 2.0;
    const ModuleBase::Vector3<double> drift = atom.vel[0] * dt + accel * (0.5 * dt * dt);
    const ModuleBase::Matrix3 inverse = cell.latvec.Inverse();
    atom.dis = {drift / cell.lat0 * inverse};
    atom.taud[0] += atom.dis[0];
    for (int axis = 0; axis < 3; ++axis)
    {
        atom.taud[0][axis] -= std::floor(atom.taud[0][axis]);
    }
    ASSERT_LT(atom.taud[0].x, 0.2);
    const pw::TDIonPath path(origin, cell, 5.0, 7.0);
    EXPECT_FALSE(path.is_fixed());

    // Retry subdivisions retain the same physical curve, including its unwrapped displacement.
    for (const double elapsed : {0.0, 0.25, 0.5, 1.0, 1.5, 2.0})
    {
        const double time = 5.0 + elapsed;
        const unitcell::IonicState sample = path.at(time);
        EXPECT_DOUBLE_EQ(sample.time, time);
        const ModuleBase::Vector3<double> expected_disp =
            origin.atoms[0].velocity * elapsed + accel * (0.5 * elapsed * elapsed);
        const ModuleBase::Vector3<double> expected_pos = origin.atoms[0].position + expected_disp;
        const ModuleBase::Vector3<double> expected_vel = origin.atoms[0].velocity + accel * elapsed;
        for (int axis = 0; axis < 3; ++axis)
        {
            EXPECT_NEAR(sample.atoms[0].position[axis], expected_pos[axis], 1e-14);
            EXPECT_NEAR(sample.atoms[0].velocity[axis], expected_vel[axis], 1e-14);
            EXPECT_NEAR(sample.atoms[0].disp[axis], expected_disp[axis], 1e-14);
            EXPECT_GE(sample.atoms[0].frac[axis], 0.0);
            EXPECT_LT(sample.atoms[0].frac[axis], 1.0);
        }
        EXPECT_DOUBLE_EQ(sample.atoms[0].velocity.y, 0.0);
        EXPECT_EQ(sample.atoms[0].id, origin.atoms[0].id);
    }
}

TEST(TDIonPath, MobilityFlagsDistinguishRestingAndFixedIons)
{
    UnitCell cell;
    cell.lat0 = 1.0;
    cell.latvec = ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    cell.ntype = 1;
    cell.nat = 1;
    cell.atoms = new Atom[1];
    cell.set_atom_flag = true;
    Atom &atom = cell.atoms[0];
    atom.na = 1;
    atom.taud = {{0.2, 0.3, 0.4}};
    atom.tau = atom.taud;
    atom.vel = {{0.0, 0.0, 0.0}};
    atom.dis = {{0.0, 0.0, 0.0}};
    for (const int mobile : {0, 1})
    {
        atom.mbl = {{mobile, mobile, mobile}};
        const unitcell::IonicState origin = unitcell::capture_ions(cell, 0.0);
        const pw::TDIonPath path(origin, cell, 0.0, 1.0);
        EXPECT_EQ(path.is_fixed(), mobile == 0);
        const unitcell::IonicState sample = path.at(0.5);
        EXPECT_DOUBLE_EQ((sample.atoms[0].position - origin.atoms[0].position).norm2(), 0.0);
        EXPECT_DOUBLE_EQ(sample.atoms[0].velocity.norm2(), 0.0);
    }
}
