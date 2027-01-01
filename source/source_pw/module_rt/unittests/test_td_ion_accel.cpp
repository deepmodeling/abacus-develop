#include "source_base/constants.h"
#include "source_pw/module_rt/td_ion_accel.h"

#include <gtest/gtest.h>

TEST(IonForce, SolvesCoupledInertiaAndKeepsConstraintReactionsSeparate)
{
    UnitCell cell;
    cell.ntype = 1;
    cell.nat = 1;
    cell.atoms = new Atom[1];
    cell.set_atom_flag = true;
    cell.atoms[0].na = 1;
    cell.atoms[0].mass = 4.0 * ModuleBase::AU_to_MASS;
    pw::PiDerivs nuclear;
    nuclear.hess.create(1, 6);
    nuclear.rate.create(1, 3);
    // M-Q = [[3,-1,0],[-1,2,-1],[0,-1,3]], with RHS [1,0,5] in Hartree units.
    const double entries[6] = {1.0, 1.0, 0.0, 2.0, 1.0, 1.0};
    for (int i = 0; i < 6; ++i)
    {
        nuclear.hess(0, i) = entries[i];
    }
    nuclear.rate(0, 0) = 0.5;
    nuclear.rate(0, 1) = -0.5;
    nuclear.rate(0, 2) = 1.0;
    pw::IonForce force;
    force.position.total.create(1, 3);
    force.position.total(0, 0) = 1.0;
    force.position.total(0, 1) = 1.0;
    force.position.total(0, 2) = 8.0;
    const ModuleBase::Vector3<int> masks[3] = {{1, 1, 1}, {1, 0, 1}, {0, 0, 0}};
    const double expected[3][3] = {{5.0 / 6.0, 1.5, 13.0 / 6.0}, {1.0 / 3.0, 0.0, 5.0 / 3.0}, {0.0, 0.0, 0.0}};

    for (int mask = 0; mask < 3; ++mask)
    {
        cell.atoms[0].mbl = {masks[mask]};
        for (int repeat = 0; repeat < 2; ++repeat)
        {
            pw::finish_ion_force(cell, nuclear, &force);
            for (int axis = 0; axis < 3; ++axis)
            {
                const double inertial_force = 8.0 * expected[mask][axis];
                EXPECT_NEAR(force.total(0, axis) + force.reaction(0, axis), inertial_force, 1e-13);
                EXPECT_NEAR(force.total(0, axis), force.position.total(0, axis) + force.vel_force(0, axis), 1e-13);
                EXPECT_DOUBLE_EQ(force.net_force[axis], force.total(0, axis));
                if (masks[mask][axis])
                {
                    EXPECT_DOUBLE_EQ(force.reaction(0, axis), 0.0);
                }
            }
            EXPECT_LT(force.residual, 1e-14);
            EXPECT_DOUBLE_EQ(force.position.total(0, 0), 1.0);
            EXPECT_DOUBLE_EQ(force.position.total(0, 1), 1.0);
            EXPECT_DOUBLE_EQ(force.position.total(0, 2), 8.0);
        }
    }

    // Disabling motion overwrites all velocity-dependent results from the preceding calls.
    cell.atoms[0].mbl = {{1, 0, 1}};
    pw::finish_ion_force(cell, pw::PiDerivs{}, &force);
    for (int axis = 0; axis < 3; ++axis)
    {
        EXPECT_DOUBLE_EQ(force.total(0, axis), force.position.total(0, axis));
        EXPECT_DOUBLE_EQ(force.vel_force(0, axis), 0.0);
    }
    EXPECT_DOUBLE_EQ(force.reaction(0, 1), -1.0);
}
