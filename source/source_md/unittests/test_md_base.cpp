#include "source_base/constants.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_global.h"
#include "source_cell/dom_decomp.h"
#include "source_cell/unitcell.h"
#include "source_cell/update_cell.h"
#include "source_md/md_base.h"
#include "source_md/md_func.h"

#include <gtest/gtest.h>

#include <array>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

namespace
{
class PositionStateSolver : public ModuleESolver::ESolver
{
  public:
    std::vector<bool> observed_position_updates;
    std::vector<int> observed_steps;

    void before_all_runners(BaseCell &, const Input_para &) override {}
    void after_all_runners(BaseCell &) override {}
    void runner(BaseCell &base, const int istep) override
    {
        const UnitCell &cell = static_cast<const UnitCell &>(base);
        observed_position_updates.push_back(cell.ionic_position_updated);
        observed_steps.push_back(istep);
    }
    double cal_energy() override { return 0.0; }
    void cal_force(BaseCell &, ModuleBase::matrix &force) override { force.zero_out(); }
    void cal_stress(BaseCell &, ModuleBase::matrix &stress) override { stress.zero_out(); }
};

class TemperatureProbe : public MD_base
{
  public:
    TemperatureProbe(const MD_para &parameters, MDCell &cell)
        : MD_base(parameters, false, true, 0, cell)
    {
    }

    double initial_target() const { return md_tfirst; }
    double final_target() const { return md_tlast; }
};

class MdBoundaryTest : public testing::Test
{
  protected:
    ModuleBase::CommunicationDomain domain;
    ModuleBase::Matrix3 lattice;
    std::array<Atom, 1> backing_types;
    std::array<Atom, 1> reference_types;
    UnitCell backing;
    MDCell cell;
    DomainDecomposition decomposition;
    MD_para parameters;

    void SetUp() override
    {
        domain = ModuleBase::world_comm_domain();
        lattice.e11 = 1.0;
        lattice.e22 = 1.0;
        lattice.e33 = 1.0;
        for (Atom *type : {backing_types.data(), reference_types.data()})
        {
            type->na = 4;
            type->nw = 1;
            type->tau.resize(4);
            type->taud.resize(4);
            type->dis.resize(4);
            type->vel.resize(4);
            type->mbl.resize(4, ModuleBase::Vector3<int>(1, 1, 1));
            type->boundary_shift.resize(4);
            type->taud[0].set(0.99, 0.25, 0.75);
            type->taud[1].set(0.01, 0.75, 0.25);
            type->taud[2].set(0.0, 0.0, 0.0);
            type->taud[3].set(0.5, 0.5, 0.5);
            type->mbl[3].set(0, 0, 0);
            for (int index = 0; index < 4; ++index)
            {
                type->tau[index] = type->taud[index] * lattice;
            }
        }
        backing.ntype = 1;
        backing.nat = 4;
        backing.atoms = backing_types.data();
        backing.set_iat2itia();
        backing.set_iat2iwt(1);
        std::vector<LocalAtom> owned;
        const int source_rank = domain.size() - 1;
        if (domain.rank() == source_rank)
        {
            for (int index = 0; index < 4; ++index)
            {
                LocalAtom atom;
                atom.frac = backing_types[0].taud[index];
                atom.cart = backing_types[0].tau[index];
                atom.mbl = backing_types[0].mbl[index];
                atom.type_index = index;
                atom.owner_rank = source_rank;
                owned.push_back(atom);
            }
        }
        const ModuleBase::Matrix3 inverse = lattice.Inverse();
        const std::vector<std::string> labels(1, "X");
        const std::vector<double> masses(1, 1.0);
        const std::vector<std::int64_t> counts(1, 4);
        cell.initialize_from_owned_atoms(lattice, inverse, 1.0, 1.0, 4, owned, labels, masses, counts, 0.0, domain);
        cell.set_backing_unitcell(backing);
        decomposition.init(domain, lattice, 1.0, 0.0, 0.0);
        cell.set_neighbor_cutoff(0.05);
        parameters.md_dt = ModuleBase::AU_to_FS;
        parameters.md_tfirst = -1.0;
        parameters.md_tlast = -1.0;
    }

    ModuleBase::Vector3<double> velocity_for(int index, int step) const
    {
        if (step != 0)
        {
            return ModuleBase::Vector3<double>(0.0, 0.01, 0.0);
        }
        if (index == 0)
        {
            return ModuleBase::Vector3<double>(0.02, 0.6, 0.0);
        }
        if (index == 1)
        {
            return ModuleBase::Vector3<double>(-0.02, -0.6, 0.0);
        }
        return ModuleBase::Vector3<double>(-1.0e-21, -2.0e-21, -3.0e-21);
    }

    void expect_local_state(const LocalAtom &atom)
    {
        const int index = atom.type_index;
        const Atom &reference = reference_types[0];
        SCOPED_TRACE(index);
        for (int axis = 0; axis < 3; ++axis)
        {
            EXPECT_DOUBLE_EQ(atom.frac[axis], reference.taud[index][axis]);
            EXPECT_DOUBLE_EQ(atom.displacement[axis], reference.dis[index][axis]);
            EXPECT_EQ(atom.boundary_shift[axis], reference.boundary_shift[index][axis]);
        }
    }

    void expect_backing_state(const bool positions_updated)
    {
        const Atom &actual = backing_types[0];
        const Atom &reference = reference_types[0];
        EXPECT_EQ(backing.ionic_position_updated, positions_updated);
        for (int index = 0; index < 4; ++index)
        {
            SCOPED_TRACE(index);
            for (int axis = 0; axis < 3; ++axis)
            {
                EXPECT_DOUBLE_EQ(actual.taud[index][axis], reference.taud[index][axis]);
                EXPECT_DOUBLE_EQ(actual.tau[index][axis], reference.tau[index][axis]);
                EXPECT_DOUBLE_EQ(actual.dis[index][axis], reference.dis[index][axis]);
                EXPECT_EQ(actual.boundary_shift[index][axis], reference.boundary_shift[index][axis]);
            }
        }
    }
};

TEST_F(MdBoundaryTest, UnspecifiedFinalTemperatureFollowsMeasuredInitialTemperature)
{
    backing_types[0].mass = 4.0;
    backing_types[0].vel[0].set(0.1, 0.0, 0.0);
    backing_types[0].vel[1].set(-0.1, 0.0, 0.0);
    TemperatureProbe integrator(parameters, cell);
    EXPECT_GT(integrator.initial_target(), 0.0);
    EXPECT_DOUBLE_EQ(integrator.final_target(), integrator.initial_target());
}

TEST_F(MdBoundaryTest, UnspecifiedFinalTemperatureFollowsRestartTemperature)
{
    const std::string restart_file = testing::TempDir() + "Restart_md.txt";
    const double restart_temperature = 300.0 / ModuleBase::Hartree_to_K;
    if (domain.rank() == 0)
    {
        std::ofstream file(restart_file.c_str());
        ASSERT_TRUE(file.good());
        file << "2\n" << restart_temperature << '\n';
    }
    int ready = 1;
    domain.sum(&ready, 1);
    parameters.md_restart = true;
    TemperatureProbe integrator(parameters, cell);
    PositionStateSolver solver;
    const std::string readin_dir = testing::TempDir();
    integrator.restart(readin_dir);
    integrator.setup(&solver, decomposition);
    EXPECT_NEAR(integrator.initial_target(), restart_temperature, 1.0e-8);
    EXPECT_DOUBLE_EQ(integrator.final_target(), integrator.initial_target());
    if (domain.rank() == 0)
    {
        std::remove(restart_file.c_str());
    }
}

TEST_F(MdBoundaryTest, PrintMdStepWithoutStress)
{
    const int rank = domain.rank();
    MD_base integrator(parameters, false, true, rank, cell);
    integrator.step_ = 2;
    integrator.step_rst_ = 3;
    const std::string filename = testing::TempDir() + "md_step_without_stress.log";
    std::ofstream output;
    if (rank == 0)
    {
        output.open(filename.c_str());
        EXPECT_TRUE(output.is_open());
    }
    integrator.print_md(output, false);
    if (rank == 0)
    {
        output.close();
        std::ifstream input(filename.c_str());
        const std::string log((std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>());
        EXPECT_NE(log.find("MD STEP: 6"), std::string::npos);
        EXPECT_NE(log.find("Energy (Ry)"), std::string::npos);
        EXPECT_EQ(log.find("VIRIAL (kbar)"), std::string::npos);
        std::remove(filename.c_str());
    }
}

TEST_F(MdBoundaryTest, MatchesLegacyWrappingThroughMigrationAndRepeatedSync)
{
    const int rank = domain.rank();
    MD_base integrator(parameters, false, true, rank, cell);
    std::ofstream log;
    for (int step = 0; step < 2; ++step)
    {
        SCOPED_TRACE(step);
        for (int index = 0; index < 4; ++index)
        {
            ModuleBase::Vector3<double> displacement = velocity_for(index, step);
            for (int axis = 0; axis < 3; ++axis)
            {
                if (!reference_types[0].mbl[index][axis])
                {
                    displacement[axis] = 0.0;
                }
            }
            reference_types[0].taud[index] += displacement;
            reference_types[0].dis[index] = displacement;
        }
        unitcell::periodic_boundary_adjustment(reference_types.data(), lattice, 1);
        for (LocalAtom &atom : cell.owned_atoms())
        {
            const int index = atom.type_index;
            atom.vel = velocity_for(index, step);
        }
        integrator.first_half(log);
        for (const LocalAtom &atom : cell.owned_atoms())
        {
            expect_local_state(atom);
        }
        // Before migration, rank zero and the other nonowners can be empty.
        backing.ionic_position_updated = false;
        cell.sync_backing_unitcell(true);
        expect_backing_state(true);
        decomposition.migrate_owned_atoms(cell);
        int migrated = 0;
        for (const LocalAtom &atom : cell.owned_atoms())
        {
            expect_local_state(atom);
            const int owner = decomposition.owner_rank_from_frac(atom.frac);
            EXPECT_EQ(atom.owner_rank, owner);
            if (owner != domain.size() - 1)
            {
                ++migrated;
            }
        }
        const int global_migrated = domain.sum(migrated);
        if (domain.size() > 1)
        {
            EXPECT_GT(global_migrated, 0);
        }
        for (const LocalAtom &ghost : cell.ghost_atoms())
        {
            expect_local_state(ghost);
        }
        // Repeated publication of the same MD state preserves the boundary displacement.
        for (int repeat = 0; repeat < 2; ++repeat)
        {
            const bool positions_updated = repeat == 0;
            if (positions_updated)
            {
                backing.ionic_position_updated = false;
            }
            cell.sync_backing_unitcell(positions_updated);
            expect_backing_state(true);
        }
        const int crossing = step == 0 ? 1 : 0;
        EXPECT_EQ(backing_types[0].boundary_shift[0].x, -crossing);
        EXPECT_EQ(backing_types[0].boundary_shift[1].x, crossing);
        EXPECT_EQ(backing_types[0].boundary_shift[2].norm2(), 0);
        EXPECT_EQ(backing_types[0].boundary_shift[3].norm2(), 0);
    }
}

TEST_F(MdBoundaryTest, InitialForceEvaluationDoesNotAdvancePositionUpdateState)
{
    const int rank = domain.rank();
    MD_base integrator(parameters, false, true, rank, cell);
    PositionStateSolver solver;
    backing.ionic_position_updated = false;
    integrator.setup(&solver, decomposition);
    ASSERT_EQ(solver.observed_position_updates.size(), 1u);
    EXPECT_FALSE(solver.observed_position_updates[0]);
    // The legacy setup marks the state only after the first force evaluation.
    EXPECT_TRUE(backing.ionic_position_updated);

    backing.ionic_position_updated = false;
    for (LocalAtom &atom : cell.owned_atoms())
    {
        const int index = atom.type_index;
        atom.vel = velocity_for(index, 0);
    }
    std::ofstream log;
    integrator.first_half(log);
    const bool positions_updated = true;
    MD_func::force_virial(
        &solver, 1, positions_updated, cell, decomposition, integrator.potential, false, integrator.virial);
    ASSERT_EQ(solver.observed_position_updates.size(), 2u);
    EXPECT_TRUE(solver.observed_position_updates[1]);
}

TEST_F(MdBoundaryTest, RestartedSetupDoesNotAdvancePositionUpdateState)
{
    const int rank = domain.rank();
    MD_base integrator(parameters, false, true, rank, cell);
    PositionStateSolver solver;
    // Simulate a restarted run: the global step (step_ + step_rst_) is already
    // nonzero at the first force evaluation, but no drift happened in this
    // run, so the charge-extrapolation history must not advance.
    integrator.step_rst_ = 2;
    backing.ionic_position_updated = false;
    integrator.setup(&solver, decomposition);
    ASSERT_EQ(solver.observed_position_updates.size(), 1u);
    EXPECT_FALSE(solver.observed_position_updates[0]);
    // The solver still receives the local step so that its istep == 0
    // initialization branches (init_chg dmk/dmr/hr, init_wfc file) fire on the
    // first force evaluation of a restarted run.
    ASSERT_EQ(solver.observed_steps.size(), 1u);
    EXPECT_EQ(solver.observed_steps[0], 0);
}

TEST_F(MdBoundaryTest, InitialSyncPreservesPositionUpdateState)
{
    for (int index = 0; index < 4; ++index)
    {
        backing_types[0].boundary_shift[index].set(7, 8, 9);
        backing_types[0].dis[index].set(7.0, 8.0, 9.0);
    }
    const bool positions_updated = false;
    for (const bool initial_state : {false, true})
    {
        backing.ionic_position_updated = initial_state;
        cell.sync_backing_unitcell(positions_updated);
        expect_backing_state(initial_state);
    }
}

TEST_F(MdBoundaryTest, VelocitySyncPublishesCurrentMdState)
{
    const ModuleBase::Vector3<double> accepted(0.1, -0.2, 0.3);
    for (int index = 0; index < 4; ++index)
    {
        backing_types[0].vel[index] = accepted;
    }
    backing.ionic_position_updated = false;
    for (int step = 0; step < 2; ++step)
    {
        for (LocalAtom &atom : cell.owned_atoms())
        {
            atom.vel = velocity_for(atom.type_index, step);
        }
        const bool positions_updated = step == 0;
        cell.sync_backing_unitcell(positions_updated);
        EXPECT_TRUE(backing.ionic_position_updated);
        for (int index = 0; index < 4; ++index)
        {
            const ModuleBase::Vector3<double> current = velocity_for(index, step);
            EXPECT_DOUBLE_EQ((backing_types[0].vel[index] - current).norm2(), 0.0);
        }
    }
}
} // namespace

#ifdef __MPI
int main(int argc, char **argv)
{
    int process_count = 1;
    int thread_count = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, process_count, thread_count, rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    ::testing::InitGoogleTest(&argc, argv);
    const int local_result = RUN_ALL_TESTS();
    const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
    const int result = domain.max(local_result);
    Parallel_Global::finalize_mpi();
    return result;
}
#endif

#ifndef __MPI
#include "source_base/constants.h"
#include "source_base/parallel_cell.h"
#include "source_md/md_base.h"

#include <gtest/gtest.h>

#include <fstream>
#include <vector>

namespace
{
MDCell make_position_test_cell()
{
    ModuleBase::Matrix3 lattice;
    lattice.e11 = 1.0;
    lattice.e22 = 1.0;
    lattice.e33 = 1.0;
    const ModuleBase::Matrix3 inverse = lattice.Inverse();
    const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
    std::vector<LocalAtom> atoms(2);
    for (int i = 0; i < 2; ++i)
    {
        atoms[i].type_index = i;
        atoms[i].mass = 1.0;
        atoms[i].mbl.set(1, 1, 1);
        atoms[i].frac.set(0.25, 0.5, 0.75);
        atoms[i].cart = atoms[i].frac * lattice;
    }
    const std::vector<std::string> labels(1, "X");
    const std::vector<double> masses(1, 1.0);
    const std::vector<std::int64_t> counts(1, 2);
    MDCell cell;
    cell.initialize_from_owned_atoms(lattice, inverse, 1.0, 1.0, 2, atoms, labels, masses, counts, 0.0, domain);
    return cell;
}

TEST(MdPositionTest, TinyNegativeDisplacementRemainsInsideHalfOpenCell)
{
    MDCell cell = make_position_test_cell();
    MD_para parameters;
    parameters.md_dt = ModuleBase::AU_to_FS;
    parameters.md_tfirst = 0.0;
    parameters.md_tlast = 0.0;
    MD_base integrator(parameters, false, true, 0, cell);
    LocalAtom &moving = cell.owned_atoms()[0];
    moving.frac.set(0.0, 0.0, 0.0);
    moving.cart.set(0.0, 0.0, 0.0);
    moving.vel.set(-1.0e-21, -2.0e-21, -3.0e-21);
    std::ofstream log;
    integrator.first_half(log);
    for (int axis = 0; axis < 3; ++axis)
    {
        EXPECT_GE(moving.frac[axis], 0.0);
        EXPECT_LT(moving.frac[axis], 1.0);
        EXPECT_DOUBLE_EQ(moving.frac[axis], 0.0);
        EXPECT_DOUBLE_EQ(moving.cart[axis], 0.0);
        EXPECT_EQ(moving.boundary_shift[axis], 0);
        EXPECT_DOUBLE_EQ(moving.displacement[axis], moving.vel[axis]);
    }
}

TEST(MdPositionTest, FiniteBoundaryCrossingsAndFrozenComponentsKeepTheirPositions)
{
    MDCell cell = make_position_test_cell();
    MD_para parameters;
    parameters.md_dt = ModuleBase::AU_to_FS;
    parameters.md_tfirst = 0.0;
    parameters.md_tlast = 0.0;
    MD_base integrator(parameters, false, true, 0, cell);
    cell.owned_atoms()[0].vel.set(-0.5, 0.75, -1.25);
    cell.owned_atoms()[1].mbl.set(0, 0, 0);
    cell.owned_atoms()[1].vel.set(-0.5, 1.75, -1.25);
    std::ofstream log;
    integrator.first_half(log);
    const LocalAtom &moving = cell.owned_atoms()[0];
    EXPECT_DOUBLE_EQ(moving.frac.x, 0.75);
    EXPECT_DOUBLE_EQ(moving.frac.y, 0.25);
    EXPECT_DOUBLE_EQ(moving.frac.z, 0.5);
    EXPECT_EQ(moving.boundary_shift.x, 1);
    EXPECT_EQ(moving.boundary_shift.y, -1);
    EXPECT_EQ(moving.boundary_shift.z, 1);
    const LocalAtom &frozen = cell.owned_atoms()[1];
    EXPECT_DOUBLE_EQ(frozen.frac.x, 0.25);
    EXPECT_DOUBLE_EQ(frozen.frac.y, 0.5);
    EXPECT_DOUBLE_EQ(frozen.frac.z, 0.75);
}
TEST(MdPositionTest, ExactUpperBoundaryIsWrappedAndTheNextStepClearsItsShift)
{
    MDCell cell = make_position_test_cell();
    MD_para parameters;
    parameters.md_dt = ModuleBase::AU_to_FS;
    parameters.md_tfirst = 0.0;
    parameters.md_tlast = 0.0;
    MD_base integrator(parameters, false, true, 0, cell);
    LocalAtom &moving = cell.owned_atoms()[0];
    moving.vel.set(0.75, 0.0, 0.0);
    std::ofstream log;
    integrator.first_half(log);
    EXPECT_DOUBLE_EQ(moving.frac.x, 0.0);
    EXPECT_DOUBLE_EQ(moving.displacement.x, 0.75);
    EXPECT_EQ(moving.boundary_shift.x, -1);
    moving.vel.set(0.0, 0.0, 0.0);
    integrator.first_half(log);
    EXPECT_DOUBLE_EQ(moving.frac.x, 0.0);
    EXPECT_DOUBLE_EQ(moving.displacement.x, 0.0);
    EXPECT_EQ(moving.boundary_shift.x, 0);
}

TEST(MdPositionTest, RejectsMovementBeyondTheLegacySingleCellRange)
{
    MDCell cell = make_position_test_cell();
    MD_para parameters;
    parameters.md_dt = ModuleBase::AU_to_FS;
    parameters.md_tfirst = 0.0;
    parameters.md_tlast = 0.0;
    MD_base integrator(parameters, false, true, 0, cell);
    LocalAtom &moving = cell.owned_atoms()[0];
    std::ofstream log;
    for (const double velocity : {-1.5, 2.0})
    {
        moving.frac.x = 0.25;
        moving.vel.x = velocity;
        EXPECT_EXIT(integrator.first_half(log), testing::ExitedWithCode(1), "");
    }
}
} // namespace

#endif
