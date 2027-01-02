#include "source_base/parallel_global.h"
#include "source_estate/module_pot/efield.h"
#include "source_estate/module_pot/elpot.h"
#include "source_estate/module_pot/h_hartree_pw.h"
#include "source_estate/module_pot/potential_new.h"
#include "source_io/module_parameter/input_parameter.h"

#include <algorithm>
#include <cmath>
#include <gtest/gtest.h>
#include <stdexcept>

// Only the public cell/grid storage is needed by the averaging function.
UnitCell::UnitCell() {}
UnitCell::~UnitCell() {}
Magnetism::Magnetism() {}
Magnetism::~Magnetism() {}
SepPot::SepPot() {}
SepPot::~SepPot() {}
Sep_Cell::Sep_Cell() noexcept {}
Sep_Cell::~Sep_Cell() noexcept {}
Charge::Charge() {}
Charge::~Charge() {}
surchem::surchem() {}
surchem::~surchem() {}

// A constant Hartree term isolates the assembly of the local potentials.
// The averaging tests supply their grid directly.
ModuleBase::matrix elecstate::H_Hartree_pw::v_hartree(
    const UnitCell &,
    ModulePW::PW_Basis *basis,
    const int &nspin,
    const double *const *const)
{
    ModuleBase::matrix hartree(nspin, basis->nrxx);
    for (int ir = 0; ir < basis->nrxx; ++ir)
    {
        hartree(0, ir) = 2.0;
    }
    return hartree;
}
ModuleBase::matrix elecstate::Efield::add_efield(
    const UnitCell &,
    const ModulePW::PW_Basis *,
    const int &,
    const double *const *const,
    const surchem &)
{
    throw std::logic_error("unexpected dipole construction in averaging test");
}

const std::vector<double> *elecstate::Potential::isolated_electron_potential() const
{
    throw std::logic_error("unexpected PCC construction in averaging test");
}

const std::vector<double> *elecstate::Potential::find_sol_pot() const
{
    throw std::logic_error("unexpected solvation construction in averaging test");
}

namespace
{
int process_count = 1;
int process_rank = 0;

class PotGrid : public testing::Test
{
  protected:
    void set_grid(int planes)
    {
        cell.lat0_angstrom = 4.0;
        const double z_length = planes / 4.0;
        cell.latvec = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, z_length);
        basis.nx = 4;
        basis.ny = 4;
        basis.nz = planes;
        const int remainder = planes % process_count;
        const int extra = process_rank < remainder ? 1 : 0;
        basis.nplane = planes / process_count + extra;
        basis.startz_current = process_rank * (planes / process_count) + std::min(process_rank, remainder);
        basis.nrxx = basis.nx * basis.ny * basis.nplane;
#ifdef __MPI
        basis.pool_world = MPI_COMM_WORLD;
#endif
        potential.clear();
        for (int x = 0; x < basis.nx; ++x)
        {
            for (int y = 0; y < basis.ny; ++y)
            {
                for (int z = basis.startz_current; z < basis.startz_current + basis.nplane; ++z)
                {
                    const double value = 100.0 * x + 10.0 * y + z;
                    potential.push_back(value);
                }
            }
        }
    }

    void expect_average(
        int axis,
        double lower,
        double upper,
        double expected)
    {
        const double actual = elecstate::planar_pot_average(cell, basis, potential, axis, lower, upper);
        EXPECT_NEAR(actual, expected, 1.0e-12);
    }

    UnitCell cell;
    ModulePW::PW_Basis basis;
    std::vector<double> potential;
};

class PotWindowDeathTest : public PotGrid
{
  protected:
    void SetUp() override
    {
        // Re-exec the child without the MPI runtime from an earlier repetition.
        ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    }
};

TEST_F(PotWindowDeathTest, RejectsWindowOutsideCell)
{
    set_grid(20);
    EXPECT_EXIT(elecstate::checked_window_height(cell, 2, 18.5, 20.001), testing::ExitedWithCode(1), "");
}

TEST_F(PotWindowDeathTest, RejectsInvalidGrid)
{
    set_grid(5);
    basis.nx = 0;
    EXPECT_EXIT(elecstate::pot_window_planes(cell, basis, 2, 0.0, 1.0), testing::ExitedWithCode(1), "");
}

TEST_F(PotWindowDeathTest, RejectsEmptyWindow)
{
    set_grid(5);
    const double below_one = std::nextafter(1.0, 0.0);
    for (int axis = 0; axis < 3; ++axis)
    {
        EXPECT_EXIT(elecstate::pot_window_planes(cell, basis, axis, below_one, 1.0), testing::ExitedWithCode(1), "");
    }
    EXPECT_EXIT(elecstate::planar_pot_average(cell, basis, potential, 2, 0.1, 0.2), testing::ExitedWithCode(1), "");
}

struct MpiSession
{
    MpiSession()
    {
        int thread_count = 1;
        Parallel_Global::read_pal_param(0, nullptr, process_count, thread_count, process_rank);
#ifdef __MPI
        POOL_WORLD = MPI_COMM_NULL;
        KP_WORLD = MPI_COMM_NULL;
        INT_BGROUP = MPI_COMM_NULL;
        BP_WORLD = MPI_COMM_NULL;
        GRID_WORLD = MPI_COMM_NULL;
        DIAG_WORLD = MPI_COMM_NULL;
#endif
    }

#ifdef __MPI
    ~MpiSession() { Parallel_Global::finalize_mpi(); }
#endif
};

class ElectrostaticPotentialTest : public PotGrid
{
  protected:
    static void SetUpTestSuite()
    {
        // GoogleTest repeats the suite, but MPI can only be initialized once per process.
        static const MpiSession mpi;
    }
};

TEST_F(ElectrostaticPotentialTest, SccsAndPccAreAddedOnce)
{
    set_grid(5);
    Input_para input;
    input.nspin = 1;
    input.imp_sol = 2;
    Charge charge;
    surchem solvent;
    const std::vector<double> fixed(basis.nrxx, 3.0);
    const std::vector<double> pcc(basis.nrxx, 0.25);
    const std::vector<double> sccs(basis.nrxx, 0.5);
    // SCCS does not initialize the legacy delta_phi array.
    ASSERT_EQ(solvent.delta_phi, nullptr);
    const std::vector<double> result =
        elecstate::electrostatic_pot(cell, basis, charge, fixed.data(), &solvent, input, &pcc, &sccs);
    ASSERT_EQ(result.size(), static_cast<std::size_t>(basis.nrxx));
    for (const double value : result)
    {
        EXPECT_DOUBLE_EQ(value, 5.75);
    }
}

TEST_F(ElectrostaticPotentialTest, LegacySolventAndVacuumRemainUnchanged)
{
    set_grid(5);
    Input_para input;
    input.nspin = 1;
    Charge charge;
    surchem solvent;
    const std::vector<double> fixed(basis.nrxx, 3.0);
    std::vector<double> delta_phi(basis.nrxx, 0.75);
    solvent.delta_phi = delta_phi.data();
    for (int model = 0; model <= 1; ++model)
    {
        input.imp_sol = model;
        const std::vector<double> result =
            elecstate::electrostatic_pot(cell, basis, charge, fixed.data(), &solvent, input, nullptr, nullptr);
        const double expected = model == 0 ? 5.0 : 5.75;
        for (const double value : result)
        {
            EXPECT_DOUBLE_EQ(value, expected);
        }
    }
}

TEST_F(ElectrostaticPotentialTest, SolventGridMismatchIsRejected)
{
    set_grid(5);
    Input_para input;
    input.nspin = 1;
    input.imp_sol = 2;
    Charge charge;
    surchem solvent;
    const std::vector<double> fixed(basis.nrxx, 3.0);
    const std::vector<double> wrong_grid(basis.nrxx + 1, 0.5);
    EXPECT_THROW(
        elecstate::electrostatic_pot(cell, basis, charge, fixed.data(), &solvent, input, nullptr, &wrong_grid),
        std::runtime_error);
}

TEST_F(ElectrostaticPotentialTest, HalfOpenWindowsOnAllAxes)
{
    set_grid(5);
    // V = 100*x + 10*y + z; unrestricted means are x=y=1.5, z=2.
    expect_average(0, 1.0, 2.0, 117.0);
    expect_average(1, 1.0, 2.0, 162.0);
    expect_average(2, 1.0, 3.0, 166.5);
}

TEST_F(ElectrostaticPotentialTest, WindowPreflightMatchesCubePointsAtAdjacentDoubles)
{
    set_grid(5);
    const double above_one = std::nextafter(1.0, 2.0);
    for (int axis = 0; axis < 3; ++axis)
    {
        const std::pair<int, int> planes = elecstate::pot_window_planes(cell, basis, axis, 1.0, above_one);
        EXPECT_EQ(1, planes.first);
        EXPECT_EQ(2, planes.second);
    }
    expect_average(2, 1.0, above_one, 166.0);
}

TEST_F(ElectrostaticPotentialTest, NominalCellHeightIncludesLastPlane)
{
    set_grid(20);
    // The 20 angstrom Al example gives this height with ABACUS's Bohr conversion.
    cell.latvec.e33 = 19.9999920284 / cell.lat0_angstrom;
    expect_average(2, 18.5, 20.0, 184.0);
}

TEST_F(ElectrostaticPotentialTest, UnequalPartitionsUsePointCounts)
{
    set_grid(5);
    // Four ranks hold 2/1/1/1 planes; averaging rank means would be wrong.
    expect_average(2, 0.0, 5.0, 167.0);
}

TEST_F(ElectrostaticPotentialTest, EmptyLocalPlanesContributeZero)
{
    set_grid(2);
    // With four ranks, two ranks own no planes.
    if (process_rank >= 2)
    {
        EXPECT_EQ(basis.nplane, 0);
        EXPECT_TRUE(potential.empty());
    }
    expect_average(2, 0.0, 2.0, 165.5);
}

TEST_F(ElectrostaticPotentialTest, RanksOutsideWindowStillParticipate)
{
    set_grid(5);
    expect_average(2, 4.0, 5.0, 169.0);
}

TEST_F(ElectrostaticPotentialTest, TriclinicWindowsUseNormalHeights)
{
    set_grid(5);
    cell.latvec = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.75, 1.0, 0.0, 0.75, 0.75, 1.0);
    // For this cell the normal heights are 64/sqrt(409), 3.2, and 4 A.
    const double heights[3] = {64.0 / std::sqrt(409.0), 3.2, 4.0};
    const double centers[3] = {0.25, 0.25, 0.2};
    const double expected[3] = {117.0, 162.0, 166.0};
    for (int axis = 0; axis < 3; ++axis)
    {
        const double lower = (centers[axis] - 0.01) * heights[axis];
        const double upper = (centers[axis] + 0.01) * heights[axis];
        expect_average(axis, lower, upper, expected[axis]);
    }
}
} // namespace
