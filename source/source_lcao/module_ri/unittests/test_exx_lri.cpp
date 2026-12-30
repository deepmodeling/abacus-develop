#include "../exx_lri_interface.h"
#include "source_base/parallel_global.h"
#include <gtest/gtest.h>

// The signature reads the grid directly and never performs symmetry reduction.
void ModuleCell::ReciprocalGrid::renew(const int&) { FAIL(); }
void K_Vectors::renew(const int&) { FAIL(); }
void K_Vectors::reduce_by_symmetry(const UnitCell&, const ModuleSymmetry::Symmetry&, bool,
                                   std::string&, bool&, int, std::ofstream&) { FAIL(); }

namespace
{
int rebuilds = 0;
}

// Count entries to the expensive overload, leaving the public cache path intact.
template <>
void Exx_LRI<double>::cal_exx_ions(const UnitCell&, bool, bool, bool, bool)
{
    ++rebuilds;
}

LCAO_Orbitals::LCAO_Orbitals() = default;
LCAO_Orbitals::~LCAO_Orbitals() = default;

template <>
void Exx_LRI<double>::rebuild_coulomb(const UnitCell&, const LCAO_Orbitals&,
                                       const CoulombSettings&, bool)
{
}

TEST(ExxOuterLoop, DistinguishesConvergenceAtTheStepLimit)
{
    using Interface = Exx_LRI_Interface<double, double>;
    using Status = Interface::OuterLoopStatus;
    const size_t limit = 1;
    EXPECT_EQ(Interface::check_outer_loop(0, limit, 1, 0.0, 1e-6), Status::iterate);
    EXPECT_EQ(Interface::check_outer_loop(1, limit, 2, 1e-3, 1e-6), Status::exhausted);
    EXPECT_EQ(Interface::check_outer_loop(1, limit, 1, 1e-3, 1e-6), Status::converged);
    EXPECT_EQ(Interface::check_outer_loop(1, limit, 2, 1e-7, 1e-6), Status::converged);
}

class IonCacheTest : public testing::Test
{
  protected:
    void SetUp() override
    {
        rebuilds = 0;
        cell.lat0 = 1;
        cell.omega = 1;
        cell.nat = 1;
        cell.iat2it = {0};
        cell.iat2ia = {0};
        atom.tau.resize(1);
        cell.atoms = &atom;
        cell.set_atom_flag = false;
        kv.nmp[0] = kv.nmp[1] = kv.nmp[2] = 1;
        engine.p_kv = &kv;
        engine.mpi_comm = MPI_COMM_WORLD;
        engine.exx_lri.set_parallel(MPI_COMM_WORLD, {{0, {0., 0., 0.}}},
                                    {{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}}, {1, 1, 1});
    }

    void check(int expected)
    {
        engine.cal_exx_ions(cell, input, false);
        EXPECT_EQ(expected, rebuilds);
        engine.cal_exx_ions(cell, input, false);
        EXPECT_EQ(expected, rebuilds);
    }

    Input_para input{};
    Atom atom;
    UnitCell cell;
    K_Vectors kv;
    Exx_LRI<double> engine{Exx_Info_RI{}};
};

TEST_F(IonCacheTest, DisplacementAndReturn)
{
    check(1);
    atom.tau[0].x += 0.01;
    check(2);
    atom.tau[0].x -= 0.01;
    check(3);
}

TEST_F(IonCacheTest, UnfoldedImages)
{
    EXPECT_NE(ExxLriDetail::IonCache::signature(cell, kv, 1, false, false, false),
              ExxLriDetail::IonCache::signature(cell, kv, 1, false, false, true));
}

TEST_F(IonCacheTest, CoulombRefresh)
{
    check(1);
    LCAO_Orbitals orbitals;
    Exx_LRI<double>::CoulombSettings settings;
    settings[Conv_Coulomb_Pot_K::Coulomb_Method::Center2].first = true;
    engine.refresh_coulomb(cell, orbitals, settings, false);
    check(2);
}

TEST_F(IonCacheTest, ReplacingPacks)
{
    check(1);
    RI::Tensor<double> c({1, 1, 1});
    c.ptr()[0] = 1.;
    engine.reset_Cs({{0, {{{0, {0, 0, 0}}, c}}}});
    check(2);
    RI::Tensor<double> v({1, 1});
    v.ptr()[0] = 1.;
    engine.reset_Vs({{0, {{{0, {0, 0, 0}}, v}}}});
    check(3);
}

TEST_F(IonCacheTest, WritableAccessOnOneRank)
{
    check(1);
    if (RI::MPI_Wrapper::mpi_get_rank(MPI_COMM_WORLD) == 0)
    {
        engine.get();
    }
    engine.cal_exx_ions(cell, input, false);
    EXPECT_EQ(2, rebuilds);
    engine.cal_exx_ions(cell, input, false);
    EXPECT_EQ(3, rebuilds);
}

int main(int argc, char** argv)
{
    int processes = 1;
    int threads = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, processes, threads, rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    ::testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}
