#include "../nao_pdos.h"
#include "source_base/constants.h"
#include "source_base/parallel_global.h"
#include <gtest/gtest.h>
#include <cmath>
#include <cstdio>

namespace
{
int test_rank = 0;
int test_processes = 1;
}

class NaoPdosTest : public testing::Test
{
  protected:
    UnitCell cell;
    std::string directory;
    std::string path;
    std::ofstream log;

    void SetUp() override
    {
        directory = testing::TempDir();
        path = directory + "test_nao_pdos.orb";
        cell.ntype = 1;
        cell.nat = 2;
        cell.atoms = new Atom[1];
        cell.set_atom_flag = true;
        cell.atoms[0].na = 2;
        cell.atoms[0].tau = {{0.0, 0.0, 0.0}, {0.25, 0.125, 0.0}};
        cell.orbital_fn = {"test_nao_pdos.orb"};
        cell.omega = 1000.0;
        cell.tpiba = 0.5;
        if (test_rank != 0) { return; }
        std::ofstream out(path);
        out << "Element Si\nEnergy Cutoff(Ry) 100\nLmax 1\nNumber of Sorbital--> 2\nNumber of Porbital--> 1\nMesh 101\ndr 0.05\n";
        for (int irad = 0; irad < 3; ++irad)
        {
            const int l = irad == 2 ? 1 : 0;
            const int zeta = irad == 1 ? 1 : 0;
            out << "Type L N\n0 " << l << ' ' << zeta << '\n';
            for (int ir = 0; ir < 101; ++ir)
            {
                const double r = ir * 0.05;
                const double value = irad == 2 ? r * std::exp(-r) : (irad + 1) * std::exp(-r);
                out << value << ' ';
            }
            out << '\n';
        }
    }
    void TearDown() override
    {
        if (test_rank == 0) { std::remove(path.c_str()); }
    }
};

TEST_F(NaoPdosTest, KeepsAllZetasAndRealHarmonicLabels)
{
    projectors::NaoPdos nao;
    nao.build(cell, directory, 2.0, 0.05, test_rank, log);
    const std::vector<projectors::PdosOrbital>& orbitals = nao.orbitals();
    ASSERT_EQ(orbitals.size(), 10u);
    for (int atom = 0; atom < 2; ++atom)
    {
        for (int iw = 0; iw < 5; ++iw) { EXPECT_EQ(orbitals[5 * atom + iw].atom, atom); }
        EXPECT_EQ(orbitals[5 * atom].zeta, 0);
        EXPECT_EQ(orbitals[5 * atom + 1].zeta, 1);
        for (int m = 0; m < 3; ++m)
        {
            EXPECT_EQ(orbitals[5 * atom + 2 + m].l, 1);
            EXPECT_EQ(orbitals[5 * atom + 2 + m].m, m);
        }
    }
    const std::vector<ModuleBase::Vector3<double>> empty;
    EXPECT_TRUE(nao.evaluate(cell, empty).empty());
}

TEST_F(NaoPdosTest, FourierOrbitalsHaveAtomicPhaseAndCartesianPChannels)
{
    projectors::NaoPdos nao;
    nao.build(cell, directory, 2.0, 0.05, test_rank, log);
    const std::vector<ModuleBase::Vector3<double>> gk = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
    const std::vector<std::complex<double>> phi = nao.evaluate(cell, gk);
    ASSERT_EQ(phi.size(), 30u);
    EXPECT_GT(std::abs(phi[0]), 0.0);
    for (int iw = 0; iw < 5; ++iw)
    {
        for (int ig = 0; ig < 3; ++ig)
        {
            const double angle = -ModuleBase::TWO_PI * (gk[ig] * cell.atoms[0].tau[1]);
            const std::complex<double> phase(std::cos(angle), std::sin(angle));
            EXPECT_NEAR(std::abs(phi[3 * (iw + 5) + ig] - phi[3 * iw + ig] * phase), 0.0, 1e-13);
        }
    }
    EXPECT_NEAR(std::abs(phi[3 * 2 + 1]), 0.0, 1e-13); // pz along Gx
    EXPECT_GT(std::abs(phi[3 * 3 + 1]), 1e-5);         // px along Gx
    EXPECT_NEAR(std::abs(phi[3 * 4 + 1]), 0.0, 1e-13); // py along Gx
}

// Orbital-format rejection is covered by the shared reader's own tests.
int main(int argc, char** argv)
{
    testing::InitGoogleTest(&argc, argv);
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, test_processes, threads, test_rank);
#ifdef __MPI
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    int pool_info[6] = {0};
    const int one = 1;
    Parallel_Global::init_pools(test_processes, test_rank, one, one,
        pool_info[0], pool_info[1], pool_info[2], pool_info[3], pool_info[4], pool_info[5]);
#endif
    const int status = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return status;
}
