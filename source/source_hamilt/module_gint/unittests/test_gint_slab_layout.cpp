#include "../gint_grid.h"
#include "../gint_slab_layout.h"
#include "source_base/module_parallel/para_tag.h"
#include "source_base/parallel_comm.h"
#include "source_cell/unitcell.h"

#include <algorithm>
#include <complex>
#include <gtest/gtest.h>
#include <limits>
#include <vector>

namespace
{
using ModuleGint::FFTGridView;
using ModuleGint::GintSlabLayout;
using ModuleGint::SlabAxis;

Parallel::ParaWorld test_pool()
{
#ifdef __MPI
    return Parallel::ParaWorld::make_mpi(Parallel::ParaTag::pw, MPI_COMM_WORLD);
#else
    return Parallel::ParaWorld::serial(Parallel::ParaTag::pw);
#endif
}

struct UniformSlabs
{
    std::vector<int> startz;
    std::vector<int> numz;

    UniformSlabs(int ranks, int planes_per_rank) : startz(ranks), numz(ranks, planes_per_rank)
    {
        for (int p = 0; p < ranks; ++p)
        {
            startz[p] = p * planes_per_rank;
        }
    }
};

void check_fields(const Parallel::ParaWorld &pool, int pool_id, const ModuleBase::Vector3<int> &blocks)
{
    const int ranks = pool.size();
    const int rank = pool.rank();
    const ModuleBase::Vector3<int> width(2, 3, 4);
    const ModuleBase::Vector3<int> mesh(blocks.x * width.x, blocks.y * width.y, blocks.z * width.z);
    ModulePW::PW_Basis_Big pw;
#ifdef __MPI
    pw.initmpi(ranks, rank, pool.comm());
#endif
    pw.setbxyz(width.x, width.y, width.z);
    pw.initgrids(1.0, ModuleBase::Matrix3(), mesh.x, mesh.y, mesh.z);
    pw.distribute_r();
    const FFTGridView grid = ModuleGint::make_gint_grid(pw);
    ASSERT_EQ(grid.mesh, mesh);
    ASSERT_EQ(grid.blocks, blocks);
    ASSERT_EQ(grid.pool.size(), ranks);
    EXPECT_EQ(grid.pool.rank(), rank);
    EXPECT_EQ(grid.pool.tag(), Parallel::ParaTag::pw);
    EXPECT_EQ(grid.local_z_blocks(), pw.nbzp);

    // A distinct global point ID in each pool detects misplaced rows and cross-pool traffic.
    const int nrxx = pw.nrxx;
    const int offset = pool_id * pw.nxyz;
    std::vector<double> potential(nrxx);
    for (int i = 0; i < nrxx; ++i)
    {
        potential[i] = offset + (i / pw.nplane) * pw.nz + pw.startz_current + i % pw.nplane;
    }

    for (SlabAxis axis : {SlabAxis::a, SlabAxis::b, SlabAxis::c})
    {
        SCOPED_TRACE(static_cast<int>(axis));
        const GintSlabLayout layout(grid, axis);
        const int d = static_cast<int>(axis);
        EXPECT_EQ(layout.fft_size(), nrxx);
        const bool exchange = ranks > 1 && axis != SlabAxis::c && blocks[d] >= ranks && blocks.z >= ranks;
        const int split = exchange ? d : 2;
        const ModuleBase::Vector3<int> &count = layout.block_count();
        const ModuleBase::Vector3<int> &start = layout.block_start();
        for (int i = 0; i < 3; ++i)
        {
            const int base = blocks[i] / ranks;
            const int rem = blocks[i] % ranks;
            EXPECT_EQ(start[i], i == split ? rank * base + std::min(rank, rem) : 0);
            EXPECT_EQ(count[i], i == split ? base + (rank < rem) : blocks[i]);
        }

        std::vector<double> scratch;
        const double *local = layout.from_fft(potential.data(), scratch);
        EXPECT_EQ(layout.needs_transfer(), exchange);
        EXPECT_EQ(local == potential.data(), !exchange);
        EXPECT_EQ(scratch.empty(), !exchange);

        std::vector<double> contribution;
        for (int x = 0; x < count.x * width.x; ++x)
        {
            for (int y = 0; y < count.y * width.y; ++y)
            {
                const int row = (start.x * width.x + x) * mesh.y + start.y * width.y + y;
                for (int z = 0; z < count.z * width.z; ++z)
                {
                    const int point = offset + row * mesh.z + start.z * width.z + z;
                    EXPECT_EQ(local[contribution.size()], point);
                    contribution.push_back(2.0 * point + 1);
                }
            }
        }
        // GPU outputs overwrite the destination. Wavefunction cubes also
        // overwrite it, with independent real and imaginary parts at each point.
        std::vector<double> overwritten(nrxx, -1);
        layout.copy_to_fft(contribution.data(), overwritten.data());
        std::vector<std::complex<double>> wave(contribution.size());
        for (size_t i = 0; i < wave.size(); ++i)
        {
            wave[i] = {contribution[i], -local[i]};
        }
        std::vector<std::complex<double>> fft_wave(nrxx);
        layout.copy_to_fft(wave.data(), fft_wave.data());
        std::vector<double> rho(nrxx, 0.25);
        layout.add_to_fft(contribution.data(), rho.data());
        for (int i = 0; i < nrxx; ++i)
        {
            EXPECT_EQ(overwritten[i], 2.0 * potential[i] + 1);
            EXPECT_EQ(fft_wave[i], std::complex<double>(overwritten[i], -potential[i]));
            EXPECT_EQ(rho[i], 2.0 * potential[i] + 1.25);
        }
    }
}

TEST(GintSlabLayout, MapsEveryPointInBothDirections) { check_fields(test_pool(), 0, {5, 7, 11}); }

// A sheet spans two lattice directions. Give different pools different sheets
// so that using the wrong communicator for the axis decision is observable.
void check_selection(const Parallel::ParaWorld &pool, int pool_id)
{
    const int depth = 8;
    const UniformSlabs slabs(pool.size(), depth);
    const int planes = depth * pool.size();
    const ModuleBase::Vector3<int> mesh(planes, planes, planes);
    const FFTGridView grid{mesh, mesh, slabs.startz.data(), slabs.numz.data(), pool};

    Atom atom;
    UnitCell cell;
    cell.atoms = &atom;
    cell.ntype = 1;
    cell.lat0 = 1.0;
    cell.omega = 1000.0;
    cell.GGT = ModuleBase::Matrix3(0.01, 0, 0, 0, 0.01, 0, 0, 0, 0.01);
    atom.Rcut = 1.5;
    // Only the pool root sees the workload. Other ranks must use the broadcast decision.
    atom.nw = pool.rank() == 0 ? 10 : 0;
    for (int x = 0; x < planes; ++x)
    {
        // Positions outside the unit interval represent the same periodic sheet.
        for (int y = 0; y < planes; ++y)
        {
            atom.taud.emplace_back(1.0 + (x + 0.5) / planes, -1.0 + (y + 0.5) / planes, 0.125);
        }
    }
    atom.na = atom.taud.size();
    cell.nat = atom.na;
    if (pool_id != 0)
    {
        for (ModuleBase::Vector3<double> &pos : atom.taud)
        {
            std::swap(pos.x, pos.z);
        }
    }
    SlabAxis expected = pool_id == 0 && pool.size() > 1 ? SlabAxis::a : SlabAxis::c;
    EXPECT_EQ(GintSlabLayout::select_axis(grid, cell), expected);

    // If a cannot be split, the sheet normal to c must switch to b.
    FFTGridView narrow = grid;
    narrow.blocks.x = 1;
    const SlabAxis alternative = expected == SlabAxis::a ? SlabAxis::b : SlabAxis::c;
    EXPECT_EQ(GintSlabLayout::select_axis(narrow, cell), alternative);

    // Only b has distributed work when both a and c are localized.
    for (ModuleBase::Vector3<double> &pos : atom.taud)
    {
        pos.x = pos.z = 0.125;
    }
    expected = pool.size() == 1 ? SlabAxis::c : SlabAxis::b;
    EXPECT_EQ(GintSlabLayout::select_axis(grid, cell), expected);

    // Keep c for uniform periodic coverage, negligible work or no work.
    for (double cutoff : {30.0, 0.05, 0.0})
    {
        SCOPED_TRACE(cutoff);
        atom.Rcut = cutoff;
        EXPECT_EQ(GintSlabLayout::select_axis(grid, cell), SlabAxis::c);
    }
}

TEST(GintSlabLayout, SelectsAxisFromProjectedOrbitalWork) { check_selection(test_pool(), 0); }

#ifdef __MPI
TEST(GintSlabLayout, RejectsSlabsLargerThanTheMpiCountLimit)
{
    const Parallel::ParaWorld pool = test_pool();
    if (pool.size() == 1)
    {
        GTEST_SKIP() << "Requires multiple ranks";
    }
    const int blocks = pool.size() + 1;
    const int block_width = 4096 / blocks;
    if (block_width == 0)
    {
        GTEST_SKIP() << "Fixture uses at most 4096 grid points per direction";
    }
    const int n = blocks * block_width;
    // The native slab fits, but rank 0 would own two full planes along a or b.
    const int depth = std::numeric_limits<int>::max() / (n * n);
    const int nz = pool.size() * depth;
    const UniformSlabs slabs(pool.size(), depth);
    const FFTGridView grid{{n, n, nz}, {blocks, blocks, nz}, slabs.startz.data(), slabs.numz.data(), pool};
    UnitCell cell;
    EXPECT_FALSE(GintSlabLayout(grid, SlabAxis::a).needs_transfer());
    EXPECT_FALSE(GintSlabLayout(grid, SlabAxis::b).needs_transfer());
    EXPECT_EQ(GintSlabLayout::select_axis(grid, cell), SlabAxis::c);
}

TEST(GintSlabLayout, KeepsNativeLayoutWhenThereAreTooFewPlanes)
{
    const Parallel::ParaWorld pool = test_pool();
    if (pool.size() == 1)
    {
        GTEST_SKIP() << "Requires multiple ranks";
    }
    check_fields(pool, 0, {1, 7, 11});
}

TEST(GintSlabLayout, HandlesRanksWithoutFFTPlanes)
{
    check_fields(test_pool(), 0, {5, 7, 1});
}

TEST(GintSlabLayout, UsesTheGridCommunicator)
{
    MPICommGroup pool(MPI_COMM_WORLD);
    if (pool.gsize < 4)
    {
        GTEST_SKIP() << "Requires two pools with at least two ranks each";
    }
    pool.divide_group_comm(2, false);
    const Parallel::ParaWorld domain = Parallel::ParaWorld::make_mpi(Parallel::ParaTag::pw, pool.group_comm);
    check_fields(domain, pool.my_group, {5, 7, 11});
    check_selection(domain, pool.my_group);
}
#endif
} // namespace
