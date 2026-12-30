#include "source_lcao/module_rt/occupied_lowdin.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_global.h"

#include <algorithm>
#include <cmath>
#include <gtest/gtest.h>

namespace
{
using Complex = std::complex<double>;

void check_metric(int n, int context, bool compact, bool equal)
{
    Parallel_Blkcyclic layout;
    layout.set(n, n, 16, context);
    std::vector<Complex> overlap(std::max<std::size_t>(1, layout.size()));
    std::vector<Complex> input(overlap.size());
    std::vector<Complex> expected(overlap.size());
    module_rt::OccupiedBands bands;
    for (int i = 0; i < n; ++i)
    {
        bands.indices.push_back(i);
        const double weight = equal || i == 0 ? 1.0 : 0.25;
        bands.weights.push_back(weight);
    }
    // A shear across the first and last column. In orthonormal coordinates
    // the polar factor has diagonal a/r and off-diagonal i/(2*r).
    const double a = equal ? 2.0 : 5.0;
    const double r = std::sqrt(a * a + 0.25);
    for (int j = 0; j < layout.ncloc(); ++j)
    {
        const int col = layout.icglb(j);
        for (int i = 0; i < layout.nrloc(); ++i)
        {
            const int row = layout.irglb(i);
            const int pos = i + j * layout.desc()[8];
            const double scale = row == 0 ? 0.5 : 1.0;
            if (row == col)
            {
                overlap[pos] = 1.0 / (scale * scale);
                input[pos] = scale;
                expected[pos] = (row == 0 || row == n - 1) ? scale * a / r : scale;
            }
            if (row == 0 && col == n - 1)
            {
                input[pos] = Complex(0, 0.5 * scale);
                expected[pos] = input[pos] / r;
            }
            if (col == 0 && row == n - 1)
            {
                expected[pos] = Complex(0, 0.5 / r);
            }
        }
    }
    module_rt::OccupiedLowdinWorkspace workspace;
    for (int repeat = 0; repeat < 2; ++repeat)
    {
        std::vector<Complex> output(input);
        workspace.correct(layout, layout, bands, overlap.data(), output.data());
        double worst = 0;
        for (std::size_t k = 0; k < output.size(); ++k)
        {
            worst = std::max(worst, std::abs(output[k] - expected[k]));
        }
        EXPECT_LT(worst, 1e-12);
    }
    const std::size_t eigen_queries = compact ? 0 : 1;
    const std::size_t svd_queries = compact || equal ? 0 : 1;
    EXPECT_EQ(workspace.eigensystem_workspace_queries(), eigen_queries);
    EXPECT_EQ(workspace.svd_workspace_queries(), svd_queries);
}

TEST(OccupiedLowdin, BoundaryAndUnequalWeights)
{
    Parallel_Blkcyclic grid;
    grid.init(32, 32, 2, MPI_COMM_WORLD, false);
    check_metric(3, grid.ictxt(), true, false);
    check_metric(256, grid.ictxt(), true, false);
    check_metric(257, grid.ictxt(), false, false);
    check_metric(257, grid.ictxt(), false, true);
}

TEST(OccupiedLowdin, IndependentMatrixGroups)
{
    MPICommGroup groups(MPI_COMM_WORLD);
    if (groups.gsize < 4 || groups.gsize % 2 != 0) { return; }
    groups.divide_group_comm(2);
    Parallel_Blkcyclic grid;
    grid.init(32, 32, 2, groups.group_comm, false);
    // The second group starts at a nonzero world rank. Its collective
    // sequence and band count must be independent of the first group.
    const int width = 257 + 2 * groups.my_group;
    const bool equal = groups.my_group == 0;
    check_metric(width, grid.ictxt(), false, equal);
}

TEST(OccupiedLowdin, PermutingNonRootRanksKeepsDistributedSolve)
{
    if (Parallel_Common::comm_size(MPI_COMM_WORLD) != 4) { return; }
    int order[] = {0, 3, 1, 2};
    int context = Csys2blacs_handle(MPI_COMM_WORLD);
    Cblacs_gridmap(&context, order, 2, 2, 2);
    check_metric(257, context, false, false);
    Cblacs_gridexit(context);
}

TEST(OccupiedLowdin, DisplacedWorldRootUsesSingleOwner)
{
    const int size = Parallel_Common::comm_size(MPI_COMM_WORLD);
    if (size == 1) { return; }
    std::vector<int> order(size);
    for (int i = 0; i < size; ++i)
    {
        order[i] = size - i - 1;
    }
    int context = Csys2blacs_handle(MPI_COMM_WORLD);
    const int rows = size == 4 ? 2 : 1;
    Cblacs_gridmap(&context, order.data(), rows, rows, size / rows);
    check_metric(257, context, true, false);
    Cblacs_gridexit(context);
}

TEST(OccupiedLowdin, OnlySelectedColumnsChangeForFullOutput)
{
    Parallel_Blkcyclic layout;
    layout.init(3, 3, 1, MPI_COMM_WORLD, false);
    std::vector<Complex> overlap(layout.size());
    std::vector<Complex> input(layout.size());
    for (int j = 0; j < layout.ncloc(); ++j)
    {
        for (int i = 0; i < layout.nrloc(); ++i)
        {
            const int pos = i + j * layout.nrloc();
            if (layout.irglb(i) == layout.icglb(j))
            {
                overlap[pos] = 1.0;
                input[pos] = 2.0;
            }
        }
    }
    module_rt::OccupiedLowdinWorkspace workspace;
    const module_rt::OccupiedBands bands{{0, 2}, {0.6, 0.4}};
    workspace.correct(layout, layout, bands, overlap.data(), input.data());
    for (int j = 0; j < layout.ncloc(); ++j)
    {
        for (int i = 0; i < layout.nrloc(); ++i)
        {
            const bool diagonal = layout.irglb(i) == layout.icglb(j);
            const double norm = layout.icglb(j) == 1 ? 2.0 : 1.0;
            const double expected = diagonal ? norm : 0.0;
            EXPECT_NEAR(std::abs(input[i + j * layout.nrloc()] - expected), 0.0, 1e-13);
        }
    }
}
} // namespace

int main(int argc, char** argv)
{
    int nproc = 1;
    int nthread = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, nproc, nthread, rank);
#ifdef __MPI
    // This numerical test creates no application pools; the shared finalizer owns these handles.
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
