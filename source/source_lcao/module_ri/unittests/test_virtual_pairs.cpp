#include "../exx_lri_interface.h"
#include "../ri_rs/gamma_exchange.h"
#include "../ri_rs/virtual_pairs.h"
#include <gtest/gtest.h>

namespace
{
using namespace rirs;
using namespace rirs::bands;

TEST(VirtualPairs, FoldIndependentRows)
{
    const CellIndex period = {4, 1, 1};
    const Point origin;
    const Mesh mesh(period, origin);
    const std::vector<CellIndex> shifts = {{0, 0, 0}, {1, 0, 0}};
    const Row values = {2., 3., 4., 5.};
    const Block expected = {Scalar(2., 4.), Scalar(3., 5.)};
    const Block x = fold_samples(values, mesh, shifts, 1, 2);
    EXPECT_EQ(expected, x);
}

TEST(VirtualPairs, ComplexGammaPolarization)
{
    const CellIndex period = {1, 1, 1};
    const Point origin;
    const Mesh mesh(period, origin);
    Orbitals states;
    states.real = false;
    states.no = 1;
    states.nv = 1;
    states.m = 1;
    states.indices = {0};
    states.c = {{Scalar(1., 2.), Scalar(3., 1.)}};
    const std::vector<Pair> ov = states.pairs(mesh, 0, false);
    const Block g = integrals(states, ov, mesh, 0, 1, [](const Row& input, int n) {
        Block squares(n);
        for (int i = 0; i < n; ++i) squares[i] = input[i] * input[i];
        return squares;
    });
    ASSERT_EQ(1U, g.size());
    const Scalar expected(5., 5.);
    EXPECT_EQ(expected, g[0]);
}

TEST(VirtualPairs, RankLocalProjectionErrorReachesAllRanks)
{
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("test", MPI_COMM_WORLD);
    const int last = world.size() - 1;
    try
    {
        local_projection(world, [&]() {
            if (world.rank() == last) throw std::invalid_argument("pair integration failed");
        });
        FAIL() << "missing peer error";
    }
    catch (const std::runtime_error& e)
    {
        EXPECT_STREQ(e.what(), "pair integration failed");
    }
}

TEST(VirtualPairs, DistributedSelectedPairsAndAdjoint)
{
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("test", MPI_COMM_WORLD);
    const int rank = world.rank();
    const int ranks = world.size();
    int devices = 0;
    ASSERT_EQ(cudaSuccess, cudaGetDeviceCount(&devices));
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    ASSERT_EQ(cudaSuccess, cudaSetDevice(device));
    const distributed::ProcessGrid shape = distributed::fit_layout(rank, ranks, 2, 2);
    distributed::Grid grid(shape);
    const CellIndex period = {1, 1, 1};
    const Point origin;
    const Mesh mesh(period, origin);
    Orbitals mo;
    mo.no = 1;
    mo.nv = 2;
    mo.m = 1;
    mo.indices = {0};
    mo.c = {{2., 3., 5.}};
    const std::vector<Pair> pairs = mo.pairs(mesh, 0, false);
    const std::function<Block(const Row&, int)> quadrature = [](const Row& c, int count) {
        Block out(2 * count);
        for (int j = 0; j < count; ++j)
        {
            out[j] = c[j] * c[j];
            out[j + count] = 2. * out[j];
        }
        return out;
    };
    Block panel = pair_panel(mo, pairs, mesh, 0, 2, quadrature, grid);
    const Block expected = {6., 10., 12., 20.};
    EXPECT_EQ(expected, panel);
    Block packed;
    if (!rank) packed = {2., Scalar(0., 1.), 1.};
    transform_pairs(grid, panel, packed, 2, CUBLAS_OP_N);
    transform_pairs(grid, panel, packed, 2, CUBLAS_OP_C);
    const Block transformed = {Scalar(30., -12.), Scalar(50., -20.), Scalar(12., 6.), Scalar(20., 10.)};
    EXPECT_EQ(transformed, panel);
}

TEST(VirtualPairs, MomentumConservationAndWeight)
{
    const CellIndex period = {3, 1, 1};
    const Point origin;
    const Mesh mesh(period, origin);
    Orbitals states;
    states.real = false;
    states.no = 1;
    states.nv = 1;
    states.m = 1;
    states.indices = {2, 0, 1};
    states.c = {{2., 3.}, {4., 5.}, {6., 7.}};
    const std::vector<Pair> ov = states.pairs(mesh, 1, false);
    ASSERT_EQ(3U, ov.size());
    EXPECT_EQ(2, ov.front().i.k);
    const Block g = integrals(states, ov, mesh, 1, 1, [&](const Row& input, int n) {
        Block projected(n);
        for (int l = 0; l < 3; ++l)
        {
            const int r = mesh.opposite(l);
            for (int j = 0; j < n; ++j)
            {
                const size_t offset = 2 * (r * n + j);
                const Scalar value(input[offset], input[offset + 1]);
                projected[j] += std::norm(value) * std::conj(mesh.phases[3 + l]);
            }
        }
        return projected;
    });
    const double expected[] = {18., 10., 28.};
    for (size_t j = 0; j < g.size(); ++j)
    {
        EXPECT_NEAR(expected[j], g[j].real(), 1.e-12);
        EXPECT_NEAR(0., g[j].imag(), 1.e-12);
    }
}
}
