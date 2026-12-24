#include "source_lcao/module_ri/streaming/fourier_blocks.h"
#include <gtest/gtest.h>

namespace
{
struct OneOrbitalCell
{
    struct Atom
    {
        int nw = 1;
    };
    Atom atoms[1];
    int iat2it[1] = {0};
    int nat = 1;
    double lat0 = 1.;
    ModuleBase::Matrix3 latvec{4., .1, 0., 0., 5., 0., 0., 0., 5.};
    int get_index_abfs_size(int) const { return 1; }
};
}

TEST(FourierBlocks, DirectProjectionWithEmptyOwners)
{
    int rank;
    int ranks;
    BlacsConnector::pinfo(rank, ranks);
    int devices = 0;
    ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
    OneOrbitalCell cell;
    const rirs::Geometry g(cell, cell);
    const rirs::Points centers(1);
    const std::vector<std::vector<std::vector<int>>> basis = {{{0}}};
    rirs::GammaWaves waves;
    waves.vectors.emplace_back(0., 0., 0.);
    rirs::GammaRadials radial;
    radial.table = {{1., 0.}, {1., 0.}};
    const double omega = .2;
    const double volume = 100.;
    const rirs::GammaProjector pack(waves, radial, volume, omega, true, true, basis);
    const rirs::distributed::ProcessGrid shape(rank, ranks, 1, 1);
    const rirs::Row metric = rirs::distributed::fourier_blocks(g, centers, pack, shape, nullptr);
    const size_t expected = rank == 0 ? 1 : 0;
    ASSERT_EQ(metric.size(), expected);
    const rirs::Row adjoint(expected, 1.);
    const rirs::Row response = rirs::distributed::fourier_blocks(g, centers, pack, shape, &adjoint);
    ASSERT_EQ(response.size(), 12u);
    if (rank == 0)
    {
        EXPECT_NEAR(metric[0], 1./(4*omega*omega*volume), 1.e-13);
        for (int i = 0; i < 3; ++i) EXPECT_NEAR(response[3 + 4*i], -metric[0], 1.e-13);
    }
    else
    {
        for (const double entry : response) EXPECT_EQ(entry, 0.);
    }
}
