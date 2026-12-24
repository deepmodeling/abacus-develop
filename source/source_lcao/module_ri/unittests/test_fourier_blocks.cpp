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
    int iat2it[16] = {};
    int nat = 1;
    double lat0 = 1.;
    ModuleBase::Matrix3 latvec{4., .1, 0., 0., 5., 0., 0., 0., 5.};
    int get_index_abfs_size(int) const { return 1; }
};
}

TEST(FourierBlocks, RejectMissingLibraryBeforeCreatingHandle)
{
    rirs::QuadratureLibrary workspace;
    EXPECT_THROW(workspace.open(nullptr), std::invalid_argument);
    EXPECT_THROW(workspace.open(""), std::invalid_argument);
    EXPECT_THROW(workspace.open("/nonexistent/rirs-quadrature.so"), std::runtime_error);
    EXPECT_FALSE(workspace.lib);
    EXPECT_EQ(workspace.handle, nullptr);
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

TEST(FourierBlocks, TranslatedAndDirectAdjointsAgree)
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
    cell.nat = 16;
    cell.latvec = ModuleBase::Matrix3(16.,0.,0.,0.,1.,0.,0.,0.,1.);
    rirs::Geometry g(cell, cell);
    rirs::GammaWaves waves;
    for (int i = 0; i < cell.nat; ++i)
    {
        g.centers.emplace_back(i, 0., 0.);
        g.images.push_back({i, {0,0,0}});
        waves.indices.push_back({i,0,0});
        waves.vectors.emplace_back(2*M_PI*i/cell.nat, 0., 0.);
    }
    const std::vector<std::vector<std::vector<int>>> basis = {{{0}}};
    rirs::GammaRadials radial;
    radial.table.assign(2200, {1.,0.});
    const rirs::GammaProjector pack(waves, radial, 16., .2, true, true, basis);
    const rirs::distributed::ProcessGrid shape(rank, ranks, cell.nat, cell.nat);
    const rirs::Row metric = rirs::distributed::fourier_blocks(g, g.centers, pack, shape, nullptr);
    rirs::Row adjoint(metric.size());
    for (size_t i = 0; i < adjoint.size(); ++i) adjoint[i] = std::cos(double(i));
    rirs::Row response = rirs::distributed::fourier_blocks(g, g.centers, pack, shape, &adjoint);
    g.rectangular = false;
    const rirs::Row direct = rirs::distributed::fourier_blocks(g, g.centers, pack, shape, nullptr);
    rirs::Row reference = rirs::distributed::fourier_blocks(g, g.centers, pack, shape, &adjoint);
    rirs::sum_blocks(response.data(), response.size());
    rirs::sum_blocks(reference.data(), reference.size());
    ASSERT_EQ(metric.size(), direct.size());
    ASSERT_EQ(response.size(), reference.size());
    double error = 0.;
    for (size_t i = 0; i < direct.size(); ++i) error = std::max(error, std::abs(metric[i] - direct[i]));
    for (size_t i = 0; i < response.size(); ++i) error = std::max(error, std::abs(response[i] - reference[i]));
    Parallel_Reduce::reduce_max(error);
    if (!rank) std::printf("Fourier metric and adjoint max error %.16g\n", error);
    EXPECT_LT(error, 1.e-10);
}

TEST(FourierBlocks, ShiftedTranslationAndDefectMatchDirectComplexProjection)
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
    cell.nat = 16;
    cell.latvec = ModuleBase::Matrix3(16.,0.,0.,0.,1.,0.,0.,0.,1.);
    rirs::Geometry g(cell, cell);
    rirs::GammaWaves waves;
    const rirs::Point shift(1./3.,0.,0.);
    for (int i = 0; i < cell.nat; ++i)
    {
        const double center = i == 7 ? 7.15 : i;
        const double k = 2*M_PI*(i+shift.x)/cell.nat;
        g.centers.emplace_back(center, 0., 0.);
        g.images.push_back({i, {0,0,0}});
        waves.indices.push_back({i,0,0});
        waves.vectors.emplace_back(k, 0., 0.);
    }
    const std::vector<std::vector<std::vector<int>>> basis = {{{0}}};
    rirs::GammaRadials radial;
    radial.table.assign(2200, {1.,0.});
    const rirs::GammaProjector pack(waves, radial, 16., .2, true, false, basis);
    rirs::distributed::ProcessGrid shape(rank, ranks, cell.nat, cell.nat);
    shape.block = 3;
    rirs::Matrix metric;
    rirs::Matrix direct;
    const rirs::Matrix* empty = nullptr;
    rirs::distributed::transfer_blocks(g, g.centers, pack, shape, empty, shift, metric);
    rirs::distributed::project_blocks(g, g.centers, pack, shape, empty, direct);
    ASSERT_EQ(metric.size(), direct.size());
    rirs::Matrix adjoint(direct);
    for (rirs::Complex& entry : adjoint) entry *= .31;
    rirs::Row response = rirs::distributed::transfer_blocks(g, g.centers, pack, shape, &adjoint, shift, metric);
    rirs::Row reference = rirs::distributed::project_blocks(g, g.centers, pack, shape, &adjoint, direct);
    ASSERT_EQ(response.size(), reference.size());
    rirs::sum_blocks(response.data(), response.size());
    rirs::sum_blocks(reference.data(), reference.size());
    double error = 0.;
    for (size_t i = 0; i < direct.size(); ++i) error = std::max(error, std::abs(metric[i] - direct[i]));
    for (size_t i = 0; i < response.size(); ++i) error = std::max(error, std::abs(response[i] - reference[i]));
    Parallel_Reduce::reduce_max(error);
    if (!rank) std::printf("Shifted metric and adjoint max error %.16g\n", error);
    EXPECT_LT(error, 1.e-10);
}
