#include "../ri_rs/transfer_fit.h"
#include "source_base/module_external/blacs_connector.h"
#include <gtest/gtest.h>
#include <complex>
#include <functional>
#include <vector>

namespace
{
template<class T>
void check_metric(rirs::distributed::Grid& grid)
{
    const int p = 3;
    const int nr = rirs::distributed::local_count(p, grid.ir, grid.nr, grid.block);
    const int nc = rirs::distributed::local_count(p, grid.ic, grid.nc, grid.block);
    const size_t bytes = sizeof(T) * p * p;
    // The first rank owns the entire small tile. Its peers have empty
    // triangles and must still participate in a cache miss.
    const size_t tiny = grid.rank == 0 ? 0 : bytes;
    rirs::TransferMetrics<T> uncached(tiny);
    int builds = 0;
    for (int step = 1; step <= 2; ++step)
    {
        rirs::TransferMetrics<T> geometry(bytes);
        const int q = 1;
        const double length = 1. + step;
        const std::function<void(std::vector<T>&)> project = [&](std::vector<T>& v) {
            ++builds;
            v.resize(size_t(nr) * nc);
            for (int i = 0; i < nr && i < nc; ++i) v[i + size_t(i) * nr] = length * length;
        };
        std::vector<T> scratch;
        const std::vector<T> first = geometry.whitening(grid, p, q, scratch, project);
        const std::vector<T>& hit = geometry.whitening(grid, p, q, scratch, project);
        EXPECT_EQ(first, hit);
        if (!grid.rank)
        {
            EXPECT_FALSE(first.empty());
            if (!first.empty()) EXPECT_NEAR(std::abs(first.front()), 1. / length, 1.e-15);
        }
        EXPECT_EQ(builds, 3 * step - 2);
        const std::vector<T> fresh = uncached.whitening(grid, p, q, scratch, project);
        const std::vector<T>& again = uncached.whitening(grid, p, q, scratch, project);
        EXPECT_EQ(hit, fresh);
        EXPECT_EQ(hit, again);
        EXPECT_EQ(builds, 3 * step);
    }
}

TEST(TransferFit, RejectsNegativeAndExplodingPairNorms)
{
    constexpr double bound = 10.;
    EXPECT_NO_THROW(rirs::check_transfer_energy(0., bound, 0));
    EXPECT_NO_THROW(rirs::check_transfer_energy(1., bound, 1));
    EXPECT_THROW(rirs::check_transfer_energy(-1., bound, 1), std::runtime_error);
    EXPECT_THROW(rirs::check_transfer_energy(11., bound, 1), std::runtime_error);
    EXPECT_THROW(rirs::check_transfer_energy(NAN, bound, 1), std::runtime_error);
}

TEST(TransferFit, GeometryScopedWhitening)
{
    int rank;
    int size;
    BlacsConnector::pinfo(rank, size);
    int devices = 0;
    ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
    const rirs::distributed::ProcessGrid shape = rirs::distributed::fit_layout(rank, size, 5, 3);
    rirs::distributed::Grid grid(shape);
    check_metric<double>(grid);
    check_metric<std::complex<double>>(grid);
}
} // namespace
