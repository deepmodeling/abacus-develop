#include "../ri_rs/coulomb_projection.h"
#include "../ri_rs/bloch.h"
#include "../ri_rs/distribution.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_reduce.h"
#include <cuda_runtime.h>
#include <gtest/gtest.h>
#include "source_lcao/module_ri/ri_rs/distributed_matrix.h"
#include "source_lcao/module_ri/ri_rs/gpu.h"
#include <numeric>
#include "../ri_rs/kernels.h"

namespace
{
struct OneOrbitalCell
{
    struct Atom
    {
        int nw = 1;
        rirs::Point tau[16];
    };
    Atom atoms[1];
    int iat2it[16] = {};
    int nat = 1;
    int iat2ia[16] = {};
    double omega = 100.;
    struct Orbital
    {
        int getNr() const { return 0; }
        double getRadial(int) const { return 0.; }
        double getRab(int) const { return 0.; }
        double getPsi(int) const { return 0.; }
    };
    typedef std::vector<std::vector<std::vector<Orbital>>> Basis;
    Basis basis = {{{Orbital()}}};
    const Basis& raw_basis(bool) const { return basis; }
    double lat0 = 1.;
    ModuleBase::Matrix3 latvec{4., .1, 0., 0., 5., 0., 0., 0., 5.};
    int get_index_abfs_size(int) const { return 1; }
};

class FourierBlocks : public testing::Test
{
  protected:
    int rank = 0;
    int ranks = 1;

    void SetUp() override
    {
        BlacsConnector::pinfo(rank, ranks);
        int devices = 0;
        ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
        ASSERT_GT(devices, 0);
        const int device = rank % devices;
        ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
    }
};

TEST_F(FourierBlocks, DirectProjectionWithEmptyOwners)
{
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

TEST_F(FourierBlocks, FullRangeGammaIncludesMadelungStrain)
{
    OneOrbitalCell cell;
    const rirs::Geometry g(cell, cell);
    const rirs::Points centers(1);
    const std::vector<std::vector<std::vector<int>>> basis = {{{0}}};
    rirs::GammaWaves waves;
    waves.vectors.emplace_back(0., 0., 0.);
    rirs::GammaRadials radial;
    radial.table = {{1., 0.}, {1., 0.}};
    rirs::RangeSplit split;
    split.zero.evaluate(cell.latvec);
    const double volume = cell.latvec.Det();
    const rirs::GammaProjector pack(waves, radial, volume, split, true, true, basis);
    const rirs::distributed::ProcessGrid shape(rank, ranks, 1, 1);
    const size_t entries = rank == 0 ? 1 : 0;
    const rirs::Row adjoint(entries, 1.);
    rirs::Row response = rirs::distributed::fourier_blocks(g, centers, pack, shape, &adjoint);
    rirs::sum_blocks(response.data(), response.size());
    ASSERT_EQ(response.size(), 12u);
    for (int i = 0; i < 9; ++i)
    {
        const double dilation = i % 4 == 0 ? split.zero.value : 0.;
        const double expected = (split.zero.strain[i] - dilation) / (4 * M_PI * volume);
        EXPECT_NEAR(response[3 + i], expected, 1.e-13);
    }
}

TEST_F(FourierBlocks, LocalNeighborColumnsAcrossPacketBoundaries)
{
    OneOrbitalCell cell;
    cell.nat = 6;
    cell.latvec = ModuleBase::Matrix3(600., 0., 0., 0., 100., 0., 0., 0., 100.);
    rirs::Geometry g(cell, cell);
    rirs::GammaWaves waves;
    for (int a = 0; a < cell.nat; ++a)
    {
        const double x = 100. * a;
        g.centers.emplace_back(x, 0., 0.);
        g.images.push_back({a, {0, 0, 0}});
        waves.indices.push_back({{a, 0, 0}});
        const double k = 2 * M_PI * a / 600.;
        waves.vectors.emplace_back(k, 0., 0.);
    }
    // Include 2049 waves with a common x component, crossing both chunk boundaries.
    for (int i = 0; i < 2048; ++i)
    {
        const int j = 1 + i / 46;
        const int k = i % 46;
        const double y = 2 * M_PI * j / 100.;
        const double z = 2 * M_PI * k / 100.;
        waves.indices.push_back({{1, j, k}});
        const double x = 2 * M_PI / 600.;
        waves.vectors.emplace_back(x, y, z);
    }
    const std::vector<std::vector<std::vector<int>>> basis = {{{0}}};
    rirs::GammaRadials radial;
    radial.table.assign(1500, {1., 0.});
    const double volume = cell.latvec.Det();
    const rirs::GammaProjector pack(waves, radial, volume, .2, true, true, basis);
    rirs::LinearLayout layout;
    layout.rank = rank;
    layout.ranks = ranks;
    layout.blocks.resize(3);
    layout.q_nbrs = {{0, 1}, {0, 1, 2}, {1, 2}};
    for (int i = 0; i < 3; ++i)
    {
        rirs::BlockInfo& block = layout.blocks[i];
        block.atoms = {i, i + 3};
        block.col_off = {0, 1};
        block.ncols = 2;
        if (i % ranks == rank) layout.local_blocks.push_back(i);
    }
    rirs::linear::SparseBlocks metric;
    rirs::linear::sparse_blocks(g, pack, layout, &metric, nullptr);
    rirs::Row response = rirs::linear::sparse_blocks(g, pack, layout, nullptr, &metric);
    rirs::sum_blocks(response.data(), response.size());
    ASSERT_EQ(response.size(), 27u);
    for (double component : response) EXPECT_TRUE(std::isfinite(component));
    ASSERT_EQ(metric.size(), layout.local_blocks.size());
    for (size_t i = 0; i < metric.size(); ++i)
    {
        const int index = layout.local_blocks[i];
        ASSERT_EQ(metric[i].size(), layout.q_nbrs[index].size());
        for (size_t k = 0; k < metric[i].size(); ++k)
        {
            ASSERT_EQ(metric[i][k].size(), 4u);
            const int neighbor = layout.q_nbrs[index][k];
            for (int j = 0; j < 4; ++j)
            {
                const int a = layout.blocks[index].atoms[j % 2];
                const int b = layout.blocks[neighbor].atoms[j / 2];
                const double dx = g.centers[a].x - g.centers[b].x;
                // A unit radial s orbital contributes |Y00|^2 = 1/(4 pi).
                const double range = 0.25 / (.2 * .2);
                double expected = range;
                for (size_t w = 1; w < waves.vectors.size(); ++w)
                {
                    const rirs::Point& q = waves.vectors[w];
                    const double q2 = q.norm2();
                    const double phase = q.x * dx;
                    const double exponent = -q2 * range;
                    expected -= 2 * std::expm1(exponent) * std::cos(phase) / q2;
                }
                EXPECT_NEAR(metric[i][k][j], expected / volume, 1.e-12);
            }
        }
    }
}
} // namespace

namespace
{
template<class T>
void compare_scalar_projection(bool shifted)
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
    const double shift = shifted ? 1. / 3. : 0.;
    for (int i = 0; i < cell.nat; ++i)
    {
        const double center = shifted && i == 7 ? 7.15 : i;
        const double k = 2 * M_PI * (i + shift) / cell.nat;
        g.centers.emplace_back(center, .1 * i, 0.);
        waves.vectors.emplace_back(k, .2, -.1);
    }
    rirs::GammaRadials radial;
    radial.table.assign(2200, {1., 0.});
    const bool half = !shifted;
    const rirs::GammaProjector pack(waves, radial, 16., .2, true, half, cell.basis);
    rirs::distributed::ProcessGrid shape(rank, ranks, cell.nat, cell.nat);
    shape.block = 3;
    const int rows = shape.prefix(cell.nat, shape.block, shape.ir, shape.nr);
    const int cols = shape.prefix(cell.nat, shape.block, shape.ic, shape.nc);
    std::vector<T> metric;
    const std::vector<T>* empty = nullptr;
    rirs::distributed::project_blocks(g, g.centers, pack, shape, empty, metric);
    ASSERT_EQ(metric.size(), size_t(rows) * cols);
    std::vector<T> adjoint(metric);
    for (T& entry : adjoint) entry *= .31;
    const rirs::Row response = rirs::distributed::project_blocks(g, g.centers, pack, shape, &adjoint, metric);
    const int nf = 3 * cell.nat;
    rirs::Row reference(nf + 9);
    rirs::Row packet(pack.stride());
    for (int j = 0; j < cols; ++j)
        for (int i = 0; i < rows; ++i)
        {
            const int a = shape.global(i, shape.ir, shape.nr);
            const int b = shape.global(j, shape.ic, shape.nc);
            const rirs::Point delta = g.centers[a] - g.centers[b];
            const int pos = i + rows * j;
            rirs::Complex expected = 0.;
            for (size_t k = 0; k < waves.vectors.size(); ++k)
            {
                pack(packet.data(), k);
                const rirs::Point& q = waves.vectors[k];
                const double angle = q * delta;
                const rirs::Complex phase(std::cos(angle), std::sin(angle));
                const double amp = packet[3];
                const rirs::Complex weight = rirs::Complex(adjoint[pos]) * std::conj(phase);
                expected += amp * amp * phase;
                for (int x = 0; x < 3; ++x)
                {
                    reference[3*a+x] += 2 * amp * amp * weight.imag() * q[x];
                    for (int y = 0; y < 3; ++y)
                    {
                        const double trace = x == y ? amp : 0.;
                        reference[nf+3*x+y] -= weight.real() * amp * (2*q[x]*packet[4+y] + trace);
                    }
                }
            }
            if (!shifted) expected.imag(0.);
            EXPECT_NEAR(std::abs(metric[pos] - expected), 0., 1.e-12);
        }
    ASSERT_EQ(response.size(), reference.size());
    for (size_t i = 0; i < response.size(); ++i) EXPECT_NEAR(response[i], reference[i], 1.e-11);
}
}

TEST(DirectFourier, GammaMetricAndAdjointMatchScalarProjection)
{
    compare_scalar_projection<double>(false);
}

TEST(DirectFourier, ShiftedDefectAndAdjointMatchComplexProjection)
{
    compare_scalar_projection<rirs::Complex>(true);
}

TEST(DirectFourier, OverlappingOrderedNeighborsMatchDenseProjectionAcrossChunks)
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
    cell.nat = 5;
    rirs::LinearLayout layout;
    layout.rank = rank;
    layout.ranks = ranks;
    layout.blocks.resize(cell.nat);
    layout.q_nbrs.resize(cell.nat);
    for (int a = 0; a < cell.nat; ++a)
    {
        cell.iat2ia[a] = a;
        cell.atoms[0].tau[a] = rirs::Point(.67*a, .22*a, .31*a);
        layout.blocks[a].atoms = {a};
        layout.blocks[a].ncols = 1;
        layout.q_nbrs[a] = {(a+1)%cell.nat, a, (a+cell.nat-1)%cell.nat};
        if (a % ranks == rank) layout.local_blocks.push_back(a);
    }
    rirs::RadialTable table;
    table.sphere.radius = 12.;
    table.sphere.reference = cell.latvec;
    table.radial.table.assign(4100, {1., 0.});
    table.split.omega = .2;
    rirs::linear::SparseBlocks sparse;
    rirs::linear::sparse_fourier(cell, cell, layout, &sparse, nullptr, false, table);
    const rirs::distributed::ProcessGrid single(0, 1, cell.nat, cell.nat);
    const rirs::Row dense = rirs::distributed_fourier(cell, cell, single, nullptr, false, table);
    rirs::Row adjoint(dense.size());
    ASSERT_EQ(sparse.size(), layout.local_blocks.size());
    for (size_t lg = 0; lg < sparse.size(); ++lg)
    {
        const int a = layout.local_blocks[lg];
        ASSERT_EQ(sparse[lg].size(), layout.q_nbrs[a].size());
        for (size_t k = 0; k < sparse[lg].size(); ++k)
        {
            const int b = layout.q_nbrs[a][k];
            const size_t pos = a + cell.nat * b;
            ASSERT_EQ(sparse[lg][k].size(), 1u);
            EXPECT_NEAR(sparse[lg][k][0], dense[pos], 1.e-12);
            adjoint[pos] = sparse[lg][k][0];
        }
    }
    const rirs::Row response = rirs::linear::sparse_fourier(cell, cell, layout, nullptr, &sparse, true, table);
    const rirs::Row reference = rirs::distributed_fourier(cell, cell, single, &adjoint, true, table);
    ASSERT_EQ(response.size(), reference.size());
    for (size_t i = 0; i < response.size(); ++i) EXPECT_NEAR(response[i], reference[i], 1.e-10);
}

namespace
{
using rirs::Row;
using rirs::PotentialData;
// Three translations exercise both signs of the conjugate residue pair.
// A fourth, displaced basis and a separate quadrature centre have distinct forces.
struct Probe
{
    rirs::BlasHandle library;
    Row values;
    Row forces;

    double evaluate(bool displaced, double movement, double strain, bool reverse)
    {
        const double scale = 1. + strain;
        const int columns = displaced ? 4 : 3;
        const int owner = columns;
        const int atoms = owner + 1;
        const int points = 1025;
        const double center[3] = {1.4 * scale + movement, .2, 0.};
        PotentialData data;
        data.channels = 1;
        data.stride = 7;
        data.correction.resize(9);
        for (int k = 0; k < 6; ++k)
        {
            const double q = k * M_PI / (3. * scale);
            const double v = 1. / ((k + 1.) * scale);
            data.waves.insert(data.waves.end(), {q, 0., 0., v, 0., 0., 0.});
        }
        for (int j = 0; j < columns; ++j)
        {
            const double x = j == 3 ? 2.73 : j * 2.;
            data.columns.insert(data.columns.end(), {x * scale, 0., 0., .23, 0., double(j)});
        }
        Row xyz;
        Row bar;
        for (int i = 0; i < points; ++i)
            xyz.insert(xyz.end(), {center[0] + i * .002, center[1], center[2], 1.});
        for (int j = 0; j < columns; ++j)
            for (int i = 0; i < points; ++i) bar.push_back((1. + j + i % 7) / points);
        rirs::Buffer q;
        rirs::Buffer phi;
        rirs::Buffer psi;
        q.load(xyz);
        phi.reserve(points);
        psi.load(bar);
        std::shared_ptr<rirs::Potential> cache;
        // Empty samples cannot launch a kernel. Zero images retain the reciprocal part.
        split_grid(library.handle, data, 0, columns, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
              1, owner, center, nullptr, atoms, cache);
        EXPECT_FALSE(cache);
        split_grid(library.handle, data, points, columns, 0, q.data, nullptr, nullptr, phi.data, psi.data,
              nullptr, 1, owner, center, nullptr, atoms, cache);
        EXPECT_TRUE(cache);
        values.resize(bar.size());
        rirs::distributed::download(values.data(), psi.data, values.size());
        if (reverse)
        {
            forces.assign(3 * atoms + 9, 0.);
            psi.load(bar);
            split_grid(library.handle, data, points, columns, 0, q.data, nullptr, nullptr, phi.data, psi.data,
                  nullptr, 1, owner, center, &forces, atoms, cache);
        }
        return std::inner_product(values.begin(), values.end(), bar.begin(), 0.);
    }

    double difference(bool displaced, bool strain)
    {
        const double h = 1.e-4;
        const double dx = strain ? 0. : h;
        const double de = strain ? h : 0.;
        const double minus2 = evaluate(displaced, -2*dx, -2*de, false);
        const double minus = evaluate(displaced, -dx, -de, false);
        const double plus = evaluate(displaced, dx, de, false);
        const double plus2 = evaluate(displaced, 2*dx, 2*de, false);
        return (plus2 - minus2 + 8*(minus - plus)) / (12*h);
    }
};
}

TEST(Potential, PeriodicAndDisplacedSitesMatchAnalyticProjectionAndFivePointResponse)
{
    int rank;
    int ranks;
    BlacsConnector::pinfo(rank, ranks);
    int devices = 0;
    ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
    Probe probe;
    for (bool displaced : {false, true})
    {
        probe.evaluate(displaced, 0., 0., true);
        const Row gradient = probe.forces;
        const int columns = displaced ? 4 : 3;
        for (int j = 0; j < columns; ++j)
        {
            const double x = j == 3 ? 2.73 : j * 2.;
            for (int i = 0; i < 1025; ++i)
            {
                double expected = 0.;
                for (int k = 0; k < 6; ++k)
                {
                    const double phase = k * M_PI * (1.4 + .002 * i - x) / 3. - .23;
                    expected += std::cos(phase) / (1. + k);
                }
                EXPECT_NEAR(probe.values[1025*j+i], expected, 1.e-12);
            }
        }
        const size_t virial = gradient.size() - 9;
        EXPECT_NEAR(probe.difference(displaced, false), gradient[virial - 3], 1.e-8);
        EXPECT_NEAR(probe.difference(displaced, true), gradient[virial], 1.e-8);
    }
}
