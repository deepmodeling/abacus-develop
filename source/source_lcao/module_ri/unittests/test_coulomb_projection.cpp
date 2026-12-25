#include "../ri_rs/coulomb_projection.h"
#include "../ri_rs/bloch.h"
#include "../ri_rs/distribution.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_reduce.h"
#include <cuda_runtime.h>
#include <gtest/gtest.h>
#include "source_lcao/module_ri/ri_rs/distributed_matrix.h"
#include "source_lcao/module_ri/ri_rs/gpu.h"
#include "source_lcao/module_ri/ri_rs/translations.h"
#include <numeric>
#include "../ri_rs/kernels.h"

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

TEST_F(FourierBlocks, TranslatedAndDirectAdjointsAgree)
{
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
        const double x = 2 * M_PI * i / cell.nat;
        waves.vectors.emplace_back(x, 0., 0.);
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
    rirs::FourierOptions options;
    options.direct = true;
    const rirs::Row direct = rirs::distributed::fourier_blocks(g, g.centers, pack, shape, nullptr, options);
    rirs::Row reference = rirs::distributed::fourier_blocks(g, g.centers, pack, shape, &adjoint, options);
    rirs::sum_blocks(response.data(), response.size());
    rirs::sum_blocks(reference.data(), reference.size());
    ASSERT_EQ(metric.size(), direct.size());
    ASSERT_EQ(response.size(), reference.size());
    double error = 0.;
    for (size_t i = 0; i < direct.size(); ++i) error = std::max(error, std::abs(metric[i] - direct[i]));
    for (size_t i = 0; i < response.size(); ++i) error = std::max(error, std::abs(response[i] - reference[i]));
    Parallel_Reduce::reduce_max(error);
    EXPECT_LT(error, 1.e-10);
}

TEST_F(FourierBlocks, ShiftedTranslationAndDefectMatchDirectComplexProjection)
{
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
    EXPECT_LT(error, 1.e-10);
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
    // One residue owns exactly 2049 waves, crossing both chunk boundaries.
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
    rirs::TranslationGrid grid;
    ASSERT_TRUE(rirs::translation_sites(g, grid, false));
    ASSERT_EQ(grid.cells, cell.nat);
    rirs::FourierOptions options;
    rirs::linear::SparseBlocks metric;
    rirs::linear::sparse_blocks(g, pack, layout, &metric, nullptr, options);
    rirs::Row response = rirs::linear::sparse_blocks(g, pack, layout, nullptr, &metric, options);
    options.direct = true;
    rirs::linear::SparseBlocks direct;
    rirs::linear::sparse_blocks(g, pack, layout, &direct, nullptr, options);
    rirs::Row reference = rirs::linear::sparse_blocks(g, pack, layout, nullptr, &metric, options);
    rirs::sum_blocks(response.data(), response.size());
    rirs::sum_blocks(reference.data(), reference.size());
    ASSERT_EQ(response.size(), 27u);
    ASSERT_EQ(reference.size(), response.size());
    for (size_t i = 0; i < reference.size(); ++i)
        EXPECT_NEAR(response[i], reference[i], 1.e-12);
    ASSERT_EQ(metric.size(), layout.local_blocks.size());
    ASSERT_EQ(direct.size(), metric.size());
    for (size_t i = 0; i < metric.size(); ++i)
    {
        const int index = layout.local_blocks[i];
        ASSERT_EQ(metric[i].size(), layout.q_nbrs[index].size());
        ASSERT_EQ(direct[i].size(), metric[i].size());
        for (size_t k = 0; k < metric[i].size(); ++k)
        {
            ASSERT_EQ(metric[i][k].size(), 4u);
            ASSERT_EQ(direct[i][k].size(), 4u);
            const int neighbor = layout.q_nbrs[index][k];
            for (int j = 0; j < 4; ++j)
            {
                EXPECT_NEAR(metric[i][k][j], direct[i][k][j], 1.e-12);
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
using rirs::Row;
using rirs::TranslationGrid;
using rirs::PotentialData;

// Three translations exercise both signs of the conjugate residue pair.
// A fourth, displaced basis and a separate quadrature centre have distinct forces.
struct Probe
{
    rirs::BlasHandle library;
    Row values;
    Row forces;


    double evaluate(bool folded, bool displaced, double movement, double strain, bool reverse)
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
            data.residues.insert(data.residues.end(), {k, 0, 0});
        }
        for (int j = 0; j < columns; ++j)
        {
            const double x = j == 3 ? 2.73 : j * 2.;
            data.columns.insert(data.columns.end(), {x * scale, 0., 0., .23, 0., double(j)});
        }
        TranslationGrid grid;
        if (folded)
        {
            grid.potential = &data;
            grid.cells = 3;
            grid.nx = 3;
            grid.ny = 1;
            grid.nz = 1;
            grid.family.resize(atoms);
            grid.aux.channels = 1;
            grid.aux.index = {0., 1., 2.};
            grid.aux.first = {0, 1};
            if (displaced) grid.aux.defects = {3.};
            grid.sublattices.resize(1);
            grid.sublattices[0].origin = {0., 0., 0.};
            grid.sublattices[0].sites.resize(3);
            for (int i = 0; i < 3; ++i) grid.sublattices[0].sites[i].atom = i;
            rirs::translation_modes(grid);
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
        std::shared_ptr<rirs::SitePotential> cache;
        // Empty samples cannot launch a kernel. Zero images retain the reciprocal part.
        split_grid(library.handle, data, 0, columns, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
              1, owner, center, nullptr, atoms, grid, cache);
        EXPECT_FALSE(cache);
        split_grid(library.handle, data, points, columns, 0, q.data, nullptr, nullptr, phi.data, psi.data,
              nullptr, 1, owner, center, nullptr, atoms, grid, cache);
        EXPECT_TRUE(cache);
        values.resize(bar.size());
        rirs::distributed::download(values.data(), psi.data, values.size());
        if (reverse)
        {
            forces.assign(3 * atoms + 9, 0.);
            psi.load(bar);
            split_grid(library.handle, data, points, columns, 0, q.data, nullptr, nullptr, phi.data, psi.data,
                  nullptr, 1, owner, center, &forces, atoms, grid, cache);
        }
        return std::inner_product(values.begin(), values.end(), bar.begin(), 0.);
    }

    double difference(bool displaced, bool strain)
    {
        const double h = 1.e-4;
        const double dx = strain ? 0. : h;
        const double de = strain ? h : 0.;
        const double minus2 = evaluate(true, displaced, -2*dx, -2*de, false);
        const double minus = evaluate(true, displaced, -dx, -de, false);
        const double plus = evaluate(true, displaced, dx, de, false);
        const double plus2 = evaluate(true, displaced, 2*dx, 2*de, false);
        return (plus2 - minus2 + 8*(minus - plus)) / (12*h);
    }
};
}

TEST(Potential, FoldedAndDisplacedSitesMatchDirectProjectionAndFivePointResponse)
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
        probe.evaluate(false, displaced, 0., 0., true);
        const Row direct = probe.values;
        const Row gradient = probe.forces;
        probe.evaluate(true, displaced, 0., 0., true);
        ASSERT_EQ(probe.values.size(), direct.size());
        for (size_t i = 0; i < direct.size(); ++i) EXPECT_NEAR(probe.values[i], direct[i], 1.e-12);
        ASSERT_EQ(probe.forces.size(), gradient.size());
        for (size_t i = 0; i < gradient.size(); ++i) EXPECT_NEAR(probe.forces[i], gradient[i], 1.e-11);
        const size_t virial = gradient.size() - 9;
        EXPECT_NEAR(probe.difference(displaced, false), gradient[virial - 3], 1.e-8);
        EXPECT_NEAR(probe.difference(displaced, true), gradient[virial], 1.e-8);
    }
}
