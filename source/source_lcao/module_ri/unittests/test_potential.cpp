#include "source_lcao/module_ri/streaming/distributed_matrix.h"
#include "source_lcao/module_ri/streaming/quadrature_library.h"
#include "source_lcao/module_ri/streaming/translations.h"
#include <gtest/gtest.h>
#include <numeric>

namespace
{
using rirs::Row;
using rirs::TranslationGrid;
using rirs::PotentialData;
using Split = void (*)(cublasHandle_t, const PotentialData&, int, int, int, double*, double*, double*,
                      double*, double*, double*, int, int, const double*, Row*, int, const TranslationGrid&,
                      std::shared_ptr<rirs::SitePotential>&);

// Three translations exercise both signs of the conjugate residue pair.
// A fourth, displaced basis and a separate quadrature centre have distinct forces.
struct Probe
{
    rirs::QuadratureLibrary library;
    Split split = nullptr;
    Row values;
    Row forces;

    Probe()
    {
        library.open(std::getenv("RIRS_LIB"));
        split = reinterpret_cast<Split>(dlsym(library.lib.get(), "split_grid_v2"));
        if (!split) throw std::runtime_error(dlerror());
    }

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
        split(library.handle, data, 0, columns, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
              1, owner, center, nullptr, atoms, grid, cache);
        EXPECT_FALSE(cache);
        split(library.handle, data, points, columns, 0, q.data, nullptr, nullptr, phi.data, psi.data,
              nullptr, 1, owner, center, nullptr, atoms, grid, cache);
        EXPECT_TRUE(cache);
        values.resize(bar.size());
        rirs::distributed::download(values.data(), psi.data, values.size());
        if (reverse)
        {
            forces.assign(3 * atoms + 9, 0.);
            psi.load(bar);
            split(library.handle, data, points, columns, 0, q.data, nullptr, nullptr, phi.data, psi.data,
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
