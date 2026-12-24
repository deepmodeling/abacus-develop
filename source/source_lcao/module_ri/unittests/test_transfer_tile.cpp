#include "source_lcao/module_ri/streaming/transfer_tile.h"
#include "source_lcao/module_ri/streaming/distributed_matrix.h"
#include "source_lcao/module_ri/streaming/quadrature_library.h"
#include <gtest/gtest.h>

namespace
{
using namespace rirs;

// One quadrature point and all three images. Include a complex transfer
// with multiplicity two, a real transfer, and distinct integral adjoints.
Row evaluate_tile(QuadratureLibrary& lib, IntegrateTransfers run, int first, int count, bool reverse, bool ionic)
{
    const Point origin;
    const CellIndex period = {3, 1, 1};
    const Mesh mesh(period, origin);
    Buffer density;
    Buffer phi;
    Buffer psi;
    Buffer points;
    Buffer response;
    Buffer bars;
    Buffer packed;
    Buffer scratch;
    density.load({.42, -.73, .31});
    phi.load({.68, -.27, -.19});
    psi.load({.35, .26, -.17});
    points.load({.12, 0., 0., .61});
    response.load({0., 0., 0.});
    bars.reserve(1);
    packed.reserve(3);
    std::vector<TransferPanel> panels(count);
    std::vector<Buffer> phases(count);
    std::vector<Buffer> integrals(count);
    TransferTile tile(panels);
    tile.integrate = run;
    const double factor = reverse && !ionic ? 2. : 1.;
    for (int k = 0; k < count; ++k)
    {
        const int q = first + k;
        Row table;
        for (int j = 0; j < 3; ++j)
        {
            const Complex phase = mesh.phases[3 * q + j];
            table.insert(table.end(), {phase.real(), phase.imag(), 1., 0.});
            for (const CellIndex& l : mesh.cells) table.push_back(mesh.difference(mesh.cells[j], l));
        }
        for (int j = 0; j < 3; ++j)
        {
            const Complex phase = mesh.phases[3 * q + j];
            table.insert(table.end(), {phase.real(), phase.imag()});
        }
        phases[k].load(table);
        const int parts = q ? 2 : 1;
        const double weight = factor * mesh.multiplicity(q, true) / 3.;
        Row dual(parts);
        if (reverse)
        {
            dual[0] = q ? .71 : -.22;
            if (q) dual[1] = -.16;
        }
        integrals[k].load(dual);
        tile.transfers.push_back({3, 3, 1, 1, 1, parts, weight, phases[k].data, density.data,
                                  integrals[k].data, response.data, nullptr});
    }
    const size_t width = tile.stride(1) + (ionic ? 3 : 0);
    scratch.reserve(width);
    tile.prepare(scratch.data, 1, 1, 3, ionic);
    const double center[3] = {};
    Row gradient(3);
    Row* forces = ionic ? &gradient : nullptr;
    tile.run(lib.handle, 1, 1, 0, 3, points.data, nullptr, nullptr, phi.data, psi.data,
             bars.data, nullptr, 3, packed.data, reverse, forces, 0, center, 1);
    Row output(10);
    if (!reverse)
    {
        for (int k = 0; k < count; ++k)
        {
            double* destination = output.data() + first + k;
            distributed::download(destination, integrals[k].data, tile.transfers[k].parts);
        }
    }
    else
    {
        distributed::download(output.data(), response.data, 3);
        if (ionic)
        {
            const int offset = 2 + 3 * tile.transfers.front().parts;
            distributed::download(output.data() + 3, scratch.data + offset, 3);
            distributed::download(output.data() + 6, psi.data, 3);
            distributed::download(output.data() + 9, bars.data, 1);
        }
    }
    return output;
}

TEST(TransferTile, MixedPhasesAndAdjoints)
{
    int rank;
    int ranks;
    BlacsConnector::pinfo(rank, ranks);
    int devices = 0;
    ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
    QuadratureLibrary lib;
    lib.open(std::getenv("RIRS_LIB"));
    const IntegrateTransfers run = reinterpret_cast<IntegrateTransfers>(dlsym(lib.lib.get(), "transfer_batch_v3"));
    ASSERT_NE(run, nullptr);
    for (int pass = 0; pass < 3; ++pass)
    {
        const bool reverse = pass != 0;
        const bool ionic = pass == 2;
        const Row real = evaluate_tile(lib, run, 0, 1, reverse, ionic);
        const Row complex = evaluate_tile(lib, run, 1, 1, reverse, ionic);
        const Row both = evaluate_tile(lib, run, 0, 2, reverse, ionic);
        for (size_t j = 0; j < both.size(); ++j)
        {
            const double expected = real[j] + complex[j];
            EXPECT_NEAR(both[j], expected, 1.e-13) << pass << " component " << j;
        }
    }
}
} // namespace
