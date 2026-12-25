#include "../ri_rs/transfer_fit.h"
#include "../ri_rs/distributed_matrix.h"
#include "../ri_rs/gpu.h"
#include "../ri_rs/transfer.h"
#include "../ri_rs/translations.h"
#include "source_base/module_external/blacs_connector.h"
#include <gtest/gtest.h>
#include <cmath>
#include <complex>
#include <memory>
#include <vector>

namespace
{
using namespace rirs;

class Transfer : public testing::Test
{
  protected:
    void SetUp() override
    {
        int rank;
        int ranks;
        BlacsConnector::pinfo(rank, ranks);
        int devices = 0;
        ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
        ASSERT_GT(devices, 0);
        const int device = rank % devices;
        ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
    }
};

Row transfer_phases(const Mesh& mesh, int q)
{
    Row table;
    const size_t start = size_t(q) * mesh.count;
    for (int j = 0; j < mesh.count; ++j)
    {
        const Complex phase = mesh.phases[start + j];
        table.insert(table.end(), {phase.real(), phase.imag(), 1., 0.});
        for (const CellIndex& l : mesh.cells)
        {
            const int cell = mesh.difference(mesh.cells[j], l);
            table.push_back(cell);
        }
    }
    for (int j = 0; j < mesh.count; ++j)
    {
        const Complex phase = mesh.phases[start + j];
        table.insert(table.end(), {phase.real(), phase.imag()});
    }
    return table;
}

struct Chain
{
    struct Atom
    {
        int nw = 1;
    };
    Atom atoms[1];
    int iat2it[6] = {};
    int nat = 6;
    double lat0 = 1.;
    ModuleBase::Matrix3 latvec{6., 0., 0., 0., 1., 0., 0., 0., 1.};
    int get_index_abfs_size(int) const { return 1; }
};

double orbital(double distance)
{
    const double solid_angle = 4. * M_PI;
    return distance < 1.5 ? (1. + distance) / std::sqrt(solid_angle) : 0.;
}

TEST_F(Transfer, ComplexProjectionAndAdjointWithDisplacement)
{
    Chain chain;
    Geometry g(chain, chain);
    g.grid_radius = .25;
    g.aux_radius = {1.5};
    g.ao_radius = {1.5};
    g.extent[0] = 1;
    for (int r = -1; r <= 1; ++r)
        for (int j = 0; j < 6; ++j)
        {
            const double x = j == 2 ? 2.125 : j;
            g.images.push_back({j, {r, 0, 0}});
            const double center = x + 6 * r;
            g.centers.emplace_back(center, 0., 0.);
        }
    const Point origin;
    const Mesh mesh({3, 1, 1}, origin);
    const Point& q = mesh.transfers[1];
    const RirsConfig config("alpha=1");
    const ImageGrid grid(g, mesh, true, config);
    const Geometry& expanded = grid.orbitals;
    TranslationGrid folded;
    ASSERT_TRUE(translation_sites(g, folded, false));
    ASSERT_EQ(folded.aux.defects.size(), 1u);
    folded.offsets.push_back({.25, 0., 0.});
    Sublattice& family = folded.sublattices.front();
    family.kept.push_back(0);
    for (SiteSamples& site : family.sites)
    {
        const double weight = .5 + .1 * site.atom;
        site.weights.push_back(weight);
    }

    const std::vector<std::vector<std::vector<int>>> basis = {{{0}}};
    Row tables = {1., 1., 2., 1., 3., 1.};
    std::vector<size_t> offsets;
    std::vector<int> counts;
    for (int i = 0; i < expanded.ao.back(); ++i)
    {
        offsets.push_back(tables.size());
        counts.push_back(2);
        const double aux_column = -1. - i;
        tables.insert(tables.end(), {1.5, 1., 0., 0., double(i), 1.5, 1., 0., 0., aux_column});
    }
    translation_grid(g, basis, basis, offsets, counts, tables, folded);
    BlasHandle lib;
    Buffer dt;
    dt.load(tables);
    Buffer translations;
    const Row phase_table = grid.translation_table(mesh, 1);
    translations.load(phase_table);
    Row density(18);
    for (size_t j = 0; j < density.size(); ++j)
    {
        const double angle = .7 * j;
        density[j] = std::sin(angle);
    }
    Buffer source;
    source.load(density);
    Row actual(12);
    Row gradient(18);
    Buffer integral;
    Buffer back;
    integral.load(actual);
    back.load(gradient);
    const int images = dimension(grid.shifts.size());
    Buffer zero_phases;
    const Row zero_table = grid.translation_table(mesh, 0);
    zero_phases.load(zero_table);
    Buffer real;
    Row zero_q(6);
    real.load(zero_q);
    std::vector<TransferPanel> panels(2);
    panels[0].q = 0;
    panels[1].q = 1;
    TransferTile tile(panels);
    tile.transfers.push_back({3, images, 6, 6, 1, 1, .5, zero_phases.data, source.data,
                              real.data, back.data, nullptr});
    tile.transfers.push_back({3, images, 6, 6, 1, 2, 1., translations.data, source.data,
                              integral.data, back.data, nullptr});
    transfer_sites(lib.handle, tile, 1, expanded, folded, mesh.transfers, offsets, counts, tables, dt.data, false);
    distributed::download(zero_q.data(), real.data, zero_q.size());
    distributed::download(actual.data(), integral.data, actual.size());
    transfer_sites(lib.handle, tile, 1, expanded, folded, mesh.transfers, offsets, counts, tables, dt.data, true);
    distributed::download(gradient.data(), back.data, gradient.size());

    Matrix expected(6);
    Row real_expected(6);
    Row derivative(18);
    for (const SiteSamples& site : family.sites)
    {
        if (site.atom < 0) continue;
        Matrix aux(6);
        Row unphased(6);
        const double x = site.center[0] + .25;
        for (size_t j = 0; j < g.images.size(); ++j)
        {
            const int atom = g.images[j].first;
            const double delta = x - g.centers[j].x;
            const double distance = std::abs(delta);
            aux[atom] += orbital(distance) * Mesh::phase(q, g.images[j].second);
            unphased[atom] += orbital(distance);
        }
        for (const CellIndex& l : mesh.cells)
        {
            const Complex cell_phase = Mesh::phase(q, l);
            const Complex phase = std::conj(cell_phase);
            Row phi(18);
            double projection = 0.;
            for (size_t j = 0; j < g.images.size(); ++j)
            {
                const int r = mesh.difference(g.images[j].second, l);
                const int col = g.images[j].first + 6 * r;
                const double delta = x - g.centers[j].x;
                const double distance = std::abs(delta);
                phi[col] += orbital(distance);
                projection += density[col] * orbital(distance);
            }
            double multiplier = 0.;
            for (int k = 0; k < 6; ++k)
            {
                const Complex coefficient = site.weights[0] * phase * aux[k];
                expected[k] += projection * projection * coefficient;
                const double scalar = site.weights[0] * unphased[k];
                real_expected[k] += projection * projection * scalar;
                multiplier += .5 * zero_q[k] * scalar;
                multiplier += actual[k] * coefficient.real() + actual[6 + k] * coefficient.imag();
            }
            for (int k = 0; k < 18; ++k) derivative[k] += projection * multiplier * phi[k];
        }
    }
    for (int j = 0; j < 6; ++j)
    {
        EXPECT_NEAR(actual[j], expected[j].real(), 1.e-13);
        EXPECT_NEAR(zero_q[j], real_expected[j], 1.e-13);
        EXPECT_NEAR(actual[j + 6], expected[j].imag(), 1.e-13);
    }
    for (int j = 0; j < 18; ++j) EXPECT_NEAR(gradient[j], derivative[j], 1.e-13);
}

// Independent scalar contraction with one sample row, one grid point
// and three translations. The first three entries are XD, then phi, psi, w.
double quadrature_energy(const Mesh& mesh, Row input, int index, double displacement)
{
    input[index] += displacement;
    Complex pair;
    Complex auxiliary;
    for (int l = 0; l < mesh.count; ++l)
    {
        double overlap = 0.;
        for (int j = 0; j < mesh.count; ++j)
        {
            const int r = mesh.difference(mesh.cells[j], mesh.cells[l]);
            overlap += input[r] * input[3 + j];
        }
        const Complex phase = mesh.phases[mesh.count + l];
        pair += std::conj(phase) * overlap * overlap;
        auxiliary += phase * input[6 + l];
    }
    const Complex adjoint(.71, -.16);
    return 2. * (2. / 3.) * input[9] * std::real(std::conj(adjoint) * pair * auxiliary);
}

// The three AO and three auxiliary derivatives follow the XD response.
// Only the first transfer carries the shared AO adjoint.
void download_ionic(Row& gradient, const TransferBatch& first, const Buffer& psi, const Buffer& bars)
{
    double* dphi = gradient.data() + 3;
    double* dpsi = gradient.data() + 6;
    double* dw = gradient.data() + 9;
    const double* orbital = first.scratch + first.stride(1);
    distributed::download(dphi, orbital, 3);
    distributed::download(dpsi, psi.data, 3);
    distributed::download(dw, bars.data, 1);
}

TEST_F(Transfer, CombinedIonicAndDensityResponse)
{
    BlasHandle lib;
    const Point origin;
    const Mesh mesh({3, 1, 1}, origin);
    const Row table = transfer_phases(mesh, 1);
    const Row input = {.42, -.73, .31, .68, -.27, -.19, .35, .26, -.17, .61};
    Buffer translations;
    Buffer density;
    Buffer phi;
    Buffer psi;
    Buffer points;
    Buffer dual;
    Buffer response;
    Buffer bars;
    Buffer scratch;
    Buffer packed;
    translations.load(table);
    density.load({input[0], input[1], input[2]});
    phi.load({input[3], input[4], input[5]});
    psi.load({input[6], input[7], input[8]});
    points.load({0., 0., 0., input[9]});
    dual.load({.71, -.16});
    response.load({0., 0., 0.});
    bars.reserve(1);
    scratch.reserve(11);
    packed.reserve(3);
    const TransferBatch batch = {3, 3, 1, 1, 1, 2, 2. / 3., translations.data,
                                 density.data, dual.data, response.data, scratch.data};
    transfer_batch(&batch, 1, lib.handle, 1, 1, 0, 3, points.data, nullptr, nullptr, phi.data, psi.data,
                      bars.data, nullptr, 3, packed.data, true, true, nullptr);
    Row gradient(10);
    distributed::download(gradient.data(), response.data, 3);
    download_ionic(gradient, batch, psi, bars);
    for (int j = 0; j < 3; ++j) gradient[j] *= 4.;
    const double h = .001;
    const double negative_h = -h;
    const double lower = -2. * h;
    const double upper = 2. * h;
    for (int j = 0; j < 10; ++j)
    {
        const double derivative = (quadrature_energy(mesh, input, j, lower)
                                   - 8. * quadrature_energy(mesh, input, j, negative_h)
                                   + 8. * quadrature_energy(mesh, input, j, h)
                                   - quadrature_energy(mesh, input, j, upper)) / (12. * h);
        EXPECT_NEAR(gradient[j], derivative, 1.e-11) << j;
    }
}

// Back-transform a single conjugate wave pair in a three-cell lattice.
// The integration offset stays Cartesian when stretching the cell.
double split_energy(double shift, double strain)
{
    const double q = 2. * M_PI / 3.;
    const double scale = 1. + strain;
    const double wave = q / scale;
    const double angle = M_PI / 2.;
    Complex field;
    for (int r = 0; r < 3; ++r)
    {
        const double x = .28 - shift - scale * (.53 + r);
        const double argument = wave * x - angle;
        const double phase = q * r;
        const double sample = 2. * std::cos(argument) / (3. * scale);
        field += std::polar(1., phase) * sample;
    }
    const Complex dual(.71, -.16);
    return 4. / 3. * std::real(std::conj(dual) * field);
}

TEST_F(Transfer, ShiftedComplementAndVirial)
{
    BlasHandle lib;
    const double q = 2. * M_PI / 3.;
    const double u = std::sqrt(.75);
    PotentialData field;
    field.channels = 1;
    field.stride = 7;
    field.waves = {q, 0., 0., 1., 0., 0., 0.};
    field.columns = {.53, 0., 0., M_PI / 2., 0., 1., .53, 0., 0., M_PI, 0., 1.};
    std::shared_ptr<SitePotential> workspace;
    const double center[3] = {};
    Row forces(15);
    const TransferPotential split = {field, workspace, 0, center, &forces, 2};
    Buffer translations;
    Buffer density;
    Buffer phi;
    Buffer psi;
    Buffer points;
    Buffer dual;
    Buffer bars;
    Buffer scratch;
    Buffer packed;
    translations.load({1., 0., 1., 0., 0., 2., 1., 1., 0., -.5, u, -.5, -u});
    density.load({1., 0., 0.});
    phi.load({1.});
    psi.load({0.});
    points.load({.28, 0., 0., 1.});
    dual.load({.71, -.16});
    bars.reserve(1);
    scratch.reserve(9);
    packed.reserve(1);
    const TransferBatch batch = {3, 1, 1, 1, 1, 2, 2. / 3., translations.data,
                                 density.data, dual.data, nullptr, scratch.data};
    transfer_batch(&batch, 1, lib.handle, 1, 1, 0, 1, points.data, nullptr, nullptr, phi.data, psi.data,
                      bars.data, nullptr, 1, packed.data, true, true, &split);
    double energy;
    distributed::download(&energy, bars.data, 1);
    EXPECT_NEAR(energy, split_energy(0., 0.), 1.e-13);
    const double h = .0001;
    const double negative_h = -h;
    const double lower = -2. * h;
    const double upper = 2. * h;
    const double f = (split_energy(upper, 0.) - split_energy(lower, 0.)
                      - 8. * (split_energy(h, 0.) - split_energy(negative_h, 0.))) / (12. * h);
    const double virial = (split_energy(0., upper) - split_energy(0., lower)
                           - 8. * (split_energy(0., h) - split_energy(0., negative_h))) / (12. * h);
    EXPECT_NEAR(forces[3], f, 1.e-10);
    EXPECT_NEAR(forces[0], -f, 1.e-10);
    EXPECT_NEAR(forces[6], virial, 1.e-10);
}

// One quadrature point and all three images. Include a complex transfer
// with multiplicity two, a real transfer, and distinct integral adjoints.
Row evaluate_tile(BlasHandle& lib, int first, int count, bool reverse, bool ionic)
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
    const double factor = reverse && !ionic ? 2. : 1.;
    for (int k = 0; k < count; ++k)
    {
        const int q = first + k;
        const Row table = transfer_phases(mesh, q);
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
        if (ionic) download_ionic(output, tile.transfers.front(), psi, bars);
    }
    return output;
}

TEST_F(Transfer, MixedPhasesAndAdjoints)
{
    BlasHandle lib;
    for (int pass = 0; pass < 3; ++pass)
    {
        const bool reverse = pass != 0;
        const bool ionic = pass == 2;
        const Row real = evaluate_tile(lib, 0, 1, reverse, ionic);
        const Row complex = evaluate_tile(lib, 1, 1, reverse, ionic);
        const Row both = evaluate_tile(lib, 0, 2, reverse, ionic);
        for (size_t j = 0; j < both.size(); ++j)
        {
            const double expected = real[j] + complex[j];
            EXPECT_NEAR(both[j], expected, 1.e-13) << pass << " component " << j;
        }
    }
}
} // namespace
