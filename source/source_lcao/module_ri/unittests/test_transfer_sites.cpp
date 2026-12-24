#include "source_lcao/module_ri/streaming/bloch_grid.h"
#include "source_lcao/module_ri/streaming/distributed_matrix.h"
#include <gtest/gtest.h>

namespace
{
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
    ModuleBase::Matrix3 latvec{6.,0.,0.,0.,1.,0.,0.,0.,1.};
    int get_index_abfs_size(int) const { return 1; }
};

double orbital(double distance)
{
    return distance < 1.5 ? (1.+distance)/std::sqrt(4.*M_PI) : 0.;
}
}

TEST(TransferSites, ComplexProjectionAndAdjointWithDisplacement)
{
    int rank;
    int ranks;
    BlacsConnector::pinfo(rank,ranks);
    int devices = 0;
    ASSERT_EQ(cudaGetDeviceCount(&devices),cudaSuccess);
    ASSERT_GT(devices,0);
    const int device = rank % devices;
    ASSERT_EQ(cudaSetDevice(device),cudaSuccess);
    Chain chain;
    rirs::Geometry g(chain,chain);
    g.grid_radius = .25;
    g.aux_radius = {1.5};
    g.ao_radius = {1.5};
    g.extent[0] = 1;
    for (int r=-1; r<=1; ++r)
        for (int j=0; j<6; ++j)
        {
            const double x = j == 2 ? 2.125 : j;
            g.images.push_back({j,{r,0,0}});
            g.centers.emplace_back(x+6*r,0.,0.);
        }
    const rirs::Mesh mesh({3,1,1},rirs::Point());
    const rirs::Point& q = mesh.transfers[1];
    const rirs::ImageGrid grid(g,mesh,true);
    const rirs::Geometry& expanded = grid.orbitals;
    rirs::TranslationGrid folded;
    ASSERT_TRUE(rirs::translation_sites(g,folded,false));
    ASSERT_EQ(folded.aux.defects.size(),1u);
    folded.offsets.push_back({.25,0.,0.});
    rirs::Sublattice& family = folded.sublattices.front();
    family.kept.push_back(0);
    for (rirs::SiteSamples& site:family.sites) site.weights.push_back(.5+.1*site.atom);

    const std::vector<std::vector<std::vector<int>>> basis = {{{0}}};
    rirs::Row tables = {1.,1.,2.,1.,3.,1.};
    std::vector<size_t> offsets;
    std::vector<int> counts;
    for (int i=0; i<expanded.ao.back(); ++i)
    {
        offsets.push_back(tables.size());
        counts.push_back(2);
        tables.insert(tables.end(),{1.5,1.,0.,0.,double(i),1.5,1.,0.,0.,-1.-i});
    }
    rirs::translation_grid(g,basis,basis,offsets,counts,tables,folded);
    rirs::QuadratureLibrary lib;
    lib.open(std::getenv("RIRS_LIB"));
    rirs::Buffer dt;
    dt.load(tables);
    rirs::Buffer translations;
    translations.load(grid.translation_table(mesh,1));
    rirs::Row density(18);
    for (size_t j=0; j<density.size(); ++j) density[j] = std::sin(.7*j);
    rirs::Buffer source;
    source.load(density);
    rirs::Row actual(12);
    rirs::Row gradient(18);
    rirs::Buffer integral;
    rirs::Buffer back;
    integral.load(actual);
    back.load(gradient);
    const int images = grid.shifts.size();
    rirs::TransferBatch batch = {3,images,6,6,1,2,1.,translations.data,source.data,integral.data,back.data,nullptr};
    rirs::transfer_sites(lib.lib.get(),lib.handle,batch,1,expanded,folded,q,offsets,counts,tables,dt.data,false);
    rirs::distributed::download(actual.data(),integral.data,actual.size());
    rirs::transfer_sites(lib.lib.get(),lib.handle,batch,1,expanded,folded,q,offsets,counts,tables,dt.data,true);
    rirs::distributed::download(gradient.data(),back.data,gradient.size());

    rirs::Matrix expected(6);
    rirs::Row derivative(18);
    for (const rirs::SiteSamples& site:family.sites) if (site.atom>=0)
    {
        rirs::Matrix aux(6);
        const double x = site.center[0]+.25;
        for (size_t j=0; j<g.images.size(); ++j)
        {
            const int atom = g.images[j].first;
            const double distance = std::abs(x-g.centers[j].x);
            aux[atom] += orbital(distance)*rirs::Mesh::phase(q,g.images[j].second);
        }
        for (const rirs::CellIndex& l:mesh.cells)
        {
            const rirs::Complex phase = std::conj(rirs::Mesh::phase(q,l));
            rirs::Row phi(18);
            double projection = 0.;
            for (size_t j=0; j<g.images.size(); ++j)
            {
                const int r = mesh.difference(g.images[j].second,l);
                const int col = g.images[j].first+6*r;
                const double distance = std::abs(x-g.centers[j].x);
                phi[col] += orbital(distance);
                projection += density[col]*orbital(distance);
            }
            double multiplier = 0.;
            for (int k=0; k<6; ++k)
            {
                const rirs::Complex coefficient = site.weights[0]*phase*aux[k];
                expected[k] += projection*projection*coefficient;
                multiplier += actual[k]*coefficient.real()+actual[6+k]*coefficient.imag();
            }
            for (int k=0; k<18; ++k) derivative[k] += projection*multiplier*phi[k];
        }
    }
    for (int j=0; j<6; ++j)
    {
        EXPECT_NEAR(actual[j],expected[j].real(),1.e-13);
        EXPECT_NEAR(actual[j+6],expected[j].imag(),1.e-13);
    }
    for (int j=0; j<18; ++j) EXPECT_NEAR(gradient[j],derivative[j],1.e-13);
}

namespace
{
// Independent scalar contraction with one sample row, one grid point
// and three translations. The first three entries are XD, then phi, psi, w.
double quadrature_energy(const rirs::Mesh& mesh, rirs::Row input, int index, double displacement)
{
    input[index] += displacement;
    rirs::Complex pair;
    rirs::Complex auxiliary;
    for (int l = 0; l < mesh.count; ++l)
    {
        double overlap = 0.;
        for (int j = 0; j < mesh.count; ++j)
        {
            const int r = mesh.difference(mesh.cells[j], mesh.cells[l]);
            overlap += input[r] * input[3 + j];
        }
        const rirs::Complex phase = mesh.phases[mesh.count + l];
        pair += std::conj(phase) * overlap * overlap;
        auxiliary += phase * input[6 + l];
    }
    const rirs::Complex adjoint(.71, -.16);
    return 2. * (2. / 3.) * input[9] * std::real(std::conj(adjoint) * pair * auxiliary);
}
}

TEST(TransferSites, CombinedIonicAndDensityResponse)
{
    int rank;
    int ranks;
    BlacsConnector::pinfo(rank, ranks);
    int devices = 0;
    ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
    rirs::QuadratureLibrary lib;
    lib.open(std::getenv("RIRS_LIB"));
    rirs::IntegrateTransfer integrate =
        reinterpret_cast<rirs::IntegrateTransfer>(dlsym(lib.lib.get(), "transfer_batch"));
    ASSERT_NE(integrate, nullptr);
    const rirs::Point origin;
    const rirs::Mesh mesh({3, 1, 1}, origin);
    rirs::Row table;
    for (int j = 0; j < 3; ++j)
    {
        const rirs::Complex phase = mesh.phases[3 + j];
        table.insert(table.end(), {phase.real(), phase.imag(), 1., 0.});
        for (const rirs::CellIndex& l : mesh.cells) table.push_back(mesh.difference(mesh.cells[j], l));
    }
    for (int j = 0; j < 3; ++j)
    {
        const rirs::Complex phase = mesh.phases[3 + j];
        table.insert(table.end(), {phase.real(), phase.imag()});
    }
    const rirs::Row input = {.42, -.73, .31, .68, -.27, -.19, .35, .26, -.17, .61};
    rirs::Buffer translations;
    rirs::Buffer density;
    rirs::Buffer phi;
    rirs::Buffer psi;
    rirs::Buffer points;
    rirs::Buffer dual;
    rirs::Buffer response;
    rirs::Buffer bars;
    rirs::Buffer scratch;
    rirs::Buffer packed;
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
    const rirs::TransferBatch batch = {3, 3, 1, 1, 1, 2, 2. / 3., translations.data,
                                       density.data, dual.data, response.data, scratch.data};
    integrate(batch, lib.handle, 1, 1, 0, 3, points.data, nullptr, nullptr, phi.data, psi.data,
              bars.data, nullptr, 3, packed.data, true, true);
    rirs::Row gradient(10);
    rirs::distributed::download(gradient.data(), response.data, 3);
    rirs::distributed::download(gradient.data() + 3, scratch.data + 8, 3);
    rirs::distributed::download(gradient.data() + 6, psi.data, 3);
    rirs::distributed::download(gradient.data() + 9, bars.data, 1);
    for (int j = 0; j < 3; ++j) gradient[j] *= 4.;
    const double h = .001;
    const double half = -h;
    const double lower = -2. * h;
    const double upper = 2. * h;
    for (int j = 0; j < 10; ++j)
    {
        const double derivative = (quadrature_energy(mesh, input, j, lower)
                                   - 8. * quadrature_energy(mesh, input, j, half)
                                   + 8. * quadrature_energy(mesh, input, j, h)
                                   - quadrature_energy(mesh, input, j, upper)) / (12. * h);
        EXPECT_NEAR(gradient[j], derivative, 1.e-11) << j;
    }
}
