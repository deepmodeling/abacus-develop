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
