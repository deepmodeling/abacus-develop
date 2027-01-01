#include "test_backend.h"
#include "../sparse_grid.h"
#include "../sparse_density.h"
#include <gtest/gtest.h>

namespace
{
using rirs::Row;
using namespace rirs::sparse;

TEST(SparseGrid, WindowedGramAdjoint)
{
    const Row kernel{1.,.5,.5,.8};
    const Row rhs{.4,-.35,.13,.27};
    const Row seed{.5,.25,.7,.625};
    const double ridge = 1.e-12;
    const double r = 5.38;
    const rirs::Switch w = support_window(r,5.5);
    const Row scale{1.,w.value};
    Row factor;
    const Row z = solve_cached<TestDevice>(kernel,rhs,scale,2,ridge,factor);
    const Row dy = solve_reverse<TestDevice>(factor,seed,scale,2);
    const double ds = scale_adjoint(z,dy,1,2,w.value,ridge);
    constexpr double h = 1./32768.;
    Row energy;
    for (int i : {-2,-1,1,2})
    {
        const double x = r+i*h;
        const Row weights{1.,support_window(x,5.5).value};
        const Row y = solve_cached<TestDevice>(kernel,rhs,weights,2,ridge,factor);
        energy.push_back(std::inner_product(y.begin(),y.end(),seed.begin(),0.));
    }
    const double fd = (energy[0]-8.*energy[1]+8.*energy[2]-energy[3])/(12.*h);
    EXPECT_NEAR(fd,ds*w.slope,1.e-10);
    const Row outside{1.,0.};
    const Row edge = solve_cached<TestDevice>(kernel,rhs,outside,2,ridge,factor);
    EXPECT_EQ(0.,edge[1]);
    EXPECT_EQ(0.,edge[3]);
}

struct ExchangeTerms
{
    double energy = 0.;
    std::vector<Row> k;
    Row forces;
    Row orbital;
};

ExchangeTerms spin_exchange(const Row& populations)
{
    const Period period{1,{1,1,1}};
    const Shells shells(period,{0,1},1,1,1);
    std::vector<Samples> sites(1);
    sites[0].rows = 2;
    sites[0].columns = {0};
    sites[0].phi = {.25,.5};
    SparseGrid<TestDevice> grid(shells,sites,0);
    const rirs::Point bond(3.,2.,1.);
    const rirs::Point force(.125,.25,.375);
    Window window;
    window.merge(.5,force,bond);
    const Row interaction{.5,.25,.25,.125};
    grid.store(0,{{0,0,0.}},interaction);
    AOExchange blocks(grid.graph,0,MPI_COMM_SELF);
    grid.bind(blocks.offsets());
    ExchangeTerms terms;
    const int spins = populations.size();
    const std::vector<int> isk{0,1};
    for (int spin = 0; spin < spins; ++spin)
    {
        const SpinChannel channel(isk,spins,spins,spin);
        double d = 0.;
        for (int ik : channel.kpoints) d += channel.weight*populations[ik];
        blocks.gather([d](const std::vector<AOPair>&,const std::vector<int>&,Row& packed) {
            std::fill(packed.begin(),packed.end(),d);
        });
        double* buffer = blocks.buffer();
        grid.exchange(buffer,buffer,blocks.count(),spin);
        terms.energy += blocks.scatter([&](const std::vector<AOPair>&,const std::vector<int>&,const Row& k) {
            terms.k.push_back(k);
        });
    }
    const double scale = exchange_scale(1.,spins);
    terms.energy *= scale;
    std::vector<Row> bar(1);
    Row dot(1);
    grid.reverse_star(0,terms.orbital,bar,dot);
    for (double& value : terms.orbital) value *= scale;
    terms.forces.resize(15);
    const double seed = scale*dot[0]/window.weight;
    window.pullback(2,0,1,seed,terms.forces);
    return terms;
}

TEST(SparseGrid, SpinDegeneracyAndNoCrossExchange)
{
    const ExchangeTerms closed = spin_exchange({1.5});
    const ExchangeTerms paired = spin_exchange({.75,.75});
    const ExchangeTerms single = spin_exchange({.75,0.});
    EXPECT_LT(closed.energy,0.);
    EXPECT_NE(0.,closed.forces[0]);
    EXPECT_NE(0.,closed.forces[6]);
    EXPECT_DOUBLE_EQ(closed.energy,paired.energy);
    EXPECT_EQ(closed.k[0],paired.k[0]);
    EXPECT_EQ(closed.k[0],paired.k[1]);
    EXPECT_EQ(closed.forces,paired.forces);
    EXPECT_EQ(closed.orbital,paired.orbital);
    EXPECT_EQ(closed.k[0],single.k[0]);
    EXPECT_EQ(0.,single.k[1][0]);
    EXPECT_DOUBLE_EQ(.5*closed.energy,single.energy);
}

TEST(SparseGrid, RegularizedLocalGram)
{
    const Row kernel{1.,1.,1.,1.};
    const Row rhs{1.,1.};
    Row factor;
    const Row scale{1.,1.};
    const Row z = solve_cached<TestDevice>(kernel, rhs, scale, 1, 1.e-8, factor);
    const Row adjoint = solve_reverse<TestDevice>(factor,rhs,scale,1);
    EXPECT_EQ(z,adjoint);
    EXPECT_NEAR(z[0] + z[1], 2. / (2. + 1.e-8), 1.e-14);
    EXPECT_THROW(solve_cached<TestDevice>(kernel, rhs, scale, 1, 0., factor), std::invalid_argument);
    const Row indefinite{1.,2.,2.,1.};
    EXPECT_THROW(solve_cached<TestDevice>(indefinite, rhs, scale, 1, 1.e-8, factor), std::runtime_error);
}

TEST(SparseGrid, GramRhsBatches)
{
    constexpr int n = 2;
    constexpr int batch = 96;
    // Only the lower triangle is stored. The Cholesky factor has rows (2,0) and (1,2).
    for (int nrhs : {1, batch - 1, batch, batch + 1})
    {
        const int entries = n * nrhs;
        Row gram{4., 2., 0., 5.};
        Row rhs(entries);
        Row expected(entries);
        for (int j = 0; j < nrhs; ++j)
        {
            const int col = n * j;
            const double x = j + 1.;
            const double y = 1. - j;
            expected[col] = x;
            expected[col + 1] = y;
            rhs[col] = 4. * x + 2. * y;
            rhs[col + 1] = 2. * x + 5. * y;
        }
        Row reused = rhs;
        TestDevice::factorize(gram, rhs, n, nrhs);
        EXPECT_EQ(expected, rhs);
        TestDevice::solve(gram, reused, n, nrhs);
        EXPECT_EQ(expected, reused);
    }
    constexpr int nrhs = batch + 1;
    constexpr int entries = n * nrhs;
    Row indefinite{1., 2., 0., 1.};
    Row rhs(entries);
    EXPECT_THROW(TestDevice::factorize(indefinite, rhs, n, nrhs), std::runtime_error);
}

TEST(SparseGrid, DenseBvkAndTruncation)
{
    const Period bvk{2,{1,1,3}};
    const Shells shells(bvk,{0,1,2},1,1,1);
    const Row d{0.7,0.2,0.2,0.4,0.6,-0.2,0.1,-0.3,0.6,0.1,-0.2,-0.3};
    for (int radius : {0,3})
    {
        std::vector<Samples> s(2);
        s[0].rows = 2;
        s[0].columns = {0,1,2};
        s[0].phi = {.1,.4,-.3,.7,-.2,.6};
        s[1].rows = 1;
        s[1].columns = {1,4};
        s[1].phi = {.5,.8};
        SparseGrid<TestDevice> grid(shells, s, 0);
        Row exact(d.size());
        for (int a = 0; a < 2; ++a)
        {
            const Samples& x = grid.site(a);
            std::vector<Pair> neighbors;
            Row v;
            for (int r = 0; r < 3; ++r)
                for (int b = 0; b < 2; ++b)
                {
                    const int distance = (r == 0 ? 0 : 2) + (a != b);
                    if (distance > radius) continue;
                    neighbors.push_back({b, r, double(distance)});
                    const Samples& y = grid.site(b);
                    for (int j = 0; j < y.rows; ++j)
                        for (int i = 0; i < x.rows; ++i)
                        {
                            const double interaction = 0.3 + 0.1 * (i+j+distance);
                            v.push_back(interaction);
                            const Row& l = x.phi;
                            const Row& h = y.phi;
                            Row product(d.size());
                            for (size_t u = 0; u < x.columns.size(); ++u)
                                for (size_t w = 0; w < y.columns.size(); ++w)
                                {
                                    const int t = (3 + r + y.columns[w]/2 - x.columns[u]/2) % 3;
                                    const int pos = x.columns[u]%2 + 2*(y.columns[w]%2 + 2*t);
                                    product[pos] += l[i+u*x.rows]*h[j+w*y.rows];
                                }
                            for (size_t u = 0; u < d.size(); ++u)
                                for (size_t w = 0; w < d.size(); ++w)
                                    exact[u] += product[u]*interaction*product[w]*d[w];
                        }
                }
            grid.store(a, neighbors, v);
        }
        Row density;
        std::vector<int> offsets;
        for (const AOPair& p : grid.graph.pairs)
        {
            offsets.push_back(density.size());
            density.push_back(d[p.i+2*(p.j+2*p.cell)]);
        }
        grid.bind(offsets);
        Row projected(density.size());
        grid.exchange(density.data(), projected.data(), density.size(),0);
        Row full(d.size());
        for (size_t i = 0; i < projected.size(); ++i)
        {
            const AOPair& p = grid.graph.pairs[i];
            full[p.i+2*(p.j+2*p.cell)] = projected[i];
        }
        for (size_t i = 0; i < d.size(); ++i) EXPECT_NEAR(exact[i], full[i], 1.e-14);
    }
}


TEST(SparseGrid, SharedSlotWithPartialRowBand)
{
    const Period period{1,{1,1,1}};
    const Shells shells(period,{0,1},1,1,1);
    const int n = 35;
    std::vector<Samples> sites(2);
    for (int a = 0; a < 2; ++a)
    {
        sites[a].rows = n;
        sites[a].columns = {0};
        for (int i = 0; i < n; ++i)
        {
            const double phi = (i+1+a)/32.;
            sites[a].phi.push_back(phi);
        }
    }
    Row interactions;
    double expected = 0.;
    for (const Samples& neighbor : sites)
        for (double y : neighbor.phi)
            for (double x : sites[0].phi)
            {
                const double v = x-y;
                interactions.push_back(v);
                expected += .5*x*x*v*y*y;
            }
    SparseGrid<TestDevice> grid(shells,sites,0);
    grid.store(0,{{0,0,0.},{1,0,0.}},interactions);
    grid.bind({0});
    const double density = .5;
    double projected = 0.;
    grid.exchange(&density,&projected,1,0);
    EXPECT_NEAR(expected,projected,1.e-12);
}

TEST(SparseGrid, StreamOverBudget)
{
    const Period period{1,{1,1,1}};
    const Shells shells(period,{0,1},1,1,1);
    const int n = 384;
    const Row interaction(n*n,1.);
    for (size_t cache : {0u,1u})
    {
        std::vector<Samples> basis(1);
        basis[0].rows = n;
        basis[0].columns = {0};
        basis[0].phi.assign(n,1.);
        SparseGrid<TestDevice> grid(shells,basis,cache);
        grid.store(0,{{0,0,0.}},interaction);
        const size_t expected = TestDevice::streaming && cache ? 0 : interaction.size()*sizeof(double);
        EXPECT_EQ(expected, grid.cache_bytes());
        grid.bind({0});
        double density = 1.;
        double projected = 0.;
        grid.exchange(&density,&projected,1,0);
        EXPECT_DOUBLE_EQ(n*n,projected);
    }
}
}
