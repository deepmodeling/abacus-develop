#include "test_backend.h"
#include "../sparse_grid.h"
#include "../sparse_density.h"
#include <gtest/gtest.h>

namespace
{
using rirs::RealArray;
using namespace rirs::sparse;

TEST(SparseGrid, WindowedGramAdjoint)
{
    const RealArray kernel{1.,.5,.5,.8};
    const RealArray rhs{.4,-.35,.13,.27};
    const RealArray seed{.5,.25,.7,.625};
    constexpr int nrhs = 2;
    constexpr int window_row = 1;
    constexpr double cutoff = 5.5;
    constexpr double trace_init = 0.;
    const double ridge = 1.e-12;
    const double r = 5.38;
    const rirs::Switch w = support_window(r, cutoff);
    const RealArray scale{1.,w.value};
    RealArray factor;
    const RealArray z = fit_gram<TestDevice>(kernel,rhs,scale,nrhs,ridge,factor);
    const RealArray dy = gram_adjoint<TestDevice>(factor,seed,scale,nrhs);
    const int fit_rows = scale.size();
    const double ds = scale_adjoint(z, dy, window_row, fit_rows, w.value, ridge);
    constexpr double h = 1./32768.;
    RealArray energy;
    for (int i : {-2,-1,1,2})
    {
        const double x = r+i*h;
        const RealArray weights{1.,support_window(x, cutoff).value};
        const RealArray y = fit_gram<TestDevice>(kernel,rhs,weights,nrhs,ridge,factor);
        const double trace = std::inner_product(y.begin(), y.end(), seed.begin(), trace_init);
        energy.push_back(trace);
    }
    const double fd = (energy[0]-8.*energy[1]+8.*energy[2]-energy[3])/(12.*h);
    EXPECT_NEAR(fd,ds*w.slope,1.e-10);
    const RealArray outside{1.,0.};
    const RealArray edge = fit_gram<TestDevice>(kernel,rhs,outside,nrhs,ridge,factor);
    EXPECT_EQ(0.,edge[1]);
    EXPECT_EQ(0.,edge[3]);
}

struct SpinFockTerms
{
    double energy = 0.;
    std::vector<RealArray> k;
    RealArray forces;
    RealArray orbital;
};

SpinFockTerms spin_exchange(const RealArray& populations)
{
    const BvkPeriod period{1,{1,1,1}};
    const AoTiling shells(period,{0,1},1,1,1);
    std::vector<AoSamples> sites(1);
    sites[0].rows = 2;
    sites[0].columns = {0};
    sites[0].phi = {.25,.5};
    FockGrid<TestDevice> fock_grid(shells,sites,0);
    const rirs::Vec3d bond(3.,2.,1.);
    const rirs::Vec3d force(.125,.25,.375);
    PairWindow window;
    window.merge(.5,force,bond);
    const RealArray interaction{.5,.25,.25,.125};
    fock_grid.store(0,{{0,0,0.}},interaction);
    AoFockRoute dk_route(fock_grid.ao_graph,0,MPI_COMM_SELF);
    const std::vector<int>& dm_offsets = dk_route.offsets();
    fock_grid.bind_dm_offsets(dm_offsets);
    SpinFockTerms terms;
    const int spins = populations.size();
    const std::vector<int> isk{0,1};
    for (int spin = 0; spin < spins; ++spin)
    {
        const SpinChannel channel(isk,spins,spins,spin);
        double d = 0.;
        for (int ik : channel.kpoints) d += channel.weight*populations[ik];
        dk_route.gather([d](const std::vector<AOPair>&,const std::vector<int>&,RealArray& packed) {
            std::fill(packed.begin(),packed.end(),d);
        });
        double* dm_k_buf = dk_route.dm_k_buf();
        const size_t dm_elems = dk_route.count();
        fock_grid.build_fock(dm_k_buf, dm_k_buf, dm_elems, spin);
        terms.energy += dk_route.scatter([&](const std::vector<AOPair>&,const std::vector<int>&,const RealArray& k) {
            terms.k.push_back(k);
        });
    }
    constexpr double exx_frac = 1.;
    const double scale = exchange_scale(exx_frac, spins);
    terms.energy *= scale;
    std::vector<RealArray> bar(1);
    RealArray dot(1);
    fock_grid.star_adjoint(0,terms.orbital,bar,dot);
    for (double& value : terms.orbital) value *= scale;
    terms.forces.resize(15);
    const double seed = scale*dot[0]/window.weight;
    window.pullback(2,0,1,seed,terms.forces);
    return terms;
}

TEST(SparseGrid, SpinDegeneracyAndNoCrossExchange)
{
    const SpinFockTerms closed = spin_exchange({1.5});
    const SpinFockTerms paired = spin_exchange({.75,.75});
    const SpinFockTerms single = spin_exchange({.75,0.});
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
    const RealArray kernel{1.,1.,1.,1.};
    const RealArray rhs{1.,1.};
    RealArray factor;
    const RealArray scale{1.,1.};
    constexpr int nrhs = 1;
    constexpr double ridge = 1.e-8;
    constexpr double no_shift = 0.;
    const RealArray z = fit_gram<TestDevice>(kernel, rhs, scale, nrhs, ridge, factor);
    const RealArray adjoint = gram_adjoint<TestDevice>(factor,rhs,scale,nrhs);
    EXPECT_EQ(z,adjoint);
    EXPECT_NEAR(z[0] + z[1], 2. / (2. + 1.e-8), 1.e-14);
    EXPECT_THROW(fit_gram<TestDevice>(kernel, rhs, scale, nrhs, no_shift, factor), std::invalid_argument);
    const RealArray indefinite{1.,2.,2.,1.};
    EXPECT_THROW(fit_gram<TestDevice>(indefinite, rhs, scale, nrhs, ridge, factor), std::runtime_error);
}

TEST(SparseGrid, GramRhsBatches)
{
    constexpr int n = 2;
    constexpr int batch = 96;
    // Only the lower triangle is stored. The Cholesky factor has rows (2,0) and (1,2).
    for (int nrhs : {1, batch - 1, batch, batch + 1})
    {
        const int entries = n * nrhs;
        RealArray gram{4., 2., 0., 5.};
        RealArray rhs(entries);
        RealArray expected(entries);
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
        RealArray reused = rhs;
        TestDevice::factor_gram(gram, rhs, n, nrhs);
        EXPECT_EQ(expected, rhs);
        TestDevice::solve_gram(gram, reused, n, nrhs);
        EXPECT_EQ(expected, reused);
    }
    constexpr int nrhs = batch + 1;
    constexpr int entries = n * nrhs;
    RealArray indefinite{1., 2., 0., 1.};
    RealArray rhs(entries);
    EXPECT_THROW(TestDevice::factor_gram(indefinite, rhs, n, nrhs), std::runtime_error);
}

TEST(SparseGrid, DenseBvkAndTruncation)
{
    const BvkPeriod bvk{2,{1,1,3}};
    const AoTiling shells(bvk,{0,1,2},1,1,1);
    const RealArray d{0.7,0.2,0.2,0.4,0.6,-0.2,0.1,-0.3,0.6,0.1,-0.2,-0.3};
    for (int radius : {0,3})
    {
        std::vector<AoSamples> s(2);
        s[0].rows = 2;
        s[0].columns = {0,1,2};
        s[0].phi = {.1,.4,-.3,.7,-.2,.6};
        s[1].rows = 1;
        s[1].columns = {1,4};
        s[1].phi = {.5,.8};
        FockGrid<TestDevice> fock_grid(shells, s, 0);
        RealArray exact(d.size());
        for (int iat = 0; iat < 2; ++iat)
        {
            const AoSamples& x = fock_grid.site(iat);
            std::vector<ImagePair> neighbors;
            RealArray v;
            for (int r = 0; r < 3; ++r)
                for (int jat = 0; jat < 2; ++jat)
                {
                    const int distance = (r == 0 ? 0 : 2) + (iat != jat);
                    if (distance > radius) continue;
                    neighbors.push_back({jat, r, double(distance)});
                    const AoSamples& y = fock_grid.site(jat);
                    for (int j = 0; j < y.rows; ++j)
                        for (int i = 0; i < x.rows; ++i)
                        {
                            const double interaction = 0.3 + 0.1 * (i+j+distance);
                            v.push_back(interaction);
                            const RealArray& l = x.phi;
                            const RealArray& h = y.phi;
                            RealArray product(d.size());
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
            fock_grid.store(iat, neighbors, v);
        }
        RealArray density;
        std::vector<int> offsets;
        for (const AOPair& ao_pair : fock_grid.ao_graph.pairs)
        {
            offsets.push_back(density.size());
            density.push_back(d[ao_pair.i+2*(ao_pair.j+2*ao_pair.cell)]);
        }
        fock_grid.bind_dm_offsets(offsets);
        RealArray projected(density.size());
        fock_grid.build_fock(density.data(), projected.data(), density.size(),0);
        RealArray full(d.size());
        for (size_t i = 0; i < projected.size(); ++i)
        {
            const AOPair& ao_pair = fock_grid.ao_graph.pairs[i];
            full[ao_pair.i+2*(ao_pair.j+2*ao_pair.cell)] = projected[i];
        }
        for (size_t i = 0; i < d.size(); ++i) EXPECT_NEAR(exact[i], full[i], 1.e-14);
    }
}


TEST(SparseGrid, SharedSlotWithPartialRowBand)
{
    const BvkPeriod period{1,{1,1,1}};
    const AoTiling shells(period,{0,1},1,1,1);
    const int n = 35;
    std::vector<AoSamples> sites(2);
    for (int iat = 0; iat < 2; ++iat)
    {
        sites[iat].rows = n;
        sites[iat].columns = {0};
        for (int i = 0; i < n; ++i)
        {
            const double phi = (i+1+iat)/32.;
            sites[iat].phi.push_back(phi);
        }
    }
    RealArray interactions;
    double expected = 0.;
    for (const AoSamples& neighbor : sites)
        for (double y : neighbor.phi)
            for (double x : sites[0].phi)
            {
                const double v = x-y;
                interactions.push_back(v);
                expected += .5*x*x*v*y*y;
            }
    FockGrid<TestDevice> fock_grid(shells,sites,0);
    fock_grid.store(0,{{0,0,0.},{1,0,0.}},interactions);
    fock_grid.bind_dm_offsets({0});
    const double density = .5;
    double projected = 0.;
    fock_grid.build_fock(&density,&projected,1,0);
    EXPECT_NEAR(expected,projected,1.e-12);
}

TEST(SparseGrid, StreamOverBudget)
{
    const BvkPeriod period{1,{1,1,1}};
    const AoTiling shells(period,{0,1},1,1,1);
    const int n = 384;
    const int v_elems = n * n;
    constexpr double unit_v = 1.;
    const RealArray interaction(v_elems, unit_v);
    for (size_t cache : {0u,1u})
    {
        std::vector<AoSamples> basis(1);
        basis[0].rows = n;
        basis[0].columns = {0};
        basis[0].phi.assign(n,1.);
        FockGrid<TestDevice> fock_grid(shells,basis,cache);
        fock_grid.store(0,{{0,0,0.}},interaction);
        const size_t expected = TestDevice::streaming && cache ? 0 : interaction.size()*sizeof(double);
        EXPECT_EQ(expected, fock_grid.cache_bytes());
        fock_grid.bind_dm_offsets({0});
        double density = 1.;
        double projected = 0.;
        fock_grid.build_fock(&density,&projected,1,0);
        EXPECT_DOUBLE_EQ(n*n,projected);
    }
}
}
