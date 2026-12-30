#include "test_backend.h"
#include "test_orbitals.h"
#include "../partition.h"
#include <gtest/gtest.h>

namespace
{
using namespace rirs;

// The host and its own image have zero net force but still contribute strain.
inline void add_image_force(Row& forces, int nat, int a, int b, const Point& separation, const Point& grad)
{
    const size_t nf = size_t(3) * nat;
    for (int i = 0; i < 3; ++i)
    {
        forces[size_t(3) * b + i] += grad[i];
        forces[size_t(3) * a + i] -= grad[i];
        if (forces.size() > nf)
            for (int j = 0; j < 3; ++j)
                forces[nf + 3*i + j] += grad[i] * separation[j];
    }
}


// Scratch for one thread. Image 0 owns the integration point. The taper
// gives all grids the same point-centred set of competitors, even across
// periodic boundaries. A departing image loses both its own product and
// its influence on every other product, with zero slope at the boundary.
class PartitionPoint
{
    Row distances;
    std::vector<size_t> selected;
    std::vector<Switch> taper;
    Row product;
    Row grad;

    struct Pair
    {
        double inv;
        double strain;
        Switch factor;
    };

    Pair compare(const PartitionSites& sites, size_t i, size_t j) const
    {
        const size_t a = selected[i];
        const size_t b = selected[j];
        const double d = (sites.centers[b] - sites.centers[a]).norm();
        constexpr double k = 1. / partition_width;
        const double inv = std::sqrt(1./(d*d)+k*k);
        const double mu = (distances[i] - distances[j]) * inv;
        const Switch factor = smooth_switch(mu, SwitchKind::becke2);
        const double strain = mu*inv/((1.+k*k*d*d)*(1.+k*k*d*d));
        return {inv, strain, factor};
    }

    double normalized(const PartitionSites& sites, int nat, double weighted, Row* forces)
    {
        const size_t n = distances.size();
        product.resize(n);
        taper.resize(n);
        for (size_t i = 0; i < n; ++i)
            taper[i] = partition_taper(distances[i], sites.radius);
        double total = 0.;
        for (size_t i = 0; i < n; ++i)
        {
            double p = taper[i].value;
            for (size_t j = 0; j < n && p; ++j)
            {
                if (i == j) continue;
                const Pair pair = compare(sites, i, j);
                p *= becke_factor(taper[j], pair.factor);
            }
            if (!i && !p) return 0.;
            product[i] = p;
            total += p;
        }
        const double own = product[0] / total;
        if (!forces || !own) return own;
        grad.assign(n, 0.);
        for (size_t i = 0; i < n; ++i)
        {
            if (!product[i]) continue;
            // weighted already includes the normalized weight. Cancel
            // that factor analytically before differentiating log(P_i).
            const double adj = weighted * ((i == 0) - product[i] / total);
            grad[i] += adj * taper[i].slope / taper[i].value;
            for (size_t j = 0; j < n; ++j)
            {
                if (i == j) continue;
                const Pair pair = compare(sites, i, j);
                const double s = pair.factor.value;
                const double factor = becke_factor(taper[j], pair.factor);
                const double bar = adj / factor;
                grad[j] += bar * (s - 1) * taper[j].slope;
                const double c = bar * taper[j].value * pair.factor.slope * pair.inv;
                if (!c) continue;
                grad[i] += c;
                grad[j] -= c;
                // Use the full image separation for the virial, including same-owner pairs.
                const size_t a = selected[i];
                const size_t b = selected[j];
                const Point bond = sites.centers[b] - sites.centers[a];
                const Point force = bond * (pair.strain * c);
                add_image_force(*forces, nat, sites.owners[a], sites.owners[b], bond, force);
            }
        }
        return own;
    }

  public:
    double weight(const PartitionSites& sites, const Point& q, int nat, double weighted, Row* forces)
    {
        if ((q - sites.centers[0]).norm() >= sites.radius) return 0.;
        distances.clear();
        selected.clear();
        for (size_t j = 0; j < sites.centers.size(); ++j)
        {
            const double d = (q - sites.centers[j]).norm();
            if (d >= sites.radius) continue;
            distances.push_back(d);
            selected.push_back(j);
        }
        const double part = normalized(sites, nat, weighted, forces);
        if (!forces || !part) return part;
        // The point moves with image 0, at fixed Cartesian offset.
        for (size_t i = 1; i < distances.size(); ++i)
        {
            if (!grad[i] || distances[i] <= 1.e-14) continue;
            const size_t j = selected[i];
            const Point bond = sites.centers[j] - sites.centers[0];
            const Point v = (q - sites.centers[j]) * (grad[i] / distances[i]);
            add_image_force(*forces, nat, sites.owners[0], sites.owners[j], bond, v);
        }
        return part;
    }
};

TEST(Partition, DistantSpeciesLeavesLocalWeightsUnchanged)
{
    const Radial smooth;
    Radial steep = smooth;
    for (double& slope : steep.slopes) slope *= 4.;
    using Shells = std::vector<std::vector<const Radial*>>;
    std::vector<Shells> basis(1,Shells(4,{&smooth}));
    Cell cell;
    const Geometry local(cell,basis);
    cell.nat = 3;
    cell.atoms[1].tau[0] = Point(.5,.5,.5);
    basis.emplace_back(4,std::vector<const Radial*>{&steep});
    const Geometry combined(cell,basis);
    ASSERT_EQ(local.grid_radius,combined.grid_radius);
    ASSERT_NE(combined.orders[0],combined.orders[1]);
    const Point origin;
    const PartitionSites pair(local,0,origin);
    const PartitionSites isolated(combined,0,origin);
    FinePoints before{{.53,.2,.1,1.,0},{.91,.3,.2,1.,1}};
    FinePoints after = before;
    partition_weights<TestDevice>(pair,before);
    partition_weights<TestDevice>(isolated,after);
    ASSERT_EQ(2u,before.size());
    ASSERT_EQ(before.size(),after.size());
    for (size_t i = 0; i < before.size(); ++i)
        EXPECT_EQ(before[i].measure,after[i].measure);
}

PartitionSites image_sites()
{
    PartitionSites sites;
    sites.centers = {{0.,0.,0.},{1.8,.3,.4},{-1.,2.,.3},{3.,-1.,0.},{-3.7,.3,.8}};
    sites.owners = {0,1,2,0,1};
    sites.radius = 4.;
    return sites;
}

TEST(Partition, WeightsAndImageForces)
{
    const PartitionSites sites = image_sites();
    const FinePoints input{{.6,.7,.15,1.,0},{1.2,.2,.01,1.,1},{2.98,-1.,0.,1.,2},
                           {-.1,.3,1.78,1.,3},{4.3,0.,0.,1.,4}};
    FinePoints samples = input;
    partition_weights<TestDevice>(sites,samples);
    PartitionPoint reference;
    Row seed;
    Row expected(18);
    for (const ShellPoint& p : input)
    {
        const Point q(p.x,p.y,p.z);
        const double w = reference.weight(sites,q,3,0.,nullptr);
        if (w <= 1.e-15) continue;
        ASSERT_LT(seed.size(),samples.size());
        EXPECT_EQ(p.shell,samples[seed.size()].shell);
        EXPECT_LT(std::abs(samples[seed.size()].measure-w),5.e-14);
        const double bar = (.35-p.x)*w;
        seed.push_back(bar);
        reference.weight(sites,q,3,bar,&expected);
    }
    ASSERT_EQ(samples.size(),seed.size());
    TestDevice::Buffer device;
    device.load(seed);
    Row actual(18);
    partition_forces<TestDevice>(sites,samples,device.data,actual,3);
    for (size_t i = 0; i < actual.size(); ++i)
        EXPECT_LT(std::abs(actual[i]-expected[i]),5.e-14) << i;
}

// Translate every image of a displaced atom. Strain moves image centres,
// while a shell point keeps its Cartesian offset from the host.
double displaced_weight(PartitionSites sites, int component, double step)
{
    for (size_t i = 0; i < sites.centers.size(); ++i)
    {
        Point& p = sites.centers[i];
        if (component >= 9)
            p[(component-9)/3] += step * p[component%3];
        else if (sites.owners[i] == component/3)
            p[component%3] += step;
    }
    const Point q = sites.centers[0] + Point(.62,.75,.19);
    FinePoints points{{q.x,q.y,q.z,1.,0}};
    partition_weights<TestDevice>(sites,points);
    return points.at(0).measure;
}

TEST(Partition, ForceAndStrainFiniteDifferences)
{
    const PartitionSites sites = image_sites();
    FinePoints points{{.62,.75,.19,1.,0}};
    partition_weights<TestDevice>(sites,points);
    ASSERT_EQ(1u,points.size());
    const Row seed{points[0].measure};
    TestDevice::Buffer device;
    device.load(seed);
    Row analytic(18);
    partition_forces<TestDevice>(sites,points,device.data,analytic,3);
    constexpr double h = 1.e-5;
    for (int i = 0; i < 18; ++i)
    {
        const double plus = displaced_weight(sites,i,h);
        const double minus = displaced_weight(sites,i,-h);
        const double numeric = (minus-plus)/(2.*h);
        EXPECT_NEAR(analytic[i],numeric,1.e-8) << i;
    }
}
}
