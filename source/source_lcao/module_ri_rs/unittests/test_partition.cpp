#include "test_backend.h"
#include "test_orbitals.h"
#include "../partition.h"
#include <gtest/gtest.h>

namespace
{
using namespace rirs;

// The host and its own image have zero net force but still contribute strain.
inline void add_image_force(RealArray& forces, int nat, int iat, int jat, const Vec3d& separation, const Vec3d& grad)
{
    const size_t nf = size_t(3) * nat;
    for (int i = 0; i < 3; ++i)
    {
        forces[size_t(3) * jat + i] += grad[i];
        forces[size_t(3) * iat + i] -= grad[i];
        if (forces.size() > nf)
            for (int j = 0; j < 3; ++j)
                forces[nf + 3*i + j] += grad[i] * separation[j];
    }
}


// Scratch for one thread. AtomImage 0 owns the integration point. The taper
// gives all grids the same point-centred set of competitors, even across
// periodic boundaries. A departing image loses both its own product and
// its influence on every other product, with zero slope at the boundary.
class BeckePoint
{
    RealArray distances;
    std::vector<size_t> selected;
    std::vector<Switch> taper;
    RealArray product;
    RealArray grad;

    struct BeckePair
    {
        double inv;
        double strain;
        Switch factor;
    };

    BeckePair ref_pair(const PartitionSites& sites, size_t i, size_t j) const
    {
        const size_t iat = selected[i];
        const size_t jat = selected[j];
        const double d = (sites.centers[jat] - sites.centers[iat]).norm();
        constexpr double k = 1. / partition_width;
        const double inv = std::sqrt(1./(d*d)+k*k);
        const double mu = (distances[i] - distances[j]) * inv;
        const Switch factor = smooth_switch(mu, SwitchKind::becke2);
        const double strain = mu*inv/((1.+k*k*d*d)*(1.+k*k*d*d));
        return {inv, strain, factor};
    }

    double ref_partition(const PartitionSites& sites, int nat, double weighted, RealArray* forces)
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
                const BeckePair pair = ref_pair(sites, i, j);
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
                const BeckePair pair = ref_pair(sites, i, j);
                const double s = pair.factor.value;
                const double factor = becke_factor(taper[j], pair.factor);
                const double bar = adj / factor;
                grad[j] += bar * (s - 1) * taper[j].slope;
                const double c = bar * taper[j].value * pair.factor.slope * pair.inv;
                if (!c) continue;
                grad[i] += c;
                grad[j] -= c;
                // Use the full image separation for the virial, including same-owner pairs.
                const size_t iat = selected[i];
                const size_t jat = selected[j];
                const Vec3d bond = sites.centers[jat] - sites.centers[iat];
                const Vec3d force = bond * (pair.strain * c);
                add_image_force(*forces, nat, sites.owners[iat], sites.owners[jat], bond, force);
            }
        }
        return own;
    }

  public:
    double ref_weight(const PartitionSites& sites, const Vec3d& q, int nat, double weighted, RealArray* forces)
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
        const double part = ref_partition(sites, nat, weighted, forces);
        if (!forces || !part) return part;
        // The point moves with image 0, at fixed Cartesian offset.
        for (size_t i = 1; i < distances.size(); ++i)
        {
            constexpr double dist_tol = 1.e-14;
            if (!grad[i] || distances[i] <= dist_tol) continue;
            const size_t j = selected[i];
            const Vec3d bond = sites.centers[j] - sites.centers[0];
            const Vec3d v = (q - sites.centers[j]) * (grad[i] / distances[i]);
            add_image_force(*forces, nat, sites.owners[0], sites.owners[j], bond, v);
        }
        return part;
    }
};

TEST(Partition, DistantSpeciesLeavesLocalWeightsUnchanged)
{
    const TestRadialNao smooth;
    TestRadialNao steep = smooth;
    for (double& slope : steep.dpsi_dr) slope *= 4.;
    using TestNaoShells = std::vector<std::vector<const TestRadialNao*>>;
    std::vector<TestNaoShells> basis(1,TestNaoShells(4,{&smooth}));
    TestCell cell;
    const AtomGeometry local(cell,basis);
    cell.nat = 3;
    cell.atoms[1].tau[0] = Vec3d(.5,.5,.5);
    basis.emplace_back(4,std::vector<const TestRadialNao*>{&steep});
    const AtomGeometry combined(cell,basis);
    ASSERT_EQ(local.grid_radius,combined.grid_radius);
    ASSERT_NE(combined.orders[0],combined.orders[1]);
    const Vec3d origin;
    const PartitionSites pair(local,0,origin);
    const PartitionSites isolated(combined,0,origin);
    QuadPoints before{{.53,.2,.1,1.,0},{.91,.3,.2,1.,1}};
    QuadPoints after = before;
    becke_weights<TestDevice>(pair,before);
    becke_weights<TestDevice>(isolated,after);
    ASSERT_EQ(2u,before.size());
    ASSERT_EQ(before.size(),after.size());
    for (size_t i = 0; i < before.size(); ++i)
        EXPECT_EQ(before[i].quad_weight,after[i].quad_weight);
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
    const QuadPoints input{{.6,.7,.15,1.,0},{1.2,.2,.01,1.,1},{2.98,-1.,0.,1.,2},
                           {-.1,.3,1.78,1.,3},{4.3,0.,0.,1.,4}};
    QuadPoints samples = input;
    becke_weights<TestDevice>(sites,samples);
    BeckePoint reference;
    RealArray seed;
    RealArray expected(18);
    constexpr double weight_cut = 1.e-15;
    constexpr double ref_tol = 5.e-14;
    for (const QuadPoint& p : input)
    {
        const Vec3d q(p.x,p.y,p.z);
        const double w = reference.ref_weight(sites,q,3,0.,nullptr);
        if (w <= weight_cut) continue;
        ASSERT_LT(seed.size(),samples.size());
        EXPECT_EQ(p.shell,samples[seed.size()].shell);
        EXPECT_LT(std::abs(samples[seed.size()].quad_weight-w),ref_tol);
        const double bar = (.35-p.x)*w;
        seed.push_back(bar);
        reference.ref_weight(sites,q,3,bar,&expected);
    }
    ASSERT_EQ(samples.size(),seed.size());
    TestDevice::Buffer seed_buf;
    seed_buf.load(seed);
    RealArray actual(18);
    becke_forces<TestDevice>(sites,samples,seed_buf.ptr,actual,3);
    for (size_t i = 0; i < actual.size(); ++i)
        EXPECT_LT(std::abs(actual[i]-expected[i]),ref_tol) << i;
}

// Translate every image of a displaced atom. Strain moves image centres,
// while a shell point keeps its Cartesian offset from the host.
double shifted_weight(PartitionSites sites, int component, double step)
{
    for (size_t i = 0; i < sites.centers.size(); ++i)
    {
        Vec3d& p = sites.centers[i];
        if (component >= 9)
            p[(component-9)/3] += step * p[component%3];
        else if (sites.owners[i] == component/3)
            p[component%3] += step;
    }
    const Vec3d q = sites.centers[0] + Vec3d(.62,.75,.19);
    QuadPoints points{{q.x,q.y,q.z,1.,0}};
    becke_weights<TestDevice>(sites,points);
    return points.at(0).quad_weight;
}

TEST(Partition, ForceAndStrainFiniteDifferences)
{
    const PartitionSites sites = image_sites();
    QuadPoints points{{.62,.75,.19,1.,0}};
    becke_weights<TestDevice>(sites,points);
    ASSERT_EQ(1u,points.size());
    const RealArray seed{points[0].quad_weight};
    TestDevice::Buffer seed_buf;
    seed_buf.load(seed);
    RealArray analytic(18);
    becke_forces<TestDevice>(sites,points,seed_buf.ptr,analytic,3);
    constexpr double h = 1.e-5;
    constexpr double deriv_tol = 1.e-8;
    for (int i = 0; i < 18; ++i)
    {
        const double plus = shifted_weight(sites,i,h);
        const double minus = shifted_weight(sites,i,-h);
        const double numeric = (minus-plus)/(2.*h);
        EXPECT_NEAR(analytic[i],numeric,deriv_tol) << i;
    }
}
}
