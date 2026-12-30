#include "test_backend.h"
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


/// Normalize the centre weight and optionally differentiate all distances.
template<int iterations>
inline double partition_response(const Row& r, Row* grad)
{
    const double nearest = *std::min_element(r.begin(), r.end());
    if (grad) grad->assign(r.size(), 0.);
    if (r[0] >= nearest + partition_width) return 0.;
    Row weights(r.size());
    double total = 0.;
    for (size_t i = 0; i < r.size(); ++i)
    {
        if (r[i] >= nearest + partition_width) continue;
        double w = 1.;
        for (size_t j = 0; j < r.size(); ++j)
        {
            if (i == j || r[j] >= r[i] + partition_width) continue;
            const double difference = r[i] - r[j];
            w *= distance_switch<iterations>(difference).value;
        }
        weights[i] = w;
        total += w;
    }
    const double own = weights[0] / total;
    if (!grad) return own;
    for (size_t i = 0; i < r.size(); ++i)
    {
        if (!weights[i]) continue;
        const double adj = ((i == 0) - own) * weights[i] / total;
        for (size_t j = 0; j < r.size(); ++j)
        {
            if (i == j || r[j] >= r[i] + partition_width) continue;
            const double difference = r[i] - r[j];
            const Switch factor = distance_switch<iterations>(difference);
            const double change = adj * factor.slope / factor.value;
            (*grad)[i] += change;
            (*grad)[j] -= change;
        }
    }
    return own;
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
        double mu;
        Switch factor;
    };

    Pair compare(const PartitionSites& sites, size_t i, size_t j) const
    {
        const size_t a = selected[i];
        const size_t b = selected[j];
        const double inv = 1. / (sites.centers[b] - sites.centers[a]).norm();
        const double mu = (distances[i] - distances[j]) * inv;
        const Switch factor = pair_switch(mu, 0., sites.kind);
        return {inv, mu, factor};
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
                // d mu also contains -mu dR_ij/R_ij. Use the full image
                // separation for the virial, including same-owner pairs.
                const size_t a = selected[i];
                const size_t b = selected[j];
                const Point bond = sites.centers[b] - sites.centers[a];
                const Point force = bond * (pair.mu * c * pair.inv);
                add_image_force(*forces, nat, sites.owners[a], sites.owners[b], bond, force);
            }
        }
        return own;
    }

  public:
    template<int iterations>
    double weight(const PartitionSites& sites, const Point& q, int nat, double weighted, Row* forces)
    {
        const bool distance_rule = sites.kind == Partition::distance;
        const double own = (q - sites.centers[0]).norm();
        if (!distance_rule && own >= sites.radius) return 0.;
        const double bound = distance_rule ? own + 2 * partition_width : sites.radius;
        distances.clear();
        selected.clear();
        for (size_t j = 0; j < sites.centers.size(); ++j)
        {
            const double d = (q - sites.centers[j]).norm();
            if (distance_rule && own >= d + partition_width) return 0.;
            if (d >= bound) continue;
            distances.push_back(d);
            selected.push_back(j);
        }
        Row* slopes = forces ? &grad : nullptr;
        const double part = distance_rule ? partition_response<iterations>(distances, slopes)
                                   : normalized(sites, nat, weighted, forces);
        if (!forces || !part) return part;
        // The point moves with image 0, at fixed Cartesian offset.
        const double scale = distance_rule ? weighted / part : 1.;
        for (size_t i = 1; i < distances.size(); ++i)
        {
            if (!grad[i] || distances[i] <= 1.e-14) continue;
            const size_t j = selected[i];
            const Point bond = sites.centers[j] - sites.centers[0];
            const Point v = (q - sites.centers[j]) * (scale * grad[i] / distances[i]);
            add_image_force(*forces, nat, sites.owners[0], sites.owners[j], bond, v);
        }
        return part;
    }
};

TEST(Partition, WeightsAndImageForces)
{
    PartitionSites sites;
    sites.centers = {{0.,0.,0.},{1.8,.3,.4},{-1.,2.,.3},{3.,-1.,0.},{-3.7,.3,.8}};
    sites.owners = {0,1,2,0,1};
    sites.radius = 4.;
    for (const Partition kind : {Partition::distance,Partition::ssf,Partition::becke2})
    {
        sites.kind = kind;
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
            const double w = reference.weight<2>(sites,q,3,0.,nullptr);
            if (w <= 1.e-15) continue;
            ASSERT_LT(seed.size(),samples.size());
            EXPECT_EQ(p.shell,samples[seed.size()].shell);
            EXPECT_LT(std::abs(samples[seed.size()].measure-w),1.e-13);
            const double bar = (.35-p.x)*w;
            seed.push_back(bar);
            reference.weight<2>(sites,q,3,bar,&expected);
        }
        ASSERT_EQ(samples.size(),seed.size());
        TestDevice::Buffer device;
        device.load(seed);
        Row actual(18);
        partition_forces<TestDevice>(sites,samples,device.data,actual,3);
        for (size_t i = 0; i < actual.size(); ++i)
            EXPECT_LT(std::abs(actual[i]-expected[i]),1.e-13) << i;
    }
}
}
