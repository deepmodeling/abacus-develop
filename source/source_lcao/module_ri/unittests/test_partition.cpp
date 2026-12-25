#include "../ri_rs/partition.h"
#ifdef __CUDA
#include "../ri_rs/becke_sampling.h"
#include <cuda_runtime.h>
#endif
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace
{
using namespace rirs;
constexpr double h = 1.e-4;
const Point offset(1.01, 1.31, -.64);

template<int iterations>
double displaced(PartitionSites sites, int component, double step)
{
    for (size_t i = 0; i < sites.centers.size(); ++i)
    {
        Point& center = sites.centers[i];
        if (component < 9)
        {
            if (component / 3 == sites.owners[i]) center[component % 3] += step;
        }
        else center[component / 3 - 3] += step * center[component % 3];
    }
    const Point q = sites.centers.front() + offset;
    PartitionPoint sample;
    return sample.weight<iterations>(sites, q, 3, 0., nullptr);
}

template<int iterations>
void check_response(Partition kind, bool equal, double radius, double fraction)
{
    const Points centers{{.34,-.17,.42}, {3.1,.43,-.55}, {1.91,2.64,.27}, {-1.37,2.31,.86}};
    const std::vector<int> owners{0, 1, 2, 0};
    const double silicon = bragg_bohr("Si");
    Row radii(4, silicon);
    if (!equal)
    {
        radii[1] = bragg_bohr("Mg");
        radii[2] = bragg_bohr("O");
    }
    const PartitionSites sites(centers, owners, radii, radius, kind, fraction);
    const Point q = centers[0] + offset;
    double sum = 0.;
    PartitionPoint sample;
    for (size_t i = 0; i < centers.size(); ++i)
    {
        PartitionSites moved = sites;
        std::swap(moved.centers[0], moved.centers[i]);
        std::swap(moved.owners[0], moved.owners[i]);
        std::swap(moved.bragg[0], moved.bragg[i]);
        sum += sample.weight<iterations>(moved, q, 3, 0., nullptr);
    }
    EXPECT_NEAR(sum, 1., 1.e-14);
    const double w = sample.weight<iterations>(sites, q, 3, 0., nullptr);
    ASSERT_GT(w, .01);
    ASSERT_LT(w, .99);
    if (!equal && radius == 10. && fraction == 1.)
    {
        if (kind == Partition::ssf) EXPECT_NEAR(w, .30661388512408966, 1.e-14);
        if (kind == Partition::becke2) EXPECT_NEAR(w, .35554257040751464, 1.e-14);
        if (kind == Partition::becke3) EXPECT_NEAR(w, .3095601728804006, 1.e-14);
    }
    const double point[] = {q.x, q.y, q.z, w};
    const double bar = 1.;
    Row direct(18);
    Row translated(18);
    partition_force<iterations>(3, sites, 1, point, &bar, direct);
    partition_force<iterations>(3, sites, 1, point, nullptr, translated);
    EXPECT_EQ(direct, translated);
    double errors[2] = {};
    const double twice = 2 * h;
    const double minus = -h;
    const double minus_twice = -twice;
    for (int c = 0; c < 18; ++c)
    {
        const double left2 = displaced<iterations>(sites, c, minus_twice);
        const double left = displaced<iterations>(sites, c, minus);
        const double right = displaced<iterations>(sites, c, h);
        const double right2 = displaced<iterations>(sites, c, twice);
        const double negative_gradient = (8 * (left - right) + right2 - left2) / (12 * h);
        const double error = std::abs(direct[c] - negative_gradient);
        ASSERT_TRUE(std::isfinite(error));
        errors[c / 9] = std::max(errors[c / 9], error);
    }
    EXPECT_LE(errors[0], 1.e-10);
    EXPECT_LE(errors[1], 1.e-10);
}

TEST(Partition, NormalizationAndMovingImageDerivatives)
{
    for (const Partition kind : {Partition::legacy, Partition::ssf, Partition::becke2, Partition::becke3})
        for (const bool equal : {false, true})
            for (const double radius : {10., 3.8})
            {
                for (const double fraction : {1., .5, 0.})
                {
                    if (kind == Partition::legacy && fraction != 1.) continue;
                    check_response<2>(kind, equal, radius, fraction);
                    check_response<3>(kind, equal, radius, fraction);
                }
            }
}

TEST(Partition, VanishingProductsAndBraggDirection)
{
    const Points centers{{0.,0.,0.}, {4.,0.,0.}};
    const std::vector<int> owners{0, 1};
    const double magnesium = bragg_bohr("Mg");
    const double oxygen = bragg_bohr("O");
    const Row radii{magnesium, oxygen};
    for (const Partition kind : {Partition::ssf, Partition::becke2, Partition::becke3})
    {
        const PartitionSites sites(centers, owners, radii, 10., kind, 1.);
        PartitionPoint sample;
        Row forces(15);
        const Point midpoint(2.,0.,0.);
        EXPECT_GT(sample.weight<3>(sites, midpoint, 2, 0., nullptr), .5);
        const Row empty;
        const PartitionSites equal(centers, owners, empty, 10., kind, 0.);
        EXPECT_DOUBLE_EQ(sample.weight<3>(equal, midpoint, 2, 0., nullptr), .5);
        EXPECT_EQ(sample.weight<3>(sites, centers[1], 2, 1., &forces), 0.);
        EXPECT_EQ(sample.weight<3>(sites, centers[0], 2, 1., &forces), 1.);
        EXPECT_EQ(forces, Row(15));
    }
}

// A Cartesian quadrature offset remains attached to its host atom.
TEST(Partition, SelfImageStrainMatchesCartesianOffsetDifference)
{
    const Point offset(1.2,0.7,-0.3);
    const Point image(2.6,-0.4,0.1);
    const Point delta = offset - image;
    const Row distances{offset.norm(),delta.norm()};
    Row slopes;
    partition_response<3>(distances, &slopes);
    const Point grad = delta * (slopes[1]/distances[1]);
    Row forces(3);
    Row with_strain(12);
    // A periodic image of the host has zero net force but a finite virial.
    add_image_force(forces,1,0,0,image,grad);
    add_image_force(with_strain,1,0,0,image,grad);
    const double h = 1e-5;
    for (int i = 0; i < 3; ++i)
    {
        EXPECT_EQ(forces[i], 0.);
        EXPECT_EQ(with_strain[i], 0.);
        for (int j = 0; j < 3; ++j)
        {
            Point plus = image;
            Point minus = image;
            plus[i] += h * image[j];
            minus[i] -= h * image[j];
            const Row rp{offset.norm(),(offset-plus).norm()};
            const Row rm{offset.norm(),(offset-minus).norm()};
            const double left = partition_response<3>(rm, nullptr);
            const double right = partition_response<3>(rp, nullptr);
            const double fd = (left - right) / (2 * h);
            EXPECT_LT(std::abs(with_strain[3 + 3*i + j] - fd), 1.e-8);
        }
    }
}

// For F = I + h e_i e_j^T use its exact inverse transpose and determinant.
double reciprocal_energy(Point q, const Point& slope, int i, int j, double h)
{
    const double det = i == j ? 1+h : 1.;
    q[j] -= h*q[i]/det;
    const double column = 1 + slope*q;
    return column * column / det;
}

void check_reciprocal_strain(const Point& q)
{
    const Point slope(0.4,-0.3,0.5);
    const double column = 1 + slope*q;
    const Point dq = column*slope;
    const double volume_term = column*column;
    double response[9]={};
    // For fixed fractional centres only the inverse wave vector and
    // the reciprocal volume vary under homogeneous strain.
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j) response[3*i+j] -= 2 * q[i] * dq[j];
        response[3*i+i] -= volume_term;
    }
    const double h = 1e-5;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
        {
            const double plus = reciprocal_energy(q, slope, i, j, h);
            const double back = -h;
            const double minus = reciprocal_energy(q, slope, i, j, back);
            const double difference = (plus - minus) / (2 * h);
            EXPECT_LT(std::abs(difference - response[3*i+j]), 1.e-8);
        }
}

TEST(Partition, ReciprocalStrainReferenceIncludesGammaVolumeTerm)
{
    const Point shifted(.72, .15, -.31);
    const Point gamma;
    check_reciprocal_strain(shifted);
    check_reciprocal_strain(gamma);
}

TEST(Partition, LegacyDistanceGradientsAreNormalized)
{
    Row distances{1.4, 2.3, 2.1, 3.9, 6.2};
    Row gradient;
    double total = 0.;
    for (size_t a = 0; a < distances.size(); ++a)
    {
        std::swap(distances[a], distances[0]);
        total += partition_response<3>(distances, &gradient);
        double sum = 0.;
        for (size_t b = 0; b < distances.size(); ++b)
        {
            Row plus = distances;
            Row minus = distances;
            plus[b] += 1.e-5;
            minus[b] -= 1.e-5;
            const double high = partition_response<3>(plus, nullptr);
            const double low = partition_response<3>(minus, nullptr);
            const double fd = (high - low) / 2.e-5;
            EXPECT_LT(std::abs(fd - gradient[b]), 1.e-8);
            sum += gradient[b];
        }
        EXPECT_LT(std::abs(sum), 1.e-14);
        std::swap(distances[a], distances[0]);
    }
    EXPECT_LT(std::abs(total - 1.), 1.e-14);
}

TEST(Partition, DeviceRuleExcludesBlochAndAdjustedRadii)
{
    const GridPlan equal("60x974:becke2:equal");
    const GridPlan adjusted("60x974:becke2:half");
    const GridPlan ssf("60x974:ssf:equal");
    const GridPlan legacy(nullptr);
    EXPECT_TRUE(device_partition(equal, false));
    EXPECT_FALSE(device_partition(equal, true));
    EXPECT_FALSE(device_partition(adjusted, false));
    EXPECT_FALSE(device_partition(ssf, false));
    EXPECT_FALSE(device_partition(legacy, false));
}

TEST(Partition, SharedMemoryLimitIncludesTheOrigin)
{
    const Points centers(512);
    const std::vector<int> owners(512, 0);
    const Row radii;
    PartitionSites sites(centers, owners, radii, 3., Partition::becke2, 0.);
    EXPECT_TRUE(fits_becke_block(sites));
    sites.centers.push_back(centers.front());
    sites.owners.push_back(0);
    EXPECT_FALSE(fits_becke_block(sites));
}

#ifdef __CUDA
TEST(BeckeGrid, EqualRadiiForceAndVirial)
{
    const Points centers = {{0., 0., 0.}, {1.6, .3, 0.}, {-.1, 1.2, .6}, {.2, .2, -2.5}, {2.98, 0., .1}};
    const std::vector<int> owners = {0, 1, 2, 0, 1};
    const Row radii;
    const double radius = 3.;
    const PartitionSites sites(centers, owners, radii, radius, Partition::becke2, 0.);
    const Row points = {.6, .3, -.4, .8, -.1, .6, .9, -.65, .2, .1, -1.2, .2,
                        0., 0., 0., .5, 3., 0., 0., .3, 2.9999, 0., 0., .9};
    const Row adjoint = {-.2, .7, 1., .33, -.25, -.3};
    const int count = static_cast<int>(adjoint.size());
    Buffer images;
    Buffer q;
    Buffer bars;
    Buffer result;
    Row packed(2);
    append_becke_images(packed, 0, sites);
    images.load(packed);
    q.load(points);
    bars.load(adjoint);
    Row values(count);
    result.reserve(18);
    becke_batch(radius, count, 0, images.data, q.data, nullptr, result.data);
    const size_t bytes = values.size() * sizeof(double);
    ASSERT_EQ(cudaSuccess, cudaMemcpy(values.data(), result.data, bytes, cudaMemcpyDeviceToHost));
    PartitionPoint point;
    Row expected(18);
    for (int i = 0; i < count; ++i)
    {
        const double* p = points.data() + 4 * i;
        const Point xyz(p[0], p[1], p[2]);
        const double weighted = p[3] * adjoint[i];
        const double own = point.weight<3>(sites, xyz, 3, weighted, &expected);
        EXPECT_LT(std::abs(own - values[i]), 1.e-12) << i;
    }
    for (const int stress : {0, 9})
    {
        const int components = 9 + stress;
        Row actual(components);
        result.load(actual);
        becke_batch(radius, count, stress, images.data, q.data, bars.data, result.data);
        const size_t length = actual.size() * sizeof(double);
        ASSERT_EQ(cudaSuccess, cudaMemcpy(actual.data(), result.data, length, cudaMemcpyDeviceToHost));
        for (size_t i = 0; i < actual.size(); ++i)
        {
            const double difference = std::abs(actual[i] - expected[i]);
            EXPECT_LT(difference, 1.e-12) << i;
        }
    }
}

TEST(BeckeGrid, BatchBoundariesPreserveShellOrderAndMeasure)
{
    const GridPlan plan("19x974:0:1e-12:becke2:equal");
    const double radius = 3.;
    const RadialShells shells(plan, radius, 0.);
    const Point center(.1, -.2, .3);
    const Points centers{center};
    const std::vector<int> owners{0};
    const Row radii;
    const PartitionSites sites(centers, owners, radii, radius, plan.partition, plan.bragg_fraction);
    BeckeSampling becke(plan, false);
    ASSERT_TRUE(becke.prepare(sites));
    Row direct;
    Row periodic;
    becke.weights(plan, shells, center, false, direct);
    becke.weights(plan, shells, center, true, periodic);
    ASSERT_GT(shells.size(), 16384);
    ASSERT_EQ(direct.size(), 4u * shells.size());
    ASSERT_EQ(periodic.size(), 2u * shells.size());
    for (int j = 0; j < plan.nr; ++j)
    {
        const RadialShell& ring = shells[j];
        for (int k = 0; k < ring.count; ++k)
        {
            const int i = ring.first + k;
            const Point q = center + ring.radius * ring.rule->get_grid_coor()[k];
            const double w = ring.dr * ring.radius * ring.radius * ring.rule->get_weight()[k];
            for (int axis = 0; axis < 3; ++axis) ASSERT_DOUBLE_EQ(direct[4*i+axis], q[axis]);
            ASSERT_DOUBLE_EQ(direct[4*i+3], w);
            ASSERT_EQ(periodic[2*i], i);
            ASSERT_DOUBLE_EQ(periodic[2*i+1], w);
        }
    }
}
#endif
} // namespace
