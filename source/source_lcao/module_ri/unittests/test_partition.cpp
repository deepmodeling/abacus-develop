#include "source_lcao/module_ri/streaming/partition.h"
#include <gtest/gtest.h>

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
    Row radii(4, bragg_bohr("Si"));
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
    const int rule = static_cast<int>(kind);
    const double residual = std::abs(sum - 1.);
    std::printf("PARTITION,%d,%d,%d,%.2f,%.2e,%.17g,%.17g,%.17g,%.17g,%.1f\n",
                iterations, rule, equal, radius, h, w, residual, errors[0], errors[1], fraction);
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
    const Row radii{bragg_bohr("Mg"), bragg_bohr("O")};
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
}
