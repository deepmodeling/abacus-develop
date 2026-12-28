#include "../ri_rs/quadrature.h"
#include "source_base/constants.h"
#include "source_base/element_name.h"
#include "source_base/module_math/math_lebedev_laikov.h"
#include <gtest/gtest.h>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

TEST(GridPlan, DefaultIsPrunedButExplicitProductGridsKeepTheirModifiers)
{
    const rirs::GridPlan defaults(nullptr);
    EXPECT_TRUE(defaults.pruned);
    EXPECT_EQ(defaults.nr, 48);
    EXPECT_EQ(defaults.na, 974);
    EXPECT_DOUBLE_EQ(defaults.cut, 1.e-12);
    const rirs::GridPlan original("256x3470");
    EXPECT_FALSE(original.pruned);
    EXPECT_DOUBLE_EQ(original.cut, 0.);
    EXPECT_DOUBLE_EQ(original.bragg_fraction, 1.);
    EXPECT_EQ(original.partition, rirs::Partition::legacy);
    const rirs::GridPlan uniform("60x974:0:1e-12");
    EXPECT_FALSE(uniform.pruned);
    EXPECT_DOUBLE_EQ(uniform.cut, 1.e-12);
    const rirs::GridPlan pruned("60x1202:1:1e-12:pruned");
    EXPECT_TRUE(pruned.pruned);
    EXPECT_EQ(pruned.map, 1);
    EXPECT_EQ(pruned.na, 1202);
    EXPECT_DOUBLE_EQ(pruned.cut, uniform.cut);
    EXPECT_TRUE(rirs::GridPlan("60x974:pruned").pruned);
    EXPECT_THROW(rirs::GridPlan("60x302:pruned"), std::invalid_argument);
    EXPECT_THROW(rirs::GridPlan("60x974:0:0:other"), std::invalid_argument);
    EXPECT_THROW(rirs::GridPlan("60x974:2"), std::invalid_argument);
    EXPECT_THROW(rirs::GridPlan("4294967356x974"), std::invalid_argument);
    EXPECT_THROW(rirs::GridPlan("60x4294968270:pruned"), std::invalid_argument);
    EXPECT_THROW(rirs::GridPlan("60x974:4294967296:0:tail"), std::invalid_argument);
}

TEST(GridPlan, IndependentRadialAndPartitionOptions)
{
    using rirs::GridPlan;
    using rirs::Partition;
    const GridPlan defaults(nullptr);
    EXPECT_EQ(defaults.map, GridPlan::cosine);
    EXPECT_EQ(defaults.partition, Partition::becke2);
    EXPECT_FALSE(defaults.smooth_aux);
    EXPECT_FALSE(defaults.tail);
    EXPECT_DOUBLE_EQ(GridPlan("60x974:becke2:equal:tail").tail, 4.4);
    EXPECT_DOUBLE_EQ(GridPlan("60x974:tail=3.8").tail, 3.8);
    EXPECT_THROW(GridPlan("60x974:tail=0.4"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:tail=3.8:tail"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:tail=3.8:smooth"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:tail:smooth"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:smooth:tail"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:scale=1"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:mk:bands=1"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:mk:scale=0"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:mk:scale=1:scale=2"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:pruned:bands=nan"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:m4:scale=2x"), std::invalid_argument);
    EXPECT_TRUE(GridPlan("60x974:mk:becke2:smooth").smooth_aux);
    EXPECT_THROW(GridPlan("60x974:smooth:smooth"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:anchored:becke2"), std::invalid_argument);
    EXPECT_DOUBLE_EQ(defaults.bragg_fraction, 0.);
    EXPECT_DOUBLE_EQ(GridPlan("60x974:mk:becke2:equal").bragg_fraction, 0.);
    EXPECT_DOUBLE_EQ(GridPlan("60x1202:pruned:half:ssf").bragg_fraction, .5);
    EXPECT_THROW(GridPlan("60x974:equal"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:ssf:half:equal"), std::invalid_argument);
    const GridPlan radial("60x974:0:1e-12:m4");
    EXPECT_EQ(radial.map, GridPlan::m4);
    EXPECT_FALSE(radial.pruned);
    EXPECT_EQ(radial.partition, Partition::legacy);
    const GridPlan both("60x1202:0:1e-12:pruned:ssf:mk");
    EXPECT_EQ(both.map, GridPlan::mk);
    EXPECT_DOUBLE_EQ(both.cut, radial.cut);
    EXPECT_TRUE(both.pruned);
    EXPECT_EQ(both.partition, Partition::ssf);
    const GridPlan partition("60x974:becke3");
    EXPECT_EQ(partition.map, 0);
    EXPECT_EQ(partition.partition, Partition::becke3);
    EXPECT_EQ(GridPlan("60x974:1:becke2").partition, Partition::becke2);
    EXPECT_THROW(GridPlan("60x974:mk:m4"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:1:0:m4"), std::invalid_argument);
    EXPECT_THROW(GridPlan("60x974:ssf:becke3"), std::invalid_argument);
}

TEST(GridPlan, RejectsMalformedOrUnrepresentableGrids)
{
    for (const char* spec : {"", "x974", "0x974", "60x0", "60x975", "60x974junk",
                             "60x974:", "60x974::pruned", "60x974:0:", "60x974:0:-1",
                             "60x974:0:nan", "60x974:0:inf", "60x974:0:1e9999",
                             "60x974:0:1e-9999", "60x974:0:1.0e-8x", "60x974:0:0x1p3",
                             "60x974:mk:scale= 1", "60x974:tail=1e9999", "60x974:tail=",
                             "60x974:pruned:pruned", "2147483647x5810", "2147483647x974:pruned"})
    {
        EXPECT_THROW((void)rirs::GridPlan(spec), std::invalid_argument) << spec;
    }
}

TEST(GridPlan, ConsecutiveCalculationsUseIndependentOptions)
{
    const rirs::GridPlan first("60x974:becke2:equal:tail");
    const rirs::GridPlan second("60x1202:pruned:ssf");
    EXPECT_DOUBLE_EQ(first.tail, 4.4);
    EXPECT_EQ(first.partition, rirs::Partition::becke2);
    EXPECT_DOUBLE_EQ(second.tail, 0.);
    EXPECT_EQ(second.partition, rirs::Partition::ssf);
    EXPECT_DOUBLE_EQ(second.bragg_fraction, 1.);
}

TEST(RadialShells, PhysicalErfcTailSurvivesOldMgBoundary)
{
    const double omega = .11;
    const double width = .4 / omega;
    const double ratio = rirs::screened_mesh_ratio(801, .01, omega, 4.4);
    const double reduced = rirs::screened_mesh_ratio(801, .01, omega, 3.8);
    const int reduced_mesh = static_cast<int>(801 * reduced) | 1;
    const double intact = .01 * (reduced_mesh - 1) - width;
    EXPECT_GE(intact, 8. + 3.4 / omega);
    EXPECT_LT(intact, 8. + 3.4 / omega + .02);
    const int nr = static_cast<int>(801 * ratio) | 1;
    const double end = .01 * (nr - 1);
    EXPECT_NEAR(end, 48., 1.e-12);
    const double gap = end - 33.639;
    double value = -1.094022003795037e-5;
    double slope = 2.6963546095753777e-6;
    rirs::taper_auxiliary(gap, width, value, slope);
    EXPECT_DOUBLE_EQ(value, -1.094022003795037e-5);
    EXPECT_DOUBLE_EQ(slope, 2.6963546095753777e-6);
    const double h = 1.e-4;
    for (const double offset : {width, 2.5, .8, .001, 0., -.01})
    {
        double values[3] = {};
        double analytic = 0.;
        for (int i = -1; i <= 1; ++i)
        {
            const double distance = offset - i * h;
            const double phase = 40.2 * distance;
            double y = 3.e-9 * std::cos(phase);
            double dy = 3.e-9 * 40.2 * std::sin(phase);
            rirs::taper_auxiliary(distance, width, y, dy);
            values[i + 1] = y;
            if (!i) analytic = dy;
        }
        const double fd = (values[2] - values[0]) / (2 * h);
        EXPECT_NEAR(fd, analytic, 1.e-10);
        if (offset <= 0.) EXPECT_EQ(values[1], 0.);
    }
}

TEST(RadialShells, ScreenedPotentialHasConsistentValueAndSlopeAtTheLastKnot)
{
    const double cutoff = 33.64;
    const double last = -1.094022003795037e-5;
    const double slope = 2.6963546095753777e-6;
    const double h = 1.e-4;
    for (const double gap : {.6, .5, .4, .25, .03, .001, 0., -.001})
    {
        const double r = cutoff - gap;
        double samples[5] = {};
        double analytic = 0.;
        for (int i = -2; i <= 2; ++i)
        {
            const double dr = r + i * h - cutoff;
            double f = last + (dr + .001) * slope;
            double df = slope;
            const double distance = -dr;
            rirs::smooth_auxiliary(distance, f, df);
            samples[i + 2] = f;
            if (i == 0) analytic = df;
        }
        const double numeric = (8 * (samples[3] - samples[1]) + samples[0] - samples[4]) / (12 * h);
        EXPECT_NEAR(analytic, numeric, 1.e-10);
        if (gap >= .5) EXPECT_DOUBLE_EQ(analytic, slope);
        if (gap == .25) EXPECT_DOUBLE_EQ(samples[2], .5 * (last - .249 * slope));
        if (gap == .001) EXPECT_LT(std::abs(samples[2]), 1.e-13);
        if (gap <= 0.)
        {
            EXPECT_EQ(samples[2], 0.);
            EXPECT_EQ(analytic, 0.);
        }
    }
}

TEST(RadialShells, BraggRadiiUseBohrFromHydrogenThroughLawrencium)
{
    for (int z = 1; z <= 103; ++z)
    {
        const int index = z - 1;
        const std::string& symbol = ModuleBase::element_name.at(index);
        EXPECT_GT(rirs::bragg_bohr(symbol), 0.);
    }
    EXPECT_DOUBLE_EQ(rirs::bragg_bohr("H"), 0.35 / ModuleBase::BOHR_TO_A);
    EXPECT_DOUBLE_EQ(rirs::bragg_bohr("Si"), 1.10 / ModuleBase::BOHR_TO_A);
    EXPECT_DOUBLE_EQ(rirs::bragg_bohr("Au"), 1.35 / ModuleBase::BOHR_TO_A);
    EXPECT_DOUBLE_EQ(rirs::bragg_bohr("Lr"), 1.75 / ModuleBase::BOHR_TO_A);
    EXPECT_THROW(rirs::bragg_bohr("Rf"), std::invalid_argument);
    EXPECT_THROW(rirs::bragg_bohr("X"), std::invalid_argument);
}

TEST(RadialShells, RadialScaleAndAngularBandsAreIndependent)
{
    const double bragg = rirs::bragg_bohr("Mg");
    const rirs::GridPlan base("75x1202:pruned:mk:scale=1.25");
    const rirs::GridPlan changed("75x1202:pruned:mk:scale=1.25:bands=.8:becke2:equal:tail");
    const rirs::RadialShells standard(base, 8., bragg);
    const rirs::RadialShells shifted(changed, 8., bragg);
    const double scaled = 1.25 * bragg;
    const rirs::GridPlan unpruned("75x1202:mk");
    const rirs::RadialShells full(unpruned, 8., scaled);
    EXPECT_NE(standard.size(), shifted.size());
    for (int j = 0; j < base.nr; ++j)
    {
        EXPECT_DOUBLE_EQ(full[j].radius, standard[j].radius);
        EXPECT_DOUBLE_EQ(full[j].dr, shifted[j].dr);
        const double reduced = full[j].radius / (.8 * bragg);
        EXPECT_EQ(shifted[j].count, rirs::angular_size(reduced, 1202));
    }
}

TEST(RadialShells, UnprunedGridKeepsLebedevPointsAndWeights)
{
    const int nr = 60;
    const double extent = 8.;
    for (const int peak : {590, 974, 1202})
    {
        ModuleBase::Lebedev_laikov_grid original(peak);
        original.generate_grid_points();
        for (const int mapping : {0, 1})
        {
            const std::string spec = "60x" + std::to_string(peak);
            const char* rule = spec.c_str();
            rirs::GridPlan grid(rule);
            grid.map = mapping;
            const rirs::RadialShells shells(grid, extent, 0.);
            ASSERT_EQ(shells.size(), nr * peak);
            for (int j = 0; j < nr; ++j)
            {
                const rirs::RadialShell& shell = shells[j];
                const double v = (j + .5) / nr;
                const double u = M_PI * (j + .5) / nr;
                const double radius = mapping ? extent * v * v : .5 * extent * (1 - std::cos(u));
                const double dr = mapping ? 2 * extent * v / nr : .5 * extent * M_PI * std::sin(u) / nr;
                ASSERT_EQ(shell.count, peak);
                EXPECT_DOUBLE_EQ(shell.radius, radius);
                EXPECT_DOUBLE_EQ(shell.dr, dr);
                for (int k = 0; k < peak; ++k)
                {
                    const ModuleBase::Vector3<double> offset = radius * original.get_grid_coor()[k];
                    const ModuleBase::Vector3<double> point = shell.radius * shell.rule->get_grid_coor()[k];
                    for (int i = 0; i < 3; ++i) ASSERT_EQ(point[i], offset[i]);
                    ASSERT_EQ(shell.rule->get_weight()[k], original.get_weight()[k]);
                }
            }
        }
    }
}

TEST(RadialShells, PrunedShellsKeepNormalizedWeightsAndTranslatedOffsets)
{
    using ModuleBase::Vector3;
    const Vector3<double> center(1.5, 7.75, -2.);
    const Vector3<double> shift(2.4, 0.2, 3.);
    for (const int peak : {974, 1202})
        for (const std::string element : {"H", "Si", "Ba", "Ti", "O", "Lr"})
        {
            const double bragg = rirs::bragg_bohr(element);
            const std::string spec = "60x" + std::to_string(peak) + ":pruned";
            const char* description = spec.c_str();
            const rirs::GridPlan grid(description);
            const rirs::RadialShells shells(grid, 10., bragg);
            ASSERT_LT(shells.size(), 60 * peak);
            int count = 0;
            for (int j = 0; j < 60; ++j)
            {
                const rirs::RadialShell& shell = shells[j];
                ASSERT_EQ(shell.first, count);
                double weight = 0.;
                for (int k = 0; k < shell.count; ++k)
                {
                    const Vector3<double> d = shell.radius * shell.rule->get_grid_coor()[k];
                    const Vector3<double> moved = center + shift + shell.radius * shell.rule->get_grid_coor()[k];
                    ASSERT_LT((moved - shift - (center + d)).norm(), 1.e-13);
                    weight += shell.rule->get_weight()[k];
                    ++count;
                }
                EXPECT_NEAR(weight, 4 * M_PI, 1.e-12);
            }
            EXPECT_EQ(count, shells.size());
        }
}

TEST(RadialShells, FiniteMapsIntegrateSmoothDensityIndependentlyOfPruning)
{
    for (const int mapping : {rirs::GridPlan::m4, rirs::GridPlan::mk})
    {
        double previous = 0.;
        for (const std::string element : {"O", "Si", "Ba"})
        {
            const double bragg = rirs::bragg_bohr(element);
            rirs::GridPlan grid("60x1202");
            grid.map = mapping;
            const rirs::RadialShells full(grid, 10., bragg);
            grid.pruned = true;
            const rirs::RadialShells pruned(grid, 10., bragg);
            EXPECT_EQ(full.size(), 60 * 1202);
            EXPECT_LT(pruned.size(), full.size());
            EXPECT_GT(full[25].radius, previous);
            previous = full[25].radius;
            double integral = 0.;
            double last = 0.;
            for (int j = 0; j < 60; ++j)
            {
                const double r = full[j].radius;
                const double dr = full[j].dr;
                EXPECT_GT(r, last);
                EXPECT_LT(r, 10.);
                EXPECT_GT(dr, 0.);
                EXPECT_DOUBLE_EQ(pruned[j].radius, r);
                EXPECT_DOUBLE_EQ(pruned[j].dr, dr);
                const double rho = r / bragg;
                EXPECT_EQ(pruned[j].count, rirs::angular_size(rho, 1202));
                const double exponent = -r * r;
                integral += r * r * std::exp(exponent) * dr;
                last = r;
            }
            EXPECT_GT(last, 9.5);
            EXPECT_NEAR(integral, std::sqrt(M_PI) / 4., 1.e-10);
        }
    }
}
