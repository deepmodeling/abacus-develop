#include "../exchange.h"
#include "../precision.h"
#include <gtest/gtest.h>

TEST(Exchange, OuterCycleConvergenceAndLimit)
{
    using rirs::ExxStep;
    using rirs::outer_step;
    constexpr int semilocal = 0;
    constexpr int first = 1;
    constexpr int limit = 2;
    constexpr int past_limit = 3;
    constexpr int unchanged = 1;
    constexpr int mixed = 4;
    constexpr double threshold = 1.e-6;
    constexpr double small = 1.e-8;
    constexpr double large = 1.e-3;
    constexpr bool separate = true;
    constexpr bool combined = false;
    EXPECT_EQ(ExxStep::Repeat, outer_step(semilocal, limit, separate, unchanged, small, threshold));
    EXPECT_EQ(ExxStep::Repeat, outer_step(first, limit, separate, mixed, large, threshold));
    EXPECT_EQ(ExxStep::Limit, outer_step(limit, limit, separate, mixed, threshold, threshold));
    EXPECT_EQ(ExxStep::Limit, outer_step(past_limit, limit, separate, mixed, large, threshold));
    EXPECT_EQ(ExxStep::Converged, outer_step(limit, limit, separate, unchanged, large, threshold));
    EXPECT_EQ(ExxStep::Converged, outer_step(limit, limit, separate, mixed, small, threshold));
    EXPECT_EQ(ExxStep::Converged, outer_step(first, limit, combined, mixed, large, threshold));
}

TEST(Precision, SinglePointCrossing)
{
    using rirs::sparse::support_window;
    const double lambda = 1.e-12;
    const double cut = 5.5;
    const double step = 1.e-4;
    constexpr double force_tol = 1.e-7;
    constexpr double area_tol = 1.e-6;
    constexpr double slope_tol = 1.e-10;
    // A normalized one-row solve Z=(G+lambda)*s^2/(G*s^2+lambda).
    for (double gram_diag : {1.e-12,1.e-10,1.e-8,1.e-6,1.e-4,1.e-2,1.})
    {
        double previous = 1.;
        double peak = 0.;
        double area = 0.;
        for (int i = -5100; i <= 100; ++i)
        {
            const double r = cut+i*step;
            const rirs::Switch window = support_window(r,cut);
            const double square = window.value*window.value;
            const double denom = gram_diag*square+lambda;
            const double energy = 1.-lambda*(1.-square)/denom;
            const double force = -2.*lambda*(gram_diag+lambda)*window.value*window.slope/(denom*denom);
            ASSERT_LE(energy,previous);
            ASSERT_GE(force,0.);
            if (i >= -1) EXPECT_LT(force,force_tol);
            previous = energy;
            peak = std::max(peak,force);
            area += step*force;
        }
        EXPECT_NEAR(area,1.,area_tol);
        EXPECT_LT(peak,23.);
        EXPECT_EQ(0.,previous);
    }
    for (double r : {4.9,5.0625,5.125,5.25,5.375,5.49,5.6})
    {
        constexpr double h = 1./16384.;
        double (*s)(double) = [](double x) { return support_window(x,5.5).value; };
        const double fd = (s(r-2*h)-8*s(r-h)+8*s(r+h)-s(r+2*h))/(12*h);
        const double slope = support_window(r,cut).slope;
        EXPECT_NEAR(fd,slope,slope_tol);
    }
}

TEST(Precision, ShellsAndPhysicalRange)
{
    using rirs::sparse::FitOptions;
    const FitOptions fast("fast",.11,0);
    const FitOptions normal("normal",.11,128);
    const FitOptions tight("tight",.11,16);
    EXPECT_GT(fast.radial_step,normal.radial_step);
    EXPECT_GT(normal.radial_step,tight.radial_step);
    EXPECT_LT(fast.angular,normal.angular);
    EXPECT_EQ(974,normal.angular);
    EXPECT_LT(normal.angular,tight.angular);
    EXPECT_DOUBLE_EQ(.82,normal.share_fraction);
    EXPECT_LT(normal.domain_fraction,tight.domain_fraction);
    EXPECT_DOUBLE_EQ(.003,normal.floor);
    EXPECT_DOUBLE_EQ(normal.floor,fast.floor);
    EXPECT_DOUBLE_EQ(normal.floor,tight.floor);
    EXPECT_EQ(16.,normal.radius);
    const double metal = normal.pair_cutoff(7.,7.,3);
    EXPECT_EQ(1.,normal.pair_window(5.551,metal).value);
    EXPECT_EQ(4,normal.shell_order(.8,3));
    EXPECT_EQ(11,normal.shell_order(10.,3));
    EXPECT_EQ(8,normal.shell_order(10.,0));
    EXPECT_GE(tight.pair_cutoff(7.,7.,3),metal);
    const double reach = normal.pair_cutoff(8.,8.,0);
    EXPECT_EQ(1.,normal.pair_window(5.27,reach).value);
    const rirs::Switch transition = normal.pair_window(5.33,reach);
    EXPECT_GT(transition.value,0.);
    EXPECT_LT(transition.value,1.);
    EXPECT_LT(transition.slope,0.);
    EXPECT_EQ(0.,normal.pair_window(5.40,reach).value);
    EXPECT_LT(rirs::sparse::screen_radius(.2),normal.radius);
    EXPECT_THROW(FitOptions("unknown",.11,128),std::invalid_argument);
}

TEST(Precision, AngularResolutionFollowsPhysicalRadius)
{
    using rirs::sparse::FitOptions;
    for (const char* preset : {"fast", "normal", "tight"})
    {
        const FitOptions options(preset, .11, 128);
        const FitOptions screened(preset, .2, 0);
        int order = options.shell_order(0.,0);
        int points = options.shell_points(0.);
        EXPECT_EQ(4, order);
        EXPECT_EQ(110, points);
        for (int i = 0; i < 64; ++i)
        {
            const double r = (i + .5) * options.radial_step;
            const int next_order = options.shell_order(r,0);
            const int next_points = options.shell_points(r);
            EXPECT_GE(next_order, order);
            EXPECT_GE(next_points, points);
            EXPECT_EQ(next_order, screened.shell_order(r,0));
            EXPECT_EQ(next_points, screened.shell_points(r));
            order = next_order;
            points = next_points;
        }
        EXPECT_EQ(options.multipoles, order);
        EXPECT_EQ(options.angular, points);
        EXPECT_EQ(options.multipoles, options.shell_order(1.8,0));
    }
    const FitOptions normal("normal", .11, 128);
    const FitOptions tight("tight", .11, 128);
    EXPECT_EQ(5, normal.shell_order(1.,0));
    EXPECT_EQ(302, normal.shell_points(1.));
    EXPECT_EQ(974, normal.shell_points(1.8));
    EXPECT_EQ(974, normal.shell_points(2.4));
    EXPECT_EQ(1454, tight.shell_points(2.4));
}
