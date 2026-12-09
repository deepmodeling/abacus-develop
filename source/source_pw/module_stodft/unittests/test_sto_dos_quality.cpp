#include "../sto_dos_quality.h"
#include <functional>
#include "source_base/math_chebyshev.h"
#include <gtest/gtest.h>
#include <cmath>

TEST(StoDosQuality, ExplicitWindowIsIndependentOfHamiltonianInterval)
{
    const ModuleIO::DosWindow wide = ModuleIO::dos_energy_window(-1, 1, true, true, -4, 4, 0.2, 0.5);
    const ModuleIO::DosWindow narrow = ModuleIO::dos_energy_window(-1, 1, true, true, 1.5, 2.5, 0.2, 0.5);
    EXPECT_DOUBLE_EQ(wide.emin, -4);
    EXPECT_DOUBLE_EQ(wide.emax, 4);
    EXPECT_DOUBLE_EQ(narrow.emin, 1.5);
    EXPECT_DOUBLE_EQ(narrow.emax, 2.5);
    // H has the single eigenvalue 0; evaluate the Gaussian tail at E=2,
    // outside its [-1,1] expansion interval, on both requested grids.
    ModuleBase::Chebyshev<double> che(96);
    const double pi = std::acos(-1.0);
    const double expected = std::exp(-8.0) / (0.5 * std::sqrt(2 * pi));
    for (int method = 1; method <= 2; ++method)
    {
        double results[2] = {};
        for (int grid = 0; grid < 2; ++grid)
        {
            const double lower = grid == 0 ? wide.emin : narrow.emin;
            const int index = grid == 0 ? 12 : 1;
            const double energy = lower + 0.5 * index;
            std::function<double(double)> gaussian = [=](const double x) {
                const double value = std::exp(-2 * (x - energy) * (x - energy)) / (0.5 * std::sqrt(2 * pi));
                return method == 1 ? value : std::sqrt(value);
            };
            che.calcoef_real(gaussian);
            double value = 0;
            for (int n = 0; n < che.norder; ++n) { value += che.coef_real[n] * std::cos(n * pi / 2); }
            results[grid] = method == 1 ? value : value * value;
            EXPECT_NEAR(results[grid], expected, 1e-12);
        }
        EXPECT_DOUBLE_EQ(results[0], results[1]);
    }
}

TEST(StoDosQuality, AutomaticWindowIncludesGaussianTailsAndPreservesPositiveSpectrum)
{
    const ModuleIO::DosWindow automatic = ModuleIO::dos_energy_window(5, 9, false, false, 0, 0, 0.2, 0.1);
    EXPECT_NEAR(automatic.emin, 4.3, 1e-14);
    EXPECT_NEAR(automatic.emax, 9.7, 1e-14);
    const ModuleIO::DosWindow one_fixed = ModuleIO::dos_energy_window(5, 9, true, false, 6, 0, 0.2, 0.1);
    EXPECT_DOUBLE_EQ(one_fixed.emin, 6);
    EXPECT_DOUBLE_EQ(one_fixed.emax, 9);
}

TEST(StoDosQuality, RejectsUnsupportedMethod2DimensionsBeforeAllocation)
{
    EXPECT_TRUE(ModuleIO::dos_method2_dimensions_supported(1200, 300, 16));
    EXPECT_TRUE(ModuleIO::dos_method2_dimensions_supported(46340, 1, 1));
    EXPECT_FALSE(ModuleIO::dos_method2_dimensions_supported(46341, 1, 1));
    EXPECT_FALSE(ModuleIO::dos_method2_dimensions_supported(100000, 1, 1));
    EXPECT_FALSE(ModuleIO::dos_method2_dimensions_supported(1200, 100000, 100000));
    EXPECT_FALSE(ModuleIO::dos_method2_dimensions_supported(1200, 100000, 100));
    EXPECT_TRUE(ModuleIO::dos_method2_dimensions_supported(1200, 100000, 1));
    EXPECT_TRUE(ModuleIO::dos_method2_dimensions_supported(1200, 100, 0));
}

TEST(StoDosQuality, ReportsCoarseGridAndVisibleNegativeValues)
{
    EXPECT_FALSE(ModuleIO::dos_grid_too_coarse(0.001, 1.0));
    EXPECT_FALSE(ModuleIO::dos_grid_too_coarse(1.0, 1.0));
    EXPECT_TRUE(ModuleIO::dos_grid_too_coarse(4.0, 1.0));
    EXPECT_FALSE(ModuleIO::dos_has_visible_negative_values(-1e-12));
    EXPECT_TRUE(ModuleIO::dos_has_visible_negative_values(-0.01));
}
