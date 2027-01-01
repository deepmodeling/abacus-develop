#include "source_io/module_dos/dos_energy_grid.h"

#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>

TEST(DosEnergyGrid, PreservesExistingNodeCountsAndSinglePoint)
{
    EXPECT_EQ(ModuleIO::make_dos_energy_grid(-6.0, 18.0, 0.005).npoints, 4801);
    EXPECT_EQ(ModuleIO::make_dos_energy_grid(-5.0625, 7.5625, 0.005).npoints, 2526);
    EXPECT_EQ(ModuleIO::make_dos_energy_grid(2.0, 2.0, 0.1).npoints, 1);
    EXPECT_EQ(ModuleIO::make_dos_energy_grid(0.0, 0.99, 0.25).npoints, 4);
    const ModuleIO::DosEnergyGrid grid = ModuleIO::make_dos_energy_grid(-10.0, 15.0, 0.5);
    EXPECT_DOUBLE_EQ(grid.emin, -10.0);
    EXPECT_DOUBLE_EQ(grid.emax, 15.0);
    EXPECT_DOUBLE_EQ(grid.step, 0.5);
    EXPECT_EQ(grid.npoints, 51);
}

TEST(DosEnergyGrid, RejectsNonfiniteAndReversedBoundsOrInvalidStep)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (double bad : {nan, inf, -inf})
    {
        EXPECT_THROW(ModuleIO::make_dos_energy_grid(bad, 1.0, 0.1), std::invalid_argument);
        EXPECT_THROW(ModuleIO::make_dos_energy_grid(0.0, bad, 0.1), std::invalid_argument);
        EXPECT_THROW(ModuleIO::make_dos_energy_grid(0.0, 1.0, bad), std::invalid_argument);
    }
    EXPECT_THROW(ModuleIO::make_dos_energy_grid(1.0, 0.0, 0.1), std::invalid_argument);
    EXPECT_THROW(ModuleIO::make_dos_energy_grid(0.0, 1.0, 0.0), std::invalid_argument);
    EXPECT_THROW(ModuleIO::make_dos_energy_grid(0.0, 1.0, -0.1), std::invalid_argument);
}

TEST(DosEnergyGrid, ChecksQuotientAndFinalNodeBeforeIntegerConversion)
{
    const double limit = std::numeric_limits<int>::max();
    EXPECT_EQ(ModuleIO::make_dos_energy_grid(0.0, limit - 1.0, 1.0).npoints,
              std::numeric_limits<int>::max());
    const double below = std::nextafter(limit, 0.0);
    EXPECT_EQ(ModuleIO::make_dos_energy_grid(0.0, below, 1.0).npoints,
              std::numeric_limits<int>::max());
    EXPECT_THROW(ModuleIO::make_dos_energy_grid(0.0, limit, 1.0), std::overflow_error);
    EXPECT_THROW(ModuleIO::make_dos_energy_grid(0.0, 1.0, 1.0e-300), std::overflow_error);
    const double largest = std::numeric_limits<double>::max();
    EXPECT_THROW(ModuleIO::make_dos_energy_grid(-largest, largest, 1.0), std::overflow_error);
    EXPECT_THROW(ModuleIO::make_dos_energy_grid(largest, largest, largest), std::overflow_error);
    EXPECT_THROW(ModuleIO::make_dos_energy_grid(1.0e100, 1.0e100, 1.0), std::overflow_error);
}

TEST(DosEnergyGrid, ChecksArrayAndReductionProductsWithoutMultiplyingFirst)
{
    const std::size_t limit = std::numeric_limits<int>::max();
    EXPECT_EQ(ModuleIO::checked_dos_count(26, 51), 1326);
    EXPECT_EQ(ModuleIO::checked_dos_count(1, limit), std::numeric_limits<int>::max());
    EXPECT_EQ(ModuleIO::checked_dos_count(2, limit / 2), std::numeric_limits<int>::max() - 1);
    EXPECT_THROW(ModuleIO::checked_dos_count(2, limit), std::overflow_error);
    EXPECT_THROW(ModuleIO::checked_dos_count(limit, limit), std::overflow_error);
    const std::size_t huge = std::numeric_limits<std::size_t>::max();
    EXPECT_THROW(ModuleIO::checked_dos_count(huge, huge), std::overflow_error);
    EXPECT_THROW(ModuleIO::checked_dos_count(0, 51), std::invalid_argument);
    EXPECT_THROW(ModuleIO::checked_dos_count(26, 0), std::invalid_argument);
}
