#include "../librpa_2d_coulomb_head.h"

#include "source_base/constants.h"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

namespace
{
TEST(Librpa2dCoulombHead, CoefficientIsEightPiSquaredTimesTheMonopoleNormOverTheArea)
{
    // One atom with p = 1 and two atoms with p = 2 give sum_I p_I^2 = 9.
    const double area = 2.0;
    const std::vector<std::vector<double>> moments{{1.0}, {2.0}};
    const std::vector<int> atoms_per_type{1, 2};
    const RpaLriDetail::Strict2dCoulombHeadNormalization normalization
        = RpaLriDetail::strict_2d_coulomb_head_normalization(area, moments, atoms_per_type);

    EXPECT_DOUBLE_EQ(normalization.area_parallel_bohr2, area);
    EXPECT_DOUBLE_EQ(normalization.multipole_norm_squared, 9.0);
    EXPECT_DOUBLE_EQ(normalization.raw_head_coefficient, 8.0 * ModuleBase::PI * ModuleBase::PI * 9.0 / area);
    EXPECT_DOUBLE_EQ(normalization.sheet_to_raw_scale,
                     std::sqrt(normalization.raw_head_coefficient / (2.0 * ModuleBase::PI)));
}

TEST(Librpa2dCoulombHead, SameMomentsOnEveryAtomScaleWithTheAtomCount)
{
    const std::vector<std::vector<double>> moments{{3.0}};
    const RpaLriDetail::Strict2dCoulombHeadNormalization one
        = RpaLriDetail::strict_2d_coulomb_head_normalization(5.0, moments, {1});
    const RpaLriDetail::Strict2dCoulombHeadNormalization four
        = RpaLriDetail::strict_2d_coulomb_head_normalization(20.0, moments, {4});

    // Four times the atoms and four times the area leave the coefficient unchanged.
    EXPECT_DOUBLE_EQ(four.raw_head_coefficient, one.raw_head_coefficient);
    EXPECT_DOUBLE_EQ(four.sheet_to_raw_scale, one.sheet_to_raw_scale);
}

TEST(Librpa2dCoulombHead, InvalidInputsAreRejected)
{
    for (const double area : {0.0, -1.0, std::numeric_limits<double>::infinity()})
    {
        EXPECT_THROW(RpaLriDetail::strict_2d_coulomb_head_normalization(area, {{1.0}}, {1}),
                     std::invalid_argument);
    }
    EXPECT_THROW(RpaLriDetail::strict_2d_coulomb_head_normalization(2.0, {{1.0}}, {1, 1}),
                 std::invalid_argument);
    EXPECT_THROW(RpaLriDetail::strict_2d_coulomb_head_normalization(2.0, {{1.0}}, {-1}),
                 std::invalid_argument);
    EXPECT_THROW(RpaLriDetail::strict_2d_coulomb_head_normalization(2.0, {{0.0}}, {1}),
                 std::invalid_argument);
    EXPECT_THROW(RpaLriDetail::strict_2d_coulomb_head_normalization(
                     2.0, {{std::numeric_limits<double>::quiet_NaN()}}, {1}),
                 std::invalid_argument);
}

TEST(Librpa2dCoulombHead, FileUsesTheKeyValueSyntaxOfLibrpa)
{
    const RpaLriDetail::Strict2dCoulombHeadNormalization normalization
        = RpaLriDetail::strict_2d_coulomb_head_normalization(2.0, {{1.0}, {2.0}}, {1, 2});
    const std::string text = RpaLriDetail::format_strict_2d_coulomb_head_sidecar(normalization);

    EXPECT_NE(text.find("version = 1\n"), std::string::npos);
    EXPECT_NE(text.find("area_parallel_bohr2 = 2\n"), std::string::npos);
    EXPECT_NE(text.find("multipole_norm_squared = 9\n"), std::string::npos);
    EXPECT_NE(text.find("strict_2d_coulomb_head_coefficient = "), std::string::npos);
    EXPECT_NE(text.find("strict_2d_sheet_to_raw_scale = "), std::string::npos);
}
} // namespace
