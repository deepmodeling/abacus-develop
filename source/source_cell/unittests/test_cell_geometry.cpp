#include "source_cell/cell_geometry.h"
#include "source_base/matrix3.h"

#include <gtest/gtest.h>

#include <cmath>

using unitcell::CenterStatus;

namespace
{
class CellGeometryTest : public testing::Test
{
  protected:
    void SetUp() override
    {
        const ModuleBase::Matrix3 lattice(1.0, 0.0, 0.0,
                                         0.0, 1.0, 0.0,
                                         0.0, 0.0, 1.0);
        ASSERT_TRUE(unitcell::make_orthogonal_cell(lattice, 10.0, 1.0e-10, cell));
    }

    unitcell::OrthogonalCell cell;
    int failed_axis = -1;
};

void expect_vector(const ModuleBase::Vector3<double>& actual,
                   const ModuleBase::Vector3<double>& expected)
{
    EXPECT_NEAR(actual.x, expected.x, 1.0e-13);
    EXPECT_NEAR(actual.y, expected.y, 1.0e-13);
    EXPECT_NEAR(actual.z, expected.z, 1.0e-13);
}
} // namespace

TEST_F(CellGeometryTest, BuildsRotatedRectangularCellWrapsImagesAndRejectsSkew)
{
    const ModuleBase::Matrix3 lattice(0.0, 1.0, 0.0,
                                     -2.0, 0.0, 0.0,
                                     0.0, 0.0, 3.0);
    ASSERT_TRUE(unitcell::make_orthogonal_cell(lattice, 10.0, 1.0e-10, cell));
    EXPECT_DOUBLE_EQ(cell.lengths[0], 10.0);
    EXPECT_DOUBLE_EQ(cell.lengths[1], 20.0);
    EXPECT_DOUBLE_EQ(cell.lengths[2], 30.0);
    const ModuleBase::Vector3<double> expected_origin(-10.0, 5.0, 15.0);
    expect_vector(cell.origin, expected_origin);

    const ModuleBase::Vector3<double> displacement(11.0, 6.0, 16.0);
    const ModuleBase::Vector3<double> position = cell.origin + displacement;
    const ModuleBase::Vector3<double> actual = unitcell::relative_position(position, cell);
    const ModuleBase::Vector3<double> expected(-9.0, -4.0, -14.0);
    expect_vector(actual, expected);

    // Several images away from the origin of a 10-Bohr cube, on the half-open interval.
    const ModuleBase::Matrix3 cube(1.0, 0.0, 0.0,
                                  0.0, 1.0, 0.0,
                                  0.0, 0.0, 1.0);
    ASSERT_TRUE(unitcell::make_orthogonal_cell(cube, 10.0, 1.0e-10, cell));
    cell.origin = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> far_position(25.0, -25.0, 31.0);
    const ModuleBase::Vector3<double> far_actual = unitcell::relative_position(far_position, cell);
    const ModuleBase::Vector3<double> wrapped(-5.0, -5.0, 1.0);
    expect_vector(far_actual, wrapped);

    const ModuleBase::Matrix3 skew(1.0, 0.0, 0.0,
                                  0.1, 1.0, 0.0,
                                  0.0, 0.0, 1.0);
    EXPECT_FALSE(unitcell::make_orthogonal_cell(skew, 10.0, 1.0e-10, cell));
}

TEST_F(CellGeometryTest, WeightedCenterUnwrapsAcrossTheBoundaryAndFollowsTranslations)
{
    const std::vector<ModuleBase::Vector3<double>> boundary_positions = {
        ModuleBase::Vector3<double>(9.8, 9.7, 9.6),
        ModuleBase::Vector3<double>(0.2, 0.3, 0.4)};
    const std::vector<double> boundary_weights = {1.0, 3.0};
    unitcell::OrthogonalCell boundary = cell;
    ASSERT_EQ(CenterStatus::success, unitcell::set_mol_center(boundary_positions, boundary_weights, boundary, failed_axis));
    const ModuleBase::Vector3<double> expected_center(0.1, 0.15, 0.2);
    expect_vector(boundary.origin, expected_center);

    const std::vector<ModuleBase::Vector3<double>> original = {
        ModuleBase::Vector3<double>(9.8, 9.6, 0.1),
        ModuleBase::Vector3<double>(0.3, 0.4, 9.7)};
    const std::vector<double> weights = {2.0, 1.0};
    unitcell::OrthogonalCell first = cell;
    ASSERT_EQ(CenterStatus::success, unitcell::set_mol_center(original, weights, first, failed_axis));

    std::vector<ModuleBase::Vector3<double>> translated = original;
    for (ModuleBase::Vector3<double>& position : translated)
    {
        const double translated_x = position.x + 1.4;
        const double translated_y = position.y + 1.4;
        const double translated_z = position.z + 1.4;
        position.x = std::fmod(translated_x, 10.0);
        position.y = std::fmod(translated_y, 10.0);
        position.z = std::fmod(translated_z, 10.0);
    }
    unitcell::OrthogonalCell second = cell;
    ASSERT_EQ(CenterStatus::success, unitcell::set_mol_center(translated, weights, second, failed_axis));
    for (std::size_t index = 0; index < original.size(); ++index)
    {
        const ModuleBase::Vector3<double> expected = unitcell::relative_position(original[index], first);
        const ModuleBase::Vector3<double> actual = unitcell::relative_position(translated[index], second);
        expect_vector(actual, expected);
    }
}

TEST_F(CellGeometryTest, MoleculeCenterFollowsPermutationsForWideProjections)
{
    const std::vector<ModuleBase::Vector3<double>> positions = {{0.0, 8.0, 2.0}, {3.0, 1.0, 5.0}, {6.0, 4.0, 8.0}};
    const std::vector<double> weights = {1.0, 2.0, 1.0};
    const std::vector<ModuleBase::Vector3<double>> permuted = {positions[1], positions[2], positions[0]};
    const std::vector<double> permuted_weights = {weights[1], weights[2], weights[0]};
    const ModuleBase::Vector3<double> expected_center(3.0, 1.0, 5.0);

    unitcell::OrthogonalCell first = cell;
    ASSERT_EQ(CenterStatus::success, unitcell::set_mol_center(positions, weights, first, failed_axis));
    expect_vector(first.origin, expected_center);
    unitcell::OrthogonalCell second = cell;
    ASSERT_EQ(CenterStatus::success, unitcell::set_mol_center(permuted, permuted_weights, second, failed_axis));
    expect_vector(second.origin, expected_center);

    const ModuleBase::Vector3<double> relative = unitcell::relative_position(positions[0], first);
    const ModuleBase::Vector3<double> expected_relative(-3.0, -3.0, -3.0);
    expect_vector(relative, expected_relative);
}

TEST_F(CellGeometryTest, RejectsAFoldPlaneOnOrInsideTheMolecule)
{
    const std::vector<ModuleBase::Vector3<double>> positions = {{1.0, 2.0, 0.0}, {1.0, 2.0, 3.0}, {1.0, 2.0, 6.0}};
    const std::vector<double> boundary_weights = {7.0, 1.0, 1.0};
    const std::vector<double> inside_weights = {8.0, 1.0, 1.0};
    EXPECT_EQ(CenterStatus::invalid_fold, unitcell::set_mol_center(positions, boundary_weights, cell, failed_axis));
    EXPECT_EQ(CenterStatus::invalid_fold, unitcell::set_mol_center(positions, inside_weights, cell, failed_axis));
}

TEST(SlabGeometry, SupportsSkewPlanesRotatedNormalsAndEveryAxisAndRejectsTilt)
{
    const ModuleBase::Matrix3 lattice(0.0, 2.0, 0.0,
                                     0.0, 1.0, 3.0,
                                     8.0, 0.0, 0.0);
    unitcell::SlabCell cell;
    ASSERT_TRUE(unitcell::make_slab_cell(lattice, 1.0, 2, 1.0e-6, cell));
    EXPECT_DOUBLE_EQ(cell.length, 8.0);
    EXPECT_DOUBLE_EQ(cell.area, 6.0);
    EXPECT_DOUBLE_EQ(cell.normal.x, 1.0);
    const ModuleBase::Vector3<double> point(8.1, 100.0, -200.0);
    EXPECT_NEAR(unitcell::relative_coordinate(point, cell), -3.9, 1.0e-14);
    const std::vector<ModuleBase::Vector3<double>> positions = {
        ModuleBase::Vector3<double>(7.8, 0.0, 0.0),
        ModuleBase::Vector3<double>(0.2, 40.0, 50.0)};
    const std::vector<double> weights = {1.0, 3.0};
    ASSERT_EQ(CenterStatus::success, unitcell::set_slab_center(positions, weights, cell));
    EXPECT_NEAR(cell.origin, 0.1, 1.0e-14);

    const ModuleBase::Matrix3 rectangular(2.0, 0.0, 0.0,
                                     0.0, 3.0, 0.0,
                                     0.0, 0.0, 8.0);
    const double lengths[3] = {2.0, 3.0, 8.0};
    for (int axis = 0; axis < 3; ++axis)
    {
        ASSERT_TRUE(unitcell::make_slab_cell(rectangular, 1.0, axis, 1.0e-6, cell));
        EXPECT_DOUBLE_EQ(cell.length, lengths[axis]);
        const double expected_area = 48.0 / lengths[axis];
        EXPECT_DOUBLE_EQ(cell.area, expected_area);
    }
    const ModuleBase::Matrix3 tilted(2.0, 0.0, 0.0,
                                    0.0, 3.0, 0.0,
                                    0.1, 0.0, 8.0);
    EXPECT_FALSE(unitcell::make_slab_cell(tilted, 1.0, 2, 1.0e-6, cell));
}

TEST(SlabGeometry, SlabCenterFollowsPermutationsAndPeriodicTranslations)
{
    const std::vector<ModuleBase::Vector3<double>> positions = {
        {0.0, 0.0, 0.0}, {0.0, 0.0, 1.1072}, {0.0, 0.0, 5.5}, {0.0, 0.0, 6.6072}};
    const std::vector<double> masses = {7.9997, 1.008, 7.9997, 1.008};
    const std::vector<ModuleBase::Vector3<double>> permuted = {
        positions[1], positions[3], positions[0], positions[2]};
    const std::vector<double> permuted_masses = {masses[1], masses[3], masses[0], masses[2]};
    // Mass-weighted mean of the four listed coordinates in their unwrapped image.
    const double expected_center = 2.873900396327586;

    for (const double length : {12.0, 13.2144, 16.0})
    {
        unitcell::SlabCell cell;
        cell.length = length;
        cell.normal = ModuleBase::Vector3<double>(0.0, 0.0, 1.0);
        ASSERT_EQ(CenterStatus::success, unitcell::set_slab_center(positions, masses, cell));
        EXPECT_NEAR(cell.origin, expected_center, 1.0e-12);
        ASSERT_EQ(CenterStatus::success, unitcell::set_slab_center(permuted, permuted_masses, cell));
        EXPECT_NEAR(cell.origin, expected_center, 1.0e-12);

        std::vector<ModuleBase::Vector3<double>> translated = permuted;
        const double shift = length - 2.0;
        for (ModuleBase::Vector3<double>& position : translated)
        {
            const double shifted = position.z + shift;
            position.z = std::fmod(shifted, length);
        }
        ASSERT_EQ(CenterStatus::success, unitcell::set_slab_center(translated, permuted_masses, cell));
        const double shifted_center = expected_center - 2.0;
        EXPECT_NEAR(cell.origin, shifted_center, 1.0e-12);
    }
}

TEST_F(CellGeometryTest, AmbiguousMoleculeGapReportsAxisAndPreservesOrigin)
{
    const std::vector<ModuleBase::Vector3<double>> positions = {{1.0, 2.0, 0.0}, {1.0, 2.0, 5.0}};
    const std::vector<double> masses = {1.0, 3.0};
    const ModuleBase::Vector3<double> original_origin = cell.origin;
    EXPECT_EQ(CenterStatus::ambiguous_gap, unitcell::set_mol_center(positions, masses, cell, failed_axis));
    EXPECT_EQ(failed_axis, 2);
    expect_vector(cell.origin, original_origin);
}

TEST(SlabGeometry, RejectsTiedLargestGapsAfterTranslationAndPermutation)
{
    unitcell::SlabCell cell;
    cell.length = 8.0;
    cell.normal = ModuleBase::Vector3<double>(0.0, 0.0, 1.0);
    const std::vector<double> masses = {1.0, 3.0};
    const std::vector<ModuleBase::Vector3<double>> positions = {{0.0, 0.0, 0.0}, {0.0, 0.0, 4.0}};
    const std::vector<ModuleBase::Vector3<double>> translated = {{0.0, 0.0, 5.0}, {0.0, 0.0, 1.0}};
    const std::vector<ModuleBase::Vector3<double>> permuted = {translated[1], translated[0]};
    const std::vector<double> permuted_masses = {masses[1], masses[0]};

    EXPECT_EQ(CenterStatus::ambiguous_gap, unitcell::set_slab_center(positions, masses, cell));
    EXPECT_EQ(CenterStatus::ambiguous_gap, unitcell::set_slab_center(translated, masses, cell));
    EXPECT_EQ(CenterStatus::ambiguous_gap, unitcell::set_slab_center(permuted, permuted_masses, cell));
}

TEST(SlabGeometry, HandlesRoundoffNearTiedGaps)
{
    unitcell::SlabCell cell;
    cell.length = 8.0;
    cell.normal = ModuleBase::Vector3<double>(0.0, 0.0, 1.0);
    const std::vector<double> masses = {1.0, 3.0};
    // The first gap difference is at the scale of roundoff. The second is resolved.
    const std::vector<ModuleBase::Vector3<double>> near_tie = {{0.0, 0.0, 0.0}, {0.0, 0.0, 4.0 - 1e-15}};
    const std::vector<ModuleBase::Vector3<double>> unique = {{0.0, 0.0, 0.0}, {0.0, 0.0, 4.0 - 1e-10}};
    const std::vector<ModuleBase::Vector3<double>> translated = {{0.0, 0.0, 1.0 - 1e-10}, {0.0, 0.0, 5.0}};
    const std::vector<double> permuted_masses = {masses[1], masses[0]};

    EXPECT_EQ(CenterStatus::ambiguous_gap, unitcell::set_slab_center(near_tie, masses, cell));
    ASSERT_EQ(CenterStatus::success, unitcell::set_slab_center(unique, masses, cell));
    const double relative = unitcell::relative_coordinate(unique[0], cell);
    ASSERT_EQ(CenterStatus::success, unitcell::set_slab_center(translated, permuted_masses, cell));
    EXPECT_NEAR(unitcell::relative_coordinate(translated[1], cell), relative, 1e-13);
}

TEST(SlabGeometry, CoincidentProjectionsLeaveAUniqueFullPeriodGap)
{
    unitcell::SlabCell cell;
    cell.length = 8.0;
    cell.normal = ModuleBase::Vector3<double>(0.0, 0.0, 1.0);
    const std::vector<ModuleBase::Vector3<double>> single = {{0.0, 0.0, 3.0}};
    const std::vector<double> single_mass = {1.0};
    ASSERT_EQ(CenterStatus::success, unitcell::set_slab_center(single, single_mass, cell));
    EXPECT_DOUBLE_EQ(cell.origin, 3.0);

    const std::vector<ModuleBase::Vector3<double>> coincident = {single[0], {2.0, 1.0, 11.0}};
    const std::vector<double> masses = {1.0, 3.0};
    ASSERT_EQ(CenterStatus::success, unitcell::set_slab_center(coincident, masses, cell));
    EXPECT_DOUBLE_EQ(cell.origin, 3.0);
}

TEST(SlabGeometry, RejectsFoldPlaneOnOrInsideIonicSpan)
{
    unitcell::SlabCell cell;
    cell.length = 10.0;
    cell.normal = ModuleBase::Vector3<double>(0.0, 0.0, 1.0);
    const std::vector<ModuleBase::Vector3<double>> positions = {
        {0.0, 0.0, 0.0}, {0.0, 0.0, 3.0}, {0.0, 0.0, 6.0}};
    const std::vector<double> boundary_masses = {7.0, 1.0, 1.0};
    const std::vector<double> inside_masses = {8.0, 1.0, 1.0};
    EXPECT_EQ(CenterStatus::invalid_fold, unitcell::set_slab_center(positions, boundary_masses, cell));
    EXPECT_EQ(CenterStatus::invalid_fold, unitcell::set_slab_center(positions, inside_masses, cell));
}
