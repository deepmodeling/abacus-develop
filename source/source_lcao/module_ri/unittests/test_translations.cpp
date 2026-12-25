#include "source_lcao/module_ri/ri_rs/translations.h"
#include <gtest/gtest.h>

namespace
{
struct CubicCell
{
    struct Atom
    {
        int nw = 1;
    };
    double lat0 = 15.1;
    ModuleBase::Matrix3 latvec;
    int nat = 8;
    int iat2it[8] = {};
    Atom atoms[1];

    int get_index_abfs_size(int) const { return 1; }
};

TEST(Translations, RigidShiftPreservesFamiliesAndDistinguishesDefects)
{
    CubicCell cell;
    cell.latvec.Identity();
    rirs::Geometry geometry(cell, cell);
    for (int i = 0; i < 8; ++i)
    {
        const rirs::Point ideal(i % 2, i / 2 % 2, i / 4);
        const rirs::Point center = ideal * 7.55;
        geometry.centers.push_back(center);
        geometry.images.push_back({i, {0, 0, 0}});
    }
    rirs::TranslationGrid original;
    ASSERT_TRUE(rirs::translation_sites(geometry, original, false));
    const rirs::Point shift(.09, .05, .12);
    for (rirs::Point& c : geometry.centers) c += shift;
    rirs::TranslationGrid fallback;
    EXPECT_FALSE(rirs::translation_sites(geometry, fallback, false));
    rirs::TranslationGrid moved;
    ASSERT_TRUE(rirs::translation_sites(geometry, moved, true));
    EXPECT_EQ(moved.family, original.family);
    EXPECT_EQ(moved.cell, original.cell);
    ASSERT_EQ(moved.sublattices.size(), 1u);
    for (int i = 0; i < 3; ++i)
        EXPECT_DOUBLE_EQ(moved.sublattices.front().origin[i], shift[i]);
    geometry.centers[4].z += .01;
    rirs::TranslationGrid distorted;
    ASSERT_TRUE(rirs::translation_sites(geometry, distorted, true));
    EXPECT_EQ(distorted.family[4], -1);
    ASSERT_EQ(distorted.ao.defects.size(), 1u);
    EXPECT_EQ(distorted.ao.defects[0], 4);
}

TEST(Translations, NegativeAnchorAndPeriodicImagesKeepOriginalSampleIndices)
{
    CubicCell cell;
    cell.latvec.Identity();
    rirs::Geometry geometry(cell, cell);
    for (int i = 0; i < 8; ++i)
    {
        const rirs::Point center(7.55*(i%2)-.09, 7.55*(i/2%2)+15.1, 7.55*(i/4)-15.1);
        geometry.centers.push_back(center);
        geometry.images.push_back({i, {0, 0, 0}});
    }
    rirs::TranslationGrid grid;
    ASSERT_TRUE(rirs::translation_sites(geometry, grid, true));
    for (int i = 0; i < 8; ++i) EXPECT_EQ(grid.cell[i], i^1);
    EXPECT_NEAR(grid.sublattices.front().origin[0], 7.55-.09, 1e-14);
    grid.offsets.emplace_back(12, .1);
    rirs::translation_site(grid, 0, {0., .5, 3., -.3});
    const rirs::Row expected{.5, 0., 0., -.3};
    EXPECT_EQ(grid.sublattices.front().sites[1].weights, expected);
    EXPECT_THROW(rirs::translation_site(grid, 0, {4., .1}), std::invalid_argument);
    EXPECT_THROW(rirs::translation_site(grid, 0, {0.}), std::invalid_argument);
}
}

TEST(TranslationData, ReusesDescriptorsButKeepsBothImageGradients)
{
    rirs::TranslationGrid grid;
    grid.sublattices.resize(2);
    grid.ao.images = {std::vector<double>(21), std::vector<double>(14)};
    grid.aux.images = {std::vector<double>(7), std::vector<double>(35)};
    grid.aux.defect_images.resize(56);
    const rirs::ImageWorkspace peak(grid, true);
    EXPECT_EQ(peak.descriptors, 56u);
    EXPECT_EQ(peak.gradients, 21u);
    const rirs::ImageWorkspace no_strain(grid, false);
    EXPECT_EQ(no_strain.gradients, 0u);
}
