#include "source_lcao/module_ri/streaming/translations.h"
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
}
