#include "source_hamilt/module_gint/big_grid.h"
#include <gtest/gtest.h>

namespace
{
ModuleGint::BigGrid make_x_grid(double length, int nblocks, int npoints)
{
    const ModuleGint::Vec3d a(length, 0., 0.);
    const ModuleGint::Vec3d b(0., 6., 0.);
    const ModuleGint::Vec3d c(0., 0., 7.);
    std::shared_ptr<ModuleGint::UnitCellInfo> cell =
        std::make_shared<ModuleGint::UnitCellInfo>(a, b, c, nblocks, 1, 1, npoints, 1, 1);
    std::shared_ptr<ModuleGint::LocalCellInfo> local =
        std::make_shared<ModuleGint::LocalCellInfo>(0, 0, 0, nblocks, 1, 1, cell);
    return ModuleGint::BigGrid(1, local);
}

TEST(BigGrid, IndependentCellMeshes)
{
    const ModuleGint::BigGrid first = make_x_grid(8., 2, 4);
    std::vector<ModuleGint::Vec3d> coords;
    first.set_mgrids_coord(coords);
    ASSERT_EQ(coords.size(), 2u);
    EXPECT_DOUBLE_EQ(coords[0].x, 4.);

    {
        const ModuleGint::BigGrid second = make_x_grid(36., 3, 9);
        second.set_mgrids_coord(coords);
        ASSERT_EQ(coords.size(), 3u);
        EXPECT_DOUBLE_EQ(coords[0].x, 12.);
        EXPECT_DOUBLE_EQ(coords[2].x, 20.);

        std::vector<int> indices;
        first.set_mgrids_local_idx(indices);
        EXPECT_EQ(indices, (std::vector<int>{2, 3}));
    }

    first.set_mgrids_coord(coords);
    ASSERT_EQ(coords.size(), 2u);
    EXPECT_DOUBLE_EQ(coords[1].x, 6.);
}
} // namespace
