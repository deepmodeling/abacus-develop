#include "gint_test_cell.h"
#include "source_hamilt/module_gint/batch_biggrid.h"

namespace
{
using BatchBigGridTest = gint_test::GridTest;

TEST_F(BatchBigGridTest, CountsAndWorkspaceLimitsAreLocalToEachGrid)
{
    const std::unique_ptr<ModuleGint::GintInfo> fine = make_grid(8, false);
    const std::vector<std::shared_ptr<ModuleGint::BigGrid>> &slabs = fine->get_biggrids();
    ASSERT_EQ(slabs.size(), 8u);
    ModuleGint::BatchBigGrid empty({slabs[0]});
    EXPECT_TRUE(empty.empty());
    EXPECT_EQ(empty.get_phi_len(), 0);
    EXPECT_EQ(empty.get_atom_pairs_num(), 0);

    // These x slabs contain zero, one and two atoms. Each has 8 x 8 mesh points.
    ModuleGint::BatchBigGrid mixed({slabs[0], slabs[1], slabs[4]});
    EXPECT_FALSE(mixed.empty());
    EXPECT_EQ(mixed.get_batch_size(), 3);
    EXPECT_EQ(mixed.get_atoms_num(), 3);
    EXPECT_EQ(mixed.get_max_atoms_per_bgrid(), 2);
    EXPECT_EQ(mixed.get_phi_len(), 3 * 64);
    EXPECT_EQ(mixed.get_atom_pairs_num(), 5);

    ModuleGint::GridBatchDimensions fine_dims;
    fine_dims.mgrids_per_bgrid = slabs[0]->get_mgrids_num();
    fine_dims.include_batch(mixed);
    {
        const std::unique_ptr<ModuleGint::GintInfo> coarse = make_grid(4, false);
        const std::shared_ptr<ModuleGint::BigGrid> &middle = coarse->get_biggrids()[2];
        ModuleGint::BatchBigGrid small({middle});
        ModuleGint::GridBatchDimensions coarse_dims;
        coarse_dims.mgrids_per_bgrid = middle->get_mgrids_num();
        coarse_dims.include_batch(small);
        EXPECT_EQ(coarse_dims.max_bgrids, 1);
        EXPECT_EQ(coarse_dims.max_mgrids, 16);
        EXPECT_EQ(coarse_dims.max_atoms, 2);
        EXPECT_EQ(coarse_dims.max_phi_len, 32);
        EXPECT_EQ(coarse_dims.max_atom_pairs, 4);
    }

    // A shorter but denser batch sets the orbital and atom-pair limits.
    ModuleGint::BatchBigGrid dense({slabs[3], slabs[4]});
    fine_dims.include_batch(dense);
    fine_dims.include_batch(empty);
    EXPECT_EQ(fine_dims.max_bgrids, 3);
    EXPECT_EQ(fine_dims.max_mgrids, 3 * 64);
    EXPECT_EQ(fine_dims.max_atoms, 4);
    EXPECT_EQ(fine_dims.max_phi_len, 4 * 64);
    EXPECT_EQ(fine_dims.max_atom_pairs, 8);
}

#ifdef __CUDA
TEST_F(BatchBigGridTest, GpuContextsRetainTheirOwnWorkspaceDimensions)
{
    if (!gint_test::gpu_available())
    {
        GTEST_SKIP() << "A CUDA device is required on each rank";
    }
    const std::unique_ptr<ModuleGint::GintInfo> fine = make_grid(8, true);
    const ModuleGint::GridBatchDimensions &fine_dims = fine->get_batch_dimensions();
    {
        const std::unique_ptr<ModuleGint::GintInfo> coarse = make_grid(4, true);
        const ModuleGint::GridBatchDimensions &coarse_dims = coarse->get_batch_dimensions();
        EXPECT_EQ(coarse_dims.mgrids_per_bgrid, 16);
        EXPECT_EQ(coarse_dims.max_phi_len, 32);
        EXPECT_EQ(fine_dims.mgrids_per_bgrid, 64);
        EXPECT_EQ(fine_dims.max_phi_len, 128);
    }
    EXPECT_EQ(fine_dims.max_mgrids, 64);
    EXPECT_EQ(fine_dims.max_atoms, 2);
    EXPECT_EQ(fine_dims.max_atom_pairs, 4);
}
#endif
} // namespace
