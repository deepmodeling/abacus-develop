#include "source_lcao/module_ri/streaming/translation_data.h"
#include <gtest/gtest.h>

TEST(TranslationData, BudgetIncludesTailAndRejectsOverflow)
{
    EXPECT_EQ(rirs::sampling_capacity(130, 3, 2, 100), 63);
    EXPECT_EQ(rirs::sampling_capacity(133, 3, 2, 100), 64);
    EXPECT_EQ(rirs::sampling_capacity(133, 3, 2, 17), 17);
    EXPECT_EQ(rirs::sampling_capacity(5, 3, 2, 17), 1);
    EXPECT_THROW(rirs::sampling_capacity(4, 3, 2, 17), std::bad_alloc);
    EXPECT_THROW(rirs::sampling_capacity(2, 3, 2, 17), std::bad_alloc);
    EXPECT_THROW(rirs::sampling_capacity(4, 3, 1, 0), std::invalid_argument);
    EXPECT_THROW(rirs::sampling_sum({std::numeric_limits<size_t>::max(), 1}), std::overflow_error);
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
