#include "source_lcao/module_ri/streaming/translation_data.h"
#include <gtest/gtest.h>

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
