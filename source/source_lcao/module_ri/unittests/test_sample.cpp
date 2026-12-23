#include "source_lcao/module_ri/streaming/sample.h"
#include <gtest/gtest.h>

TEST(Sample, SelfImageHasStrainButNoNetForce)
{
    const rirs::Point separation(2., 3., 0.);
    const rirs::Point grad(1., -2., 4.);
    rirs::Row response(12);
    rirs::add_image_force(response, 1, 0, 0, separation, grad);
    for (int i = 0; i < 3; ++i)
    {
        EXPECT_EQ(response[i], 0.);
        for (int j = 0; j < 3; ++j)
            EXPECT_EQ(response[3 + 3*i + j], grad[i] * separation[j]);
    }
}
