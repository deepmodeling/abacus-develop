#include "source_lcao/module_ri/streaming/support.h"
#include <gtest/gtest.h>

TEST(ReferenceGrid, FollowsOnlyItsOwnerAcrossThePeriodicBoundary)
{
    rirs::ReferenceGrid grid;
    grid.first={0,2,3};
    grid.offsets={{.1,.4,.7},{-.2,.4,-.1},{.3,-.8,.5}};
    const rirs::Points before={{9.99,1.,2.},{1.,5.,0.}};
    const rirs::Points after={{.01,1.,2.},{1.,5.,0.}};
    const rirs::Points left=grid.translated(before);
    const rirs::Points right=grid.translated(after);
    for (int i=0;i<2;++i)
    {
        EXPECT_NEAR(right[i].x+10.-left[i].x,.02,1.e-14);
        EXPECT_EQ(left[i].y,right[i].y);
        EXPECT_EQ(left[i].z,right[i].z);
    }
    EXPECT_EQ(left[2].x,right[2].x);
    EXPECT_EQ(left[2].y,right[2].y);
    EXPECT_EQ(left[2].z,right[2].z);
}
