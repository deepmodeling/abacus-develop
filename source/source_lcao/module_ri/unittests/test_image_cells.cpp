#include "source_lcao/module_ri/streaming/image_cells.h"
#include <gtest/gtest.h>

TEST(ImageCells, ReturnsOnlyImagesInsideRadius)
{
    const rirs::Points sites={{0.,0.,0.},{1.9,0.,0.},{2.1,0.,0.},{0.,2.1,0.}};
    const rirs::ImageCells cells(sites,1.);
    const std::vector<size_t> nearby=cells.within(sites,{0.,0.,0.},2.);
    ASSERT_EQ(nearby.size(),2u);
    EXPECT_EQ(nearby[0],0u);
    EXPECT_EQ(nearby[1],1u);
}

TEST(ImageCells, PreservesStableOrderOnBinBoundaries)
{
    const rirs::Points sites={{1.,1.,1.},{0.,1.,1.},{1.,0.,1.},{1.,1.,0.}};
    const rirs::ImageCells cells(sites,1.);
    const std::vector<size_t> nearby=cells.within(sites,{1.,1.,1.},2.);
    ASSERT_EQ(nearby.size(),4u);
    for (size_t i=0;i<nearby.size();++i) EXPECT_EQ(nearby[i],i);
}

TEST(ImageCells, MatchesBruteForceForTranslatedSkewLattice)
{
    rirs::Points sites;
    for (int x=-2;x<=2;++x)
        for (int y=-2;y<=2;++y)
            for (int z=-2;z<=2;++z)
            {
                const rirs::Point site(3.*x+.2*y,3.*y+.4*z,3.*z);
                sites.push_back(site);
            }
    const rirs::ImageCells cells(sites,1.4);
    for (const rirs::Point& point:sites)
    {
        std::vector<size_t> expected;
        for (size_t i=0;i<sites.size();++i)
            if ((sites[i]-point).norm()<=3.1) expected.push_back(i);
        const std::vector<size_t> selected=cells.within(sites,point,3.1);
        EXPECT_EQ(expected,selected);
    }
}
