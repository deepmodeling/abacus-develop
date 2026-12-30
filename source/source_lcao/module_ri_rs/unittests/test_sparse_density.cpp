#include "test_backend.h"
#include "../sparse_density.h"
#include <gtest/gtest.h>

namespace
{
using rirs::Row;
using namespace rirs::sparse;

TEST(SparseDensity, AverageAndInterleavedSpinChannels)
{
    const std::vector<int> isk{1,0,1,0};
    const SpinChannel average(isk,4,1,0);
    const SpinChannel up(isk,4,2,0);
    const SpinChannel down(isk,4,2,1);
    const std::vector<int> all{0,1,2,3};
    const std::vector<int> majority{1,3};
    const std::vector<int> minority{0,2};
    EXPECT_EQ(all,average.kpoints);
    EXPECT_EQ(majority,up.kpoints);
    EXPECT_EQ(minority,down.kpoints);
    EXPECT_EQ(.5,average.weight);
    EXPECT_EQ(1.,up.weight);
    EXPECT_EQ(1.,down.weight);
}

TEST(SparseDensity, RectangularFitUsesOnlyFrozenForwardBlocks)
{
    const Period bvk{3,{1,1,3}};
    const Shells shells(bvk,{0,2,3},2,1,1);
    FrozenBlocks frozen(shells);
    // The quadrature AO in the next cell is absent from the interpolation support.
    frozen.capture({{0,1,1}},{0},{2.,3.});
    const Source source = std::cref(frozen);
    Weights weights(shells,source,MPI_COMM_SELF,0.);
    Samples sites;
    sites.rows = 2;
    sites.columns = {0,1};
    sites.phi = {1.,-3.,4.,5.};
    const FitMetric metric = weights.metric(sites,{5});
    TestDevice::Matrices gpu;
    const Row projected = metric.project(sites,gpu);
    const Row seed{-2.,7.};
    const Row gradient = metric.adjoint(sites.rows,seed,gpu);
    const Row expected_projection{14.,9.};
    const Row expected_gradient{-4.,14.,-6.,21.};
    EXPECT_EQ(expected_projection,projected);
    EXPECT_EQ(expected_gradient,gradient);
}
}
