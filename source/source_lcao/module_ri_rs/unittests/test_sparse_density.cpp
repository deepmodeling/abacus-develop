#include "test_backend.h"
#include "../sparse_density.h"
#include <gtest/gtest.h>

namespace
{
using rirs::RealArray;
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
    const BvkPeriod bvk{3,{1,1,3}};
    const AoTiling shells(bvk,{0,2,3},2,1,1);
    FrozenDM frozen(shells);
    // The quadrature AO in the next cell is absent from the interpolation support.
    frozen.freeze_dm({{0,1,1}},{0},{2.,3.});
    const DmReader read_dm = std::cref(frozen);
    DmWeights weights(shells,read_dm,MPI_COMM_SELF,0.);
    AoSamples sites;
    sites.rows = 2;
    sites.columns = {0,1};
    sites.phi = {1.,-3.,4.,5.};
    const FitMetric dm_metric = weights.dm_metric(sites,{5});
    TestDevice::Matrices matrices;
    const RealArray projected = dm_metric.project(sites,matrices);
    const RealArray seed{-2.,7.};
    const RealArray gradient = dm_metric.adjoint(sites.rows,seed,matrices);
    const RealArray ref_projection{14.,9.};
    const RealArray ref_grad{-4.,14.,-6.,21.};
    EXPECT_EQ(ref_projection,projected);
    EXPECT_EQ(ref_grad,gradient);
}
}
