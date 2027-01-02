#include "../sparse_route.h"
#include "source_base/module_external/blacs_connector.h"
#include <gtest/gtest.h>

namespace
{
using rirs::RealArray;
using namespace rirs::sparse;

TEST(SparseRoute, TracePreservesSerialSummationAcrossRanks)
{
    int rank;
    int ranks;
    BlacsConnector::pinfo(rank,ranks);
    const BvkPeriod bvk{4,{1,1,1}};
    const AoTiling shells(bvk,{0,1,2,3,4},1,1,ranks);
    AoGraph ao_graph(shells);
    if (!rank)
        for (int i = 3; i >= 0; --i) ao_graph.insert({i,i,0});
    AoFockRoute dk_route(ao_graph,rank,MPI_COMM_WORLD);
    dk_route.gather([](const std::vector<AOPair>&,const std::vector<int>&,RealArray& d) {
        std::fill(d.begin(),d.end(),1.);
    });
    const RealArray terms{1.e16,1.,-1.e16,2.};
    for (size_t i = 0; i < ao_graph.pairs.size(); ++i) dk_route.dm_k_buf()[dk_route.offsets()[i]] = terms[ao_graph.pairs[i].i];
    const double dot = dk_route.scatter([](const std::vector<AOPair>&,const std::vector<int>&,const RealArray&) {});
    EXPECT_EQ(2.,dot);
}

TEST(SparseRoute, DistributedSubblocksAgainstExplicitDensityAndHermitianSum)
{
    int rank;
    int ranks;
    BlacsConnector::pinfo(rank,ranks);
    const int nr = ranks == 4 ? 2 : 1;
    const int nc = ranks/nr;
    const BvkPeriod bvk{5,{1,1,3}};
    const AoTiling shells(bvk,{0,3,5},2,nr,nc);
    const AoSupport left(shells,{0,1,2});
    const AoSupport right(shells,{8,9});
    AoGraph ao_graph(shells);
    if (rank != ranks-1 || ranks == 1)
    {
        ao_graph.connect(left,right);
        ao_graph.connect(right,left);
        ao_graph.connect(left,right);
        EXPECT_EQ(8u,ao_graph.pairs.size());
    }
    AoFockRoute dk_route(ao_graph,rank,MPI_COMM_WORLD);
    const int contributors = ranks == 1 ? 1 : ranks-1;
    const double factor = contributors*(contributors+1)/2.;
    RealArray dense(75);
    for (size_t n = 0; n < dense.size(); ++n) dense[n] = (n-20.)/64.;
    dense[42] = 1.e-30;
    dk_route.gather([&](const std::vector<AOPair>& owned, const std::vector<int>& dm_offsets, RealArray& d) {
        for (size_t k = 0; k < owned.size(); ++k)
        {
            const AOPair& ao_pair = owned[k];
            EXPECT_EQ(rank,shells.owner(ao_pair));
            const AoTile& bra_tile = shells.ao_tiles[ao_pair.i];
            const AoTile& ket_tile = shells.ao_tiles[ao_pair.j];
            for (int j = 0; j < ket_tile.width; ++j)
                for (int i = 0; i < bra_tile.width; ++i)
                    d[dm_offsets[k]+i+bra_tile.width*j] = dense[bra_tile.begin+i+5*(ket_tile.begin+j+5*ao_pair.cell)];
        }
    });
    for (size_t k = 0; k < ao_graph.pairs.size(); ++k)
    {
        const AOPair& ao_pair = ao_graph.pairs[k];
        const AoTile& bra_tile = shells.ao_tiles[ao_pair.i];
        const AoTile& ket_tile = shells.ao_tiles[ao_pair.j];
        for (int j = 0; j < ket_tile.width; ++j)
            for (int i = 0; i < bra_tile.width; ++i)
            {
                const int pos = dk_route.offsets()[k]+i+bra_tile.width*j;
                EXPECT_EQ(dense[bra_tile.begin+i+5*(ket_tile.begin+j+5*ao_pair.cell)],dk_route.dm_k_buf()[pos]);
                dk_route.dm_k_buf()[pos] *= rank+1;
            }
    }
    const double dot = dk_route.scatter([&](const std::vector<AOPair>& owned, const std::vector<int>& dm_offsets, const RealArray& h) {
        for (size_t k = 0; k < owned.size(); ++k)
        {
            const AOPair& ao_pair = owned[k];
            const AoTile& bra_tile = shells.ao_tiles[ao_pair.i];
            const AoTile& ket_tile = shells.ao_tiles[ao_pair.j];
            for (int j = 0; j < ket_tile.width; ++j)
                for (int i = 0; i < bra_tile.width; ++i)
                {
                    const int u = bra_tile.begin+i;
                    const int v = ket_tile.begin+j;
                    const double pair = dense[u+5*v+25*ao_pair.cell]+dense[v+5*u+25*(3-ao_pair.cell)];
                    EXPECT_NEAR(-factor*pair,h[dm_offsets[k]+i+j*bra_tile.width],1.e-14);
                }
        }
    });
    double exact = 0.;
    for (int i = 0; i < 3; ++i)
        for (int j = 3; j < 5; ++j)
        {
            const double x = dense[i+5*j+25];
            const double y = dense[j+5*i+50];
            exact += factor*(x*x+y*y);
        }
    EXPECT_NEAR(exact,dot,1.e-14);
}
}
