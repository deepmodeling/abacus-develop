#include "../sparse_route.h"
#include "source_base/module_external/blacs_connector.h"
#include <gtest/gtest.h>

namespace
{
using rirs::Row;
using namespace rirs::sparse;

TEST(SparseRoute, TracePreservesSerialSummationAcrossRanks)
{
    int rank;
    int ranks;
    BlacsConnector::pinfo(rank,ranks);
    const Period bvk{4,{1,1,1}};
    const Shells shells(bvk,{0,1,2,3,4},1,1,ranks);
    Graph graph(shells);
    if (!rank)
        for (int i = 3; i >= 0; --i) graph.insert({i,i,0});
    AOExchange ex(graph,rank,MPI_COMM_WORLD);
    ex.gather([](const std::vector<AOPair>&,const std::vector<int>&,Row& d) {
        std::fill(d.begin(),d.end(),1.);
    });
    const Row terms{1.e16,1.,-1.e16,2.};
    for (size_t i = 0; i < graph.pairs.size(); ++i) ex.buffer()[ex.offsets()[i]] = terms[graph.pairs[i].i];
    const double dot = ex.scatter([](const std::vector<AOPair>&,const std::vector<int>&,const Row&) {});
    EXPECT_EQ(2.,dot);
}

TEST(SparseRoute, DistributedSubblocksAgainstExplicitDensityAndHermitianSum)
{
    int rank;
    int ranks;
    BlacsConnector::pinfo(rank,ranks);
    const int nr = ranks == 4 ? 2 : 1;
    const int nc = ranks/nr;
    const Period bvk{5,{1,1,3}};
    const Shells shells(bvk,{0,3,5},2,nr,nc);
    const Support left(shells,{0,1,2});
    const Support right(shells,{8,9});
    Graph graph(shells);
    if (rank != ranks-1 || ranks == 1)
    {
        graph.connect(left,right);
        graph.connect(right,left);
        graph.connect(left,right);
        EXPECT_EQ(8u,graph.pairs.size());
    }
    AOExchange ex(graph,rank,MPI_COMM_WORLD);
    const int contributors = ranks == 1 ? 1 : ranks-1;
    const double factor = contributors*(contributors+1)/2.;
    Row dense(75);
    for (size_t n = 0; n < dense.size(); ++n) dense[n] = (n-20.)/64.;
    dense[42] = 1.e-30;
    ex.gather([&](const std::vector<AOPair>& owned, const std::vector<int>& start, Row& d) {
        for (size_t k = 0; k < owned.size(); ++k)
        {
            const AOPair& p = owned[k];
            EXPECT_EQ(rank,shells.owner(p));
            const Shell& a = shells.pieces[p.i];
            const Shell& b = shells.pieces[p.j];
            for (int j = 0; j < b.width; ++j)
                for (int i = 0; i < a.width; ++i)
                    d[start[k]+i+a.width*j] = dense[a.begin+i+5*(b.begin+j+5*p.cell)];
        }
    });
    for (size_t k = 0; k < graph.pairs.size(); ++k)
    {
        const AOPair& p = graph.pairs[k];
        const Shell& a = shells.pieces[p.i];
        const Shell& b = shells.pieces[p.j];
        for (int j = 0; j < b.width; ++j)
            for (int i = 0; i < a.width; ++i)
            {
                const int pos = ex.offsets()[k]+i+a.width*j;
                EXPECT_EQ(dense[a.begin+i+5*(b.begin+j+5*p.cell)],ex.buffer()[pos]);
                ex.buffer()[pos] *= rank+1;
            }
    }
    const double dot = ex.scatter([&](const std::vector<AOPair>& owned, const std::vector<int>& start, const Row& h) {
        for (size_t k = 0; k < owned.size(); ++k)
        {
            const AOPair& p = owned[k];
            const Shell& a = shells.pieces[p.i];
            const Shell& b = shells.pieces[p.j];
            for (int j = 0; j < b.width; ++j)
                for (int i = 0; i < a.width; ++i)
                {
                    const int u = a.begin+i;
                    const int v = b.begin+j;
                    const double pair = dense[u+5*v+25*p.cell]+dense[v+5*u+25*(3-p.cell)];
                    EXPECT_NEAR(-factor*pair,h[start[k]+i+j*a.width],1.e-14);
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
