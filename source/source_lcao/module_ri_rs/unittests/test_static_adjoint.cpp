#include "test_backend.h"
#include "../static_adjoint.h"
#include "source_base/parallel_comm.h"
#include <cstring>
#include <gtest/gtest.h>

namespace
{
using rirs::RealArray;
using namespace rirs::sparse;

TEST(StaticAdjoint, DisjointSlicesMatchSerialPullback)
{
    const MPICommGroup world(MPI_COMM_WORLD);
    const int rank = world.grank;
    const int ranks = world.gsize;
    constexpr int atoms = 4;
    constexpr int n = 5;
    constexpr int p = 3;
    constexpr int q = 2;
    const int second = 1 % ranks;
    const int third = 2 % ranks;
    const std::vector<int> owners{second,0,third,second};
    const double prefactor = erf_prefactor();
    const RadialGreen radial{1,1,2,.5,.5,.11,.11,prefactor};
    const RealArray table{1.,0.,0.,0.,1.,0.,0.,0.};
    const std::vector<ShellNode> points(p);
    const std::vector<ShellNode> far(q);
    const RealArray transform{1.,-.25,.875,.5,-2.,.125};
    constexpr int charge_count = n*p;
    const RealArray z(charge_count);
    const double* charges = z.data();
    ShellGreen<TestDevice> green;
    green.prepare(radial,table,atoms);
    const FitDomains::Owners rows{{{0,0},{0,{0,1}}},{{0,1},{2,{2}}},{{1,0},{3,{0}}},{{2,0},{4,{1}}}};
    const std::vector<FitDomains::Owners> domain(atoms,rows);
    constexpr int far_count = n*q;
    std::vector<RealArray> serial(atoms);
    std::vector<RealArray> far_bar(atoms);
    for (int atom = 0; atom < atoms; ++atom)
    {
        serial[atom].resize(charge_count);
        far_bar[atom].resize(far_count);
        for (int i = 0; i < charge_count; ++i) serial[atom][i] = atom+.13*i;
        for (int i = 0; i < far_count; ++i) far_bar[atom][i] = atom-.23*(i+1);
        green.load(atom,n,charges,points,transform,far);
        for (const FitDomains::Owners::value_type& entry : domain[atom])
        {
            if (owners[entry.first.first] != rank) continue;
            ChargePanel<TestDevice> panel;
            panel.atom = atom;
            panel.first = entry.second.begin;
            panel.count = entry.second.rows.size();
            RealArray bar;
            RealArray distant;
            for (int j = 0; j < p; ++j)
            {
                const int first = panel.first+n*j;
                for (int i = first; i < first+panel.count; ++i) bar.push_back(serial[atom][i]);
            }
            for (int j = 0; j < q; ++j)
            {
                const int first = panel.first+n*j;
                for (int i = first; i < first+panel.count; ++i) distant.push_back(far_bar[atom][i]);
            }
            panel.bar.load(bar);
            panel.distant.load(distant);
            green.deposit(panel);
        }
    }
    std::vector<BarPacket> receive = gather_bars(green,domain,owners,rank,ranks,MPI_COMM_WORLD);
    for (int atom = 0; atom < atoms; ++atom)
    {
        if (owners[atom] != rank) continue;
        RealArray distributed;
        RealArray distant;
        unpack_bars(green,atom,domain[atom],owners,rank,receive,distributed,distant);
        ASSERT_EQ(serial[atom],distributed);
        ASSERT_EQ(far_bar[atom],distant);
        green.pullback(atom,transform,far_bar[atom],serial[atom]);
        green.pullback(atom,transform,distant,distributed);
        const size_t bytes = serial[atom].size()*sizeof(double);
        const double* expected = serial[atom].data();
        const double* actual = distributed.data();
        const int mismatch = std::memcmp(expected,actual,bytes);
        EXPECT_EQ(0,mismatch) << atom;
    }
    for (const BarPacket& packet : receive) EXPECT_TRUE(packet.bar_values.empty());
}
}
