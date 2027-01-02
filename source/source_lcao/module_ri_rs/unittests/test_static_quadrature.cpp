#include "test_backend.h"
#include "../static_quadrature.h"
#include "source_base/parallel_comm.h"
#include <cstring>
#include <gtest/gtest.h>

namespace
{
using rirs::RealArray;
using namespace rirs::sparse;

TEST(StaticQuadrature, SpeciesBalancedMortonOrder)
{
    const std::vector<int> type{0,0,0,1,1,1};
    const rirs::Vec3List positions{{.85,0.,0.},{.4,0.,0.},{.1,0.,0.},{-.2,0.,0.},{.1,0.,0.},{.6,0.,0.}};
    constexpr int ranks = 2;
    const std::vector<int> owners = atom_owners(type,positions,ranks);
    const std::vector<int> expected{1,0,0,1,0,1};
    EXPECT_EQ(expected,owners);
}

TEST(StaticQuadrature, RoundedUpperEndpointMatchesZero)
{
    const std::vector<int> type{0,0};
    const rirs::Vec3List positions{{-1.e-17,0.,0.},{-0.,0.,0.}};
    constexpr int ranks = 2;
    const std::vector<int> owners = atom_owners(type,positions,ranks);
    const std::vector<int> expected{0,1};
    EXPECT_EQ(expected,owners);
}

TEST(StaticQuadrature, OneCopyPerNode)
{
    constexpr bool require_even = false;
    constexpr int max_nodes = 3;
    MPICommGroup world(MPI_COMM_WORLD);
    const int rank = world.grank;
    const int ranks = world.gsize;
    const int atoms = 2*ranks+1;
    std::vector<size_t> starts{0};
    RealArray reference;
    std::vector<RealArray> owned(atoms);
    std::vector<int> owners(atoms);
    for (int iat = 0; iat < atoms; ++iat)
    {
        RealArray z{-0.,iat+.25};
        for (int i = 0; i < iat; ++i)
        {
            const double coefficient = i-.5;
            z.push_back(coefficient);
        }
        owners[iat] = (atoms-iat)%ranks;
        if (owners[iat] == rank) owned[iat] = z;
        const RealArray::iterator tail = reference.end();
        const RealArray::const_iterator first = z.begin();
        const RealArray::const_iterator last = z.end();
        reference.insert(tail,first,last);
        const size_t end = reference.size();
        starts.push_back(end);
    }
    for (int nodes = 1; nodes <= ranks; ++nodes)
    {
        if (nodes > max_nodes && nodes < ranks) continue;
        MPICommGroup node(MPI_COMM_WORLD);
        node.divide_group_comm(nodes,require_even);
        const Parallel_Common::SharedMemoryContext context(node.group_comm);
        // A logical group may straddle nodes and include a singleton shared-memory domain.
        int node_size = 1;
        context.build_parallel(1,0,[&node_size](double* ptr, int local, int size) {
            node_size = size;
            if (ptr && local == 0) ptr[0] = 0.;
        });
        std::vector<RealArray> z = owned;
        const AtomQuadrature<TestDevice>::ShareCharges fill{z,starts,owners,rank,ranks,MPI_COMM_WORLD};
        const size_t count = reference.size();
        const std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> shared = context.build_parallel(count,atoms,fill);
        const bool multiple = node_size > 1;
        const bool published = bool(shared);
        EXPECT_EQ(multiple,published);
        if (shared)
        {
            const int actual_size = shared->node_size();
            EXPECT_EQ(node_size,actual_size);
            EXPECT_EQ(owned,z);
        }
        for (int iat = 0; iat < atoms; ++iat)
        {
            const size_t length = starts[iat+1]-starts[iat];
            if (!shared && z[iat].size() != length)
            {
                ADD_FAILURE() << "Missing private charge for atom " << iat;
                continue;
            }
            const double* actual = shared ? shared->data()+starts[iat] : z[iat].data();
            const double* expected = reference.data()+starts[iat];
            const size_t bytes = length*sizeof(double);
            const int mismatch = std::memcmp(expected,actual,bytes);
            EXPECT_EQ(0,mismatch);
        }
    }
}
}
