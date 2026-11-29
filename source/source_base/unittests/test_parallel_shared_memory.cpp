#include "source_base/parallel_shared_memory.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_global.h"
#include <gtest/gtest.h>
#include <type_traits>
#include <utility>

static_assert(std::is_same<decltype(std::declval<Parallel_Common::SharedDoubleBuffer&>().data()),
                           const double*>::value,
              "Published shared buffers must expose only const data");

TEST(SharedDoubleBuffer, PrivateContext)
{
    const Parallel_Common::SharedMemoryContext context;
    int calls = 0;
    const std::function<void(double*)> initialize = [&calls](double* values)
    {
        EXPECT_EQ(values, nullptr);
        ++calls;
    };
    EXPECT_FALSE(context.build(16, 1, initialize));
    EXPECT_EQ(calls, 1);
}

#ifdef __MPI
TEST(SharedDoubleBuffer, EmptySelfAndIncompatibleLayouts)
{
    const Parallel_Common::SharedMemoryContext self(MPI_COMM_SELF);
    const Parallel_Common::SharedMemoryContext world(MPI_COMM_WORLD);
    const std::function<void(double*)> initialize = [](double* values)
    {
        EXPECT_EQ(values, nullptr);
    };
    EXPECT_FALSE(self.build(8, 1, initialize));
    EXPECT_FALSE(world.build(0, 1, initialize));
    const std::function<void(double*)> initialize_probe = [](double* values)
    {
        if (values)
        {
            values[0] = 0.0;
        }
    };
    const std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> probe = world.build(1, 0, initialize_probe);
    const int rank = probe ? probe->node_rank() : 0;
    const std::size_t count = 8 + rank % 2;
    EXPECT_FALSE(world.build(count, 1, initialize));
    const std::uint64_t signature = 1 + rank % 2;
    EXPECT_FALSE(world.build(8, signature, initialize));
}

TEST(SharedDoubleBuffer, OneWriterAndRepeatedCollectiveRelease)
{
    const Parallel_Common::SharedMemoryContext world(MPI_COMM_WORLD);
    for (int cycle = 0; cycle < 3; ++cycle)
    {
        const std::size_t count = 64 + cycle;
        const std::uint64_t layout = cycle;
        int calls = 0;
        const std::function<void(double*)> initialize = [&calls, count, cycle](double* values)
        {
            ++calls;
            if (values)
            {
                for (std::size_t i = 0; i < count; ++i)
                {
                    values[i] = static_cast<double>(i + cycle);
                }
            }
        };
        const std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> storage =
            world.build(count, layout, initialize);
        if (!storage)
        {
            EXPECT_EQ(calls, 1);
            continue;
        }
        const int expected_calls = storage->node_rank() == 0 ? 1 : 0;
        EXPECT_EQ(calls, expected_calls);
        EXPECT_GT(storage->node_size(), 1);
        EXPECT_DOUBLE_EQ(storage->data()[2], 2.0 + cycle);
        EXPECT_DOUBLE_EQ(storage->data()[count - 1], static_cast<double>(count - 1 + cycle));
    }
}
#endif

int main(int argc, char** argv)
{
    int processes = 1;
    int rank = 0;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, processes, threads, rank);
#ifdef __MPI
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
