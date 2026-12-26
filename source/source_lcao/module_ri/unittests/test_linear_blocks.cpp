#include "../ri_rs/linear_blocks.h"
#include "../ri_rs/linear_fock.h"
#include "../ri_rs/linear_mixing.h"
#include <gtest/gtest.h>

namespace
{
using namespace rirs::linear;

TEST(LinearBlocks, DirectedGammaImagesAndRemoteFock)
{
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("test", MPI_COMM_WORLD);
    const int rank = world.rank();
    const int size = world.size();
    const std::vector<int> ao = {0, 2, 3, 5};
    const std::vector<int> atoms = {0, 1, 2};
    const AtomCell origin = {1, {0, 0, 0}};
    for (double scale : {1.0, -0.5})
    {
        SpinBlocks spin;
        std::vector<double> dense(25);
        if (!rank)
        {
            RI::Tensor<double> image({2, 1});
            image(0, 0) = scale;
            image(1, 0) = -scale;
            spin[0][origin] = image;
            spin[0][{1, {1, -1, 0}}] = image;
            spin[0][{0, {0, 0, 0}}] = RI::Tensor<double>({2, 2});
            spin[2][{0, {0, 0, 0}}] = RI::Tensor<double>({2, 2});
            dense[10] = 2 * scale;
            dense[11] = -2 * scale;
        }
        if (rank == 1 % size)
        {
            if (size > 1)
            {
                RI::Tensor<double> part({2, 1});
                part(1, 0) = scale;
                spin[0][origin] = part;
                dense[11] += scale;
            }
            RI::Tensor<double> reverse({1, 2});
            reverse(0, 1) = 5 * scale;
            spin[1][{0, {0, 0, 0}}] = reverse;
            dense[7] = 5 * scale;
        }
        rirs::sum_matrix(dense.data(), dense.size(), MPI_COMM_WORLD);
        AtomPairs products(3);
        std::vector<double> h(25);
        if (rank == 2 % size)
        {
            products.include({0, 1}, {0});
            h[0] = scale;
            h[1] = 2 * scale;
            h[5] = 3 * scale;
            h[2] = 4 * scale;
            h[7] = 5 * scale;
        }
        if (rank == 1 % size)
        {
            products.include({0}, {1});
            h[10] = 6 * scale;
        }
        const AtomPairs needed = products.collective(MPI_COMM_WORLD);
        const AtomPairs present = density_pairs(spin, 3, MPI_COMM_WORLD);
        const DensityBlocks density(ao, spin, present, needed, MPI_COMM_WORLD);
        EXPECT_EQ(density.values.size(), 8u);
        std::vector<double> panel;
        density.pack(atoms, ao, atoms, ao, 0, 3, panel);
        EXPECT_EQ(panel, dense);
        density.pack(atoms, ao, atoms, ao, 1, 2, panel);
        const std::vector<double> column(dense.begin() + 10, dense.begin() + 15);
        EXPECT_EQ(panel, column);
        density.pack_rows(atoms, ao, atoms, ao, 1, 2, panel);
        const std::vector<double> row = {dense[2], dense[7], dense[12], dense[17], dense[22]};
        EXPECT_EQ(panel, row);

        const AtomPairs requested = fock_pairs(present, needed);
        FockBlocks fock(ao, requested, products);
        fock.accumulate(atoms, ao, atoms, ao, 0, 3, h.data());
        SpinBlocks out;
        OperatorSlice history(ao, rank, size);
        history.spins.push_back(fock.support());
        fock.finish(
            spin, MPI_COMM_WORLD, out,
            [&](const AtomBlock &ab, size_t k, const double *block) { history.record(ab, k, block); });
        rirs::sum_matrix(h.data(), h.size(), MPI_COMM_WORLD);
        double norm = 0.;
        for (int i = 0; i < 5; ++i)
        {
            for (int j = 0; j < 5; ++j)
            {
                const double element = -h[i + 5 * j] - h[j + 5 * i];
                norm += element * element;
            }
        }
        const double dot = history.inner_product(history.values.data(), history.values.data(), MPI_COMM_WORLD);
        EXPECT_DOUBLE_EQ(dot, norm);
        for (double &x : history.values)
        {
            x *= 2.;
        }
        std::vector<SpinBlocks> mixed(1);
        fock.finish(spin, MPI_COMM_WORLD, mixed.front());
        history.distribute(mixed, MPI_COMM_WORLD);
        EXPECT_EQ(out.size(), spin.size());
        for (const SpinBlocks::value_type &left : spin)
        {
            const int a = left.first;
            for (const SpinBlocks::mapped_type::value_type &right : left.second)
            {
                const int b = right.first.first;
                const RI::Tensor<double> &block = out.at(a).at({b, {0, 0, 0}});
                for (int i = ao[a]; i < ao[a + 1]; ++i)
                {
                    for (int j = ao[b]; j < ao[b + 1]; ++j)
                    {
                        const double expected = -h[i + 5 * j] - h[j + 5 * i];
                        EXPECT_DOUBLE_EQ(block(i - ao[a], j - ao[b]), expected);
                        const double extrapolated = mixed.front().at(a).at({b, {0, 0, 0}})(i - ao[a], j - ao[b]);
                        EXPECT_DOUBLE_EQ(extrapolated, 2. * expected);
                    }
                }
            }
        }
    }
}

TEST(LinearBlocks, EmptyAndRemoteOnlySupport)
{
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("test", MPI_COMM_WORLD);
    const std::vector<int> ao = {0, 1, 2};
    const int last = world.size() - 1;
    SpinBlocks spin;
    if (!world.rank())
    {
        spin[1][{0, {0, 0, 0}}] = RI::Tensor<double>({1, 1});
    }
    AtomPairs products(2);
    if (world.rank() == last)
    {
        products.include({0}, {1});
    }
    const AtomPairs all = products.collective(MPI_COMM_WORLD);
    const AtomPairs present = density_pairs(spin, 2, MPI_COMM_WORLD);
    const DensityBlocks density(ao, spin, present, all, MPI_COMM_WORLD);
    EXPECT_EQ(density.values.size(), 0u);
    const AtomPairs requested = fock_pairs(present, all);
    FockBlocks fock(ao, requested, products);
    if (world.rank() == last)
    {
        const double contribution = 2.75;
        fock.accumulate({0}, {0, 1}, {1}, {0, 1}, 0, 1, &contribution);
    }
    SpinBlocks out;
    fock.finish(spin, MPI_COMM_WORLD, out);
    if (!world.rank())
    {
        EXPECT_DOUBLE_EQ(out.at(1).begin()->second(0, 0), -2.75);
    }
    else
    {
        EXPECT_TRUE(out.empty());
    }
}

TEST(LinearBlocks, SharedValuesAreVisibleAfterRepublishing)
{
    const Parallel_Common::SharedMemoryContext context(MPI_COMM_WORLD);
    const std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> probe =
        context.build(1, 1, [](double* data) { if (data) data[0] = 1.; });
    const int ranks = probe ? probe->node_size() : 1;
    NodeValues values;
    for (size_t count : {13u, 0u, 9u})
    {
        values.publish(count, MPI_COMM_WORLD, [&](double* out, int rank, int size) {
            for (size_t i = rank; i < count; i += size) out[i] = count + i;
        });
        ASSERT_EQ(values.size(), count);
        const int expected = count ? ranks : 1;
        EXPECT_EQ(values.sharing_ranks(), expected);
        for (size_t i = 0; i < count; ++i) EXPECT_DOUBLE_EQ(values.data()[i], count + i);
    }
}

TEST(LinearBlocks, LastOuterStepUsesPhysicalOperator)
{
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("test", MPI_COMM_WORLD);
    OperatorSlice op({0, 1}, world.rank(), world.size());
    OperatorMixing mixing;
    std::vector<SpinBlocks> out;
    mixing.update(op, out, MPI_COMM_WORLD);
    EXPECT_FALSE(mixing.require_physical(false, 1, 4));
    mixing.update(op, out, MPI_COMM_WORLD);
    EXPECT_TRUE(mixing.require_physical(true, 2, 4));
    mixing.update(op, out, MPI_COMM_WORLD);
    EXPECT_FALSE(mixing.require_physical(false, 3, 4));
    mixing.update(op, out, MPI_COMM_WORLD);
    EXPECT_FALSE(mixing.require_physical(true, 4, 4));
}
} // namespace
