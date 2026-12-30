#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "tmp_mocks.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <complex>
#include <vector>

#ifdef __MPI
#include <mpi.h>
#endif

namespace
{

constexpr int kAtomCount = 2;
constexpr int kOrbPerAtom = 10;

class FuncTransferTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
#ifdef __MPI
        MPI_Comm_size(MPI_COMM_WORLD, &dsize_);
        MPI_Comm_rank(MPI_COMM_WORLD, &my_rank_);
#endif
        ucell_.ntype = 1;
        ucell_.nat = kAtomCount;
        ucell_.atoms = new Atom[ucell_.ntype];
        ucell_.iat2it.resize(ucell_.nat);
        ucell_.iat2ia.resize(ucell_.nat);
        ucell_.itia2iat.create(ucell_.ntype, ucell_.nat);
        for (int iat = 0; iat < ucell_.nat; ++iat)
        {
            ucell_.iat2it[iat] = 0;
            ucell_.iat2ia[iat] = iat;
            ucell_.itia2iat(0, iat) = iat;
        }
        ucell_.atoms[0].na = kAtomCount;
        ucell_.atoms[0].nw = kOrbPerAtom;
        ucell_.set_iat2iwt(1);
#ifdef __MPI
        const int global_dim = kAtomCount * kOrbPerAtom;
        paraV_ = new Parallel_Orbitals();
        paraV_->para_2d().init(global_dim, global_dim, 2, MPI_COMM_WORLD, false);
        paraV_->set_atomic_trace(ucell_.get_iat2iwt(), kAtomCount, global_dim);
#endif
    }

    void TearDown() override
    {
#ifdef __MPI
        delete paraV_;
        paraV_ = nullptr;
#endif
        delete[] ucell_.atoms;
        ucell_.atoms = nullptr;
    }

    UnitCell ucell_;
    Parallel_Orbitals *paraV_ = nullptr;
    int dsize_ = 1;
    int my_rank_ = 0;
};

#ifdef __MPI
TEST_F(FuncTransferTest, EmptyOwnersExchangeEmptyMaps)
{
    hamilt::HContainer<double> grid(ucell_.nat);
    hamilt::HContainer<double> dist(paraV_);
    hamilt::transferSerials2Parallels(grid, &dist);
    hamilt::transferParallels2Serials(dist, &grid);
    EXPECT_EQ(0, dist.size_atom_pairs());
    EXPECT_EQ(0, grid.size_atom_pairs());
}

TEST_F(FuncTransferTest, UnequalOwnersAndSignedImages)
{
    using Value = std::complex<double>;
    const std::vector<int> ijr = {1, 0, 1, 2, -1, 2, 0, 1, -2, 0};
    hamilt::HContainer<Value> grid(ucell_.nat);
    hamilt::HContainer<Value> dist(paraV_, nullptr, &ijr);
    dist.set_zero();
    // One rank has no serial contribution, but will request both images
    // in the reverse transfer. Orbital indices may be noncontiguous.
    const int donors = std::max(1, dsize_ - 1);
    if (my_rank_ < donors)
    {
        grid.insert_ijrs(&ijr, ucell_, 1);
        grid.allocate(nullptr, true);
        hamilt::AtomPair<Value> &pair = grid.get_atom_pair(0);
        for (int k = 0; k < 2; ++k)
        {
            const int sign = pair.get_R_index(k).x;
            for (int i = 0; i < kOrbPerAtom * kOrbPerAtom; ++i)
            {
                const double re = static_cast<double>(my_rank_ + 1);
                const double im = static_cast<double>(sign * (i + 1));
                pair.get_pointer(k)[i] = Value(re, im);
            }
        }
    }
    hamilt::transferSerials2Parallels(grid, &dist);
    hamilt::HContainer<Value> result(ucell_.nat);
    const std::vector<int> reversed = {1, 0, 1, 2, 1, -2, 0, -1, 2, 0};
    result.insert_ijrs(&reversed, ucell_, 1);
    result.allocate(nullptr, true);
    hamilt::transferParallels2Serials(dist, &result);
    const hamilt::AtomPair<Value> &pair = result.get_atom_pair(0);
    ASSERT_EQ(2, pair.get_R_size());
    for (int k = 0; k < 2; ++k)
    {
        const int sign = pair.get_R_index(k).x;
        for (int i = 0; i < kOrbPerAtom * kOrbPerAtom; ++i)
        {
            const double expected_re = static_cast<double>(donors * (donors + 1) / 2);
            const double expected_im = static_cast<double>(donors * sign * (i + 1));
            EXPECT_EQ(Value(expected_re, expected_im), pair.get_pointer(k)[i]);
        }
    }
}

TEST_F(FuncTransferTest, ScalarRepeatedTransferWithUnequalDonors)
{
    const std::vector<int> ijr = {1, 0, 1, 2, -1, 2, 0, 1, -2, 0};
    const std::vector<int> reversed = {1, 0, 1, 2, 1, -2, 0, -1, 2, 0};
    hamilt::HContainer<double> grid(ucell_.nat);
    hamilt::HContainer<double> dist(paraV_, nullptr, &ijr);
    hamilt::HContainer<double> result(ucell_.nat);
    result.insert_ijrs(&reversed, ucell_, 1);
    result.allocate(nullptr, true);

    const int donors = std::max(1, dsize_ - 1);
    if (my_rank_ < donors)
    {
        grid.insert_ijrs(&ijr, ucell_, 1);
        grid.allocate(nullptr, true);
    }

    for (int iter = 1; iter <= 2; ++iter)
    {
        dist.set_zero();
        if (my_rank_ < donors)
        {
            hamilt::AtomPair<double> &pair = grid.get_atom_pair(0);
            for (int k = 0; k < 2; ++k)
            {
                const int sign = pair.get_R_index(k).x;
                for (int i = 0; i < kOrbPerAtom * kOrbPerAtom; ++i)
                {
                    pair.get_pointer(k)[i] =
                        static_cast<double>(iter * (my_rank_ + 1) * 10 + sign * (i + 1));
                }
            }
        }
        hamilt::transferSerials2Parallels(grid, &dist);
        hamilt::transferParallels2Serials(dist, &result);
        const hamilt::AtomPair<double> &pair = result.get_atom_pair(0);
        ASSERT_EQ(2, pair.get_R_size());
        for (int k = 0; k < 2; ++k)
        {
            const int sign = pair.get_R_index(k).x;
            for (int i = 0; i < kOrbPerAtom * kOrbPerAtom; ++i)
            {
                const double expected =
                    static_cast<double>(iter * donors * (donors + 1) * 5 + donors * sign * (i + 1));
                EXPECT_DOUBLE_EQ(expected, pair.get_pointer(k)[i]);
            }
        }
    }
}
#endif

} // namespace
