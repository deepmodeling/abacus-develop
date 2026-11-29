#include "../utils/lr_initial_guess.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <gtest/gtest.h>
#include <vector>

namespace
{
std::vector<std::vector<int>> spin_guesses(std::size_t up_size, std::size_t down_size)
{
    const std::size_t total_size = up_size + down_size;
    const std::size_t largest_size = std::max(up_size, down_size);
    std::vector<std::vector<int>> guesses(total_size, std::vector<int>(total_size, 0));
    for (std::size_t state = 0; state < total_size; ++state)
    {
        const LR_Util::SpinTransitionGuess up = LR_Util::open_shell_spin_guess(state, up_size, largest_size, false);
        const LR_Util::SpinTransitionGuess down = LR_Util::open_shell_spin_guess(state, down_size, largest_size, true);
        if (up.sign != 0)
        {
            guesses.at(state).at(up.transition) = up.sign;
        }
        if (down.sign != 0)
        {
            guesses.at(state).at(up_size + down.transition) = down.sign;
        }
    }
    return guesses;
}
} // namespace

TEST(LRInitialGuess, RetainsPairedGuessesAndCompletesEqualSpinBlocks)
{
    const std::vector<std::vector<int>> expected = {
        {1, 0, 1, 0},
        {0, 1, 0, 1},
        {1, 0, -1, 0},
        {0, 1, 0, -1},
    };
    EXPECT_EQ(spin_guesses(2, 2), expected);
}

TEST(LRInitialGuess, UsesRemainingTransitionsInEitherLargerSpinBlock)
{
    const std::vector<std::vector<int>> larger_up = {
        {1, 0, 0, 1, 0},
        {0, 1, 0, 0, 1},
        {0, 0, 1, 0, 0},
        {1, 0, 0, -1, 0},
        {0, 1, 0, 0, -1},
    };
    const std::vector<std::vector<int>> larger_down = {
        {1, 0, 1, 0, 0},
        {0, 1, 0, 1, 0},
        {0, 0, 0, 0, 1},
        {1, 0, -1, 0, 0},
        {0, 1, 0, -1, 0},
    };
    EXPECT_EQ(spin_guesses(3, 2), larger_up);
    EXPECT_EQ(spin_guesses(2, 3), larger_down);
}

TEST(LRInitialGuess, AssemblesUnequalSpinBlocksAcrossKPoints)
{
    constexpr int kpoints = 2;
    constexpr int states = 12;
    constexpr int global_state_size = 12;
    const std::vector<std::vector<std::pair<int, int>>> pair_orders = {
        {{1, 0}, {0, 1}, {0, 0}, {1, 1}},
        {{1, 0}, {0, 0}},
    };
    std::vector<Parallel_Blkcyclic> layouts(2);
#ifdef __MPI
    layouts[0].init(2, 2, 1, MPI_COMM_WORLD, false);
    const int context = layouts[0].ictxt();
    layouts[1].bind_descriptor(1, 2, 1, context);
    if (Parallel_Common::comm_size(MPI_COMM_WORLD) == 4)
    {
        EXPECT_EQ(layouts[0].size(), 1);
        EXPECT_EQ(layouts[1].size(), layouts[1].irproc() == 0 ? 1 : 0);
    }
#else
    layouts[0].set_serial(2, 2);
    layouts[1].set_serial(1, 2);
#endif
    const std::size_t local_state_size = kpoints * (layouts[0].size() + layouts[1].size());
    std::vector<double> buffer(states * local_state_size + 2, 0.0);
    buffer.front() = 7.0;
    buffer.back() = 9.0;
    const std::vector<double *> amplitudes = {buffer.data() + 1};
    LR_Util::assemble_initial_guesses(kpoints, states, true, layouts, pair_orders, amplitudes);
    EXPECT_EQ(buffer.front(), 7.0);
    EXPECT_EQ(buffer.back(), 9.0);

    // Global ordering: four up transitions per k, then two down transitions per k.
    // These column-major positions are independent of the assembly and MPI mapping.
    const int up_indices[states] = {2, 1, 0, 3, 6, 5, 4, 7, 2, 1, 0, 3};
    const int down_indices[4] = {9, 8, 11, 10};
    std::vector<double> expected(states * global_state_size, 0.0);
    for (int state = 0; state < states; ++state)
    {
        expected[state * global_state_size + up_indices[state]] = 0.5;
    }
    for (int pair = 0; pair < 4; ++pair)
    {
        expected[pair * global_state_size + down_indices[pair]] = 0.5;
        expected[(8 + pair) * global_state_size + down_indices[pair]] = -0.5;
    }

    std::vector<double> assembled(states * global_state_size, 0.0);
    for (int state = 0; state < states; ++state)
    {
        std::size_t local = 1 + state * local_state_size;
        int global_block = state * global_state_size;
        for (const Parallel_Blkcyclic &layout : layouts)
        {
            const int rows = layout.nrglb();
            const int pairs_per_k = rows * layout.ncglb();
            for (int k = 0; k < kpoints; ++k)
            {
                for (int col = 0; col < layout.ncloc(); ++col)
                {
                    for (int row = 0; row < layout.nrloc(); ++row)
                    {
                        const int global = global_block + layout.icglb(col) * rows + layout.irglb(row);
                        EXPECT_EQ(buffer[local], expected[global]);
                        assembled[global] = buffer[local];
                        ++local;
                    }
                }
                global_block += pairs_per_k;
            }
        }
    }
    const int global_size = states * global_state_size;
    Parallel_Reduce::reduce_all(assembled.data(), global_size);
    EXPECT_EQ(assembled, expected);
}
