#include "../utils/lr_initial_guess.h"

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
