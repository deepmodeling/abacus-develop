#ifndef ABACUS_LR_INITIAL_GUESS_H
#define ABACUS_LR_INITIAL_GUESS_H

#include <cstddef>

namespace LR_Util
{
struct SpinTransitionGuess
{
    std::size_t transition;
    int sign;
};

inline SpinTransitionGuess open_shell_spin_guess(
    std::size_t state,
    std::size_t spin_size,
    std::size_t largest_spin_size,
    bool spin_down)
{
    // Preserve the old same-sign pairs, then the remaining individual transitions.
    // Once both blocks are exhausted, use the opposite-sign partners of the pairs.
    const bool opposite_sign = state >= largest_spin_size;
    const std::size_t transition = opposite_sign ? state - largest_spin_size : state;
    if (transition >= spin_size)
    {
        return {0, 0};
    }
    return {transition, opposite_sign && spin_down ? -1 : 1};
}
} // namespace LR_Util

#endif
