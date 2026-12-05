#ifndef ABACUS_LR_INITIAL_GUESS_H
#define ABACUS_LR_INITIAL_GUESS_H

#include "source_base/parallel_blkcyc.h"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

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

// Write guesses into zeroed buffers. Each state stores the local column-major
// transition blocks by k point, with spin blocks contiguous for open-shell LR.
template <typename T>
void assemble_initial_guesses(
    std::size_t kpoints,
    std::size_t states,
    bool openshell,
    const std::vector<Parallel_Blkcyclic> &layouts,
    const std::vector<std::vector<std::pair<int, int>>> &pair_orders,
    const std::vector<T *> &amplitudes)
{
    const std::size_t up_local_size = kpoints * layouts[0].size();
    const std::size_t local_state_size = openshell ? up_local_size + kpoints * layouts[1].size() : up_local_size;
    const std::size_t largest_spin_size =
        openshell ? kpoints * std::max(pair_orders[0].size(), pair_orders[1].size()) : 0;
    const T amplitude = static_cast<T>(1.0) / static_cast<T>(kpoints);
    for (std::size_t spin = 0; spin < layouts.size(); ++spin)
    {
        const Parallel_Blkcyclic &layout = layouts[spin];
        const std::vector<std::pair<int, int>> &order = pair_orders[spin];
        const std::size_t pairs = order.size();
        const std::size_t spin_size = kpoints * pairs;
        const bool spin_down = spin == 1;
        const std::size_t spin_offset = openshell && spin_down ? up_local_size : 0;
        T *const x = amplitudes[openshell ? 0 : spin];
        for (std::size_t state = 0; state < states; ++state)
        {
            const SpinTransitionGuess guess =
                openshell ? open_shell_spin_guess(state, spin_size, largest_spin_size, spin_down)
                          : SpinTransitionGuess{state, 1};
            if (guess.sign == 0)
            {
                continue;
            }
            const std::pair<int, int> &pair = order[guess.transition % pairs];
            if (layout.in_this_processor(pair.second, pair.first))
            {
                const std::size_t k = guess.transition / pairs;
                const std::size_t local_pair =
                    static_cast<std::size_t>(layout.icloc(pair.first)) * layout.nrloc() + layout.irloc(pair.second);
                const std::size_t offset = state * local_state_size + spin_offset + k * layout.size() + local_pair;
                x[offset] = guess.sign > 0 ? amplitude : -amplitude;
            }
        }
    }
}
} // namespace LR_Util

#endif
