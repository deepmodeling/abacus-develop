#ifndef ABACUS_EXX_LRI_SCF_H
#define ABACUS_EXX_LRI_SCF_H

#include <cstddef>

namespace ExxLriScf
{
enum class Step
{
    Repeat,
    Converged,
    Limit
};

/// Outer cycle zero counts as a hybrid step only when starting from an initial DM.
Step outer_step(std::size_t outer_index, bool from_initial_dm, std::size_t limit, int inner_iterations,
                double delta_ev, double energy_threshold_ev);

/// Only a repeat resets the inner counter. Report exhaustion separately from convergence.
bool finish_step(Step step, int& iter, bool& exx_limit_reached);
} // namespace ExxLriScf

#endif
