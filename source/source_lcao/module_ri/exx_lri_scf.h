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

/// Decide after inner convergence. The preliminary calculation has zero EXX updates.
Step outer_step(std::size_t updates, std::size_t limit, int inner_iterations,
                double delta_ev, double energy_threshold_ev);

/// Return overall convergence and set the inner counter for the solver's next increment.
bool finish_step(Step step, int scf_nmax, int& iter);
} // namespace ExxLriScf

#endif
