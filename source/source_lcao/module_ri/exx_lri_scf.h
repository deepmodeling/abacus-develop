#ifndef ABACUS_EXX_LRI_SCF_H
#define ABACUS_EXX_LRI_SCF_H

#include <cstddef>

namespace ExxLriScf
{
/// The preliminary SCF has no exchange update. Reaching the step limit also ends the loop.
inline bool outer_loop_finished(std::size_t updates,
                                std::size_t limit,
                                int inner_iterations,
                                double delta_ev,
                                double energy_threshold_ev)
{
    return updates == limit || (inner_iterations == 1 && updates != 0)
           || (delta_ev < energy_threshold_ev && updates != 0);
}
} // namespace ExxLriScf

#endif
