#ifndef ESTATE_U_RAMPING_H
#define ESTATE_U_RAMPING_H

#include <ostream>
#include <vector>

namespace u_ramping
{
/// Borrow physical U state for one call; ownership remains with the DFT+U object.
struct State
{
    std::vector<double>& current;
    const std::vector<double>& target;
    double increment;
    bool yukawa;
};

struct Status
{
    bool active;
    bool advanced;
    bool at_target;
};

void update(State state);
bool converged(const std::vector<double>& current, const std::vector<double>& target, bool yukawa);
void write(const std::vector<double>& current, double increment, bool yukawa, std::ostream& notice);
Status update_stage(State state, bool mixing_restarted, bool allow_advance, std::ostream& notice);
bool prepare(State state, int iter, bool mixing_restarted, bool allow_advance, std::ostream& notice);
} // namespace u_ramping

#endif
