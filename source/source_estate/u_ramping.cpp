#include "u_ramping.h"

#include "source_base/constants.h"

namespace u_ramping
{
void update(State state)
{
    // Yukawa calculates U directly; a nonpositive increment also disables ramping.
    if (state.yukawa || state.increment <= 0.0)
    {
        return;
    }
    for (int i = 0; i < static_cast<int>(state.target.size()); ++i)
    {
        if (state.current[i] + state.increment < state.target[i])
        {
            state.current[i] += state.increment;
        }
        else
        {
            state.current[i] = state.target[i];
        }
    }
}

bool converged(const std::vector<double>& current, const std::vector<double>& target, const bool yukawa)
{
    return yukawa || current == target;
}

void write(const std::vector<double>& current, const double increment, const bool yukawa, std::ostream& notice)
{
    if (increment <= 0.0 || yukawa)
    {
        return;
    }
    notice << " U-Ramping! Current U = ";
    for (const double u : current)
    {
        notice << u * ModuleBase::Ry_to_eV << " ";
    }
    notice << " eV " << std::endl;
}

Status update_stage(State state, const bool mixing_restarted, const bool allow_advance, std::ostream& notice)
{
    const bool active = state.increment > 0.0 && !state.yukawa;
    const bool at_target = converged(state.current, state.target, state.yukawa);
    Status status{active, false, at_target};
    if (active && mixing_restarted && allow_advance)
    {
        const std::vector<double> previous_u = state.current;
        update(state);
        status.advanced = state.current != previous_u;
        status.at_target = converged(state.current, state.target, state.yukawa);
        write(state.current, state.increment, state.yukawa, notice);
    }
    return status;
}

bool prepare(State state, const int iter, const bool mixing_restarted, const bool allow_advance, std::ostream& notice)
{
    if (iter == 1)
    {
        write(state.current, state.increment, state.yukawa, notice);
    }
    const Status ramp = update_stage(state, mixing_restarted, allow_advance, notice);
    return mixing_restarted && ramp.active && !ramp.at_target;
}
} // namespace u_ramping
