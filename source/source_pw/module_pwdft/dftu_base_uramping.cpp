#include "source_pw/module_pwdft/dftu_base.h"

#include "source_base/constants.h"

#include <ostream>
#include <vector>

void Plus_U_Base::uramping_update()
{
    // Yukawa calculates U directly every iteration, no need for ramping
    if (this->yukawa_ != nullptr)
    {
        return;
    }
    // A nonpositive increment disables U ramping.
    if (this->uramping <= 0.0)
    {
        return;
    }
    // loop to change U
    for (int i = 0; i < static_cast<int>(this->u_target.size()); i++)
    {
        if (this->u_current[i] + this->uramping < this->u_target[i])
        {
            this->u_current[i] += this->uramping;
        }
        else
        {
            this->u_current[i] = this->u_target[i];
        }
    }
}

bool Plus_U_Base::u_converged() const
{
    // Yukawa calculates U directly every iteration, always considered converged
    if (this->yukawa_ != nullptr)
    {
        return true;
    }
    for (int i = 0; i < static_cast<int>(this->u_target.size()); i++)
    {
        if (this->u_current[i] != this->u_target[i])
        {
            return false;
        }
    }
    return true;
}

Plus_U_Base::URampingStatus Plus_U_Base::update_uramping_stage(
    const bool mixing_restarted, const bool allow_advance, std::ostream &notice)
{
    const bool active = this->uramping > 0.0 && !this->use_yukawa();
    const bool at_target = this->u_converged();
    URampingStatus status{active, false, at_target};
    if (active && mixing_restarted && allow_advance)
    {
        const std::vector<double> previous_u = this->u_current;
        this->uramping_update();
        status.advanced = this->u_current != previous_u;
        status.at_target = this->u_converged();
        this->write_uramping(notice);
    }
    return status;
}

bool Plus_U_Base::prepare_uramping(
    const int iter,
    const bool mixing_restarted,
    const bool allow_advance,
    std::ostream &notice)
{
    if (iter == 1)
    {
        this->write_uramping(notice);
    }
    const URampingStatus ramp = this->update_uramping_stage(mixing_restarted, allow_advance, notice);
    return mixing_restarted && ramp.active && !ramp.at_target;
}

void Plus_U_Base::write_uramping(std::ostream &notice) const
{
    if (this->uramping <= 0.0 || this->use_yukawa())
    {
        return;
    }
    notice << " U-Ramping! Current U = ";
    for (const double u : this->u_current)
    {
        notice << u * ModuleBase::Ry_to_eV << " ";
    }
    notice << " eV " << std::endl;
}
