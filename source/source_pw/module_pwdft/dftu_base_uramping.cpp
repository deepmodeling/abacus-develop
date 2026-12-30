#include "source_pw/module_pwdft/dftu_base.h"

u_ramping::State Plus_U_Base::uramping_state()
{
    const bool screened = this->use_yukawa();
    return {this->u_current, this->u_target, this->uramping, screened};
}

void Plus_U_Base::uramping_update()
{
    const u_ramping::State state = this->uramping_state();
    u_ramping::update(state);
}

bool Plus_U_Base::u_converged() const
{
    const bool screened = this->use_yukawa();
    return u_ramping::converged(this->u_current, this->u_target, screened);
}

void Plus_U_Base::write_uramping(std::ostream &notice) const
{
    const bool screened = this->use_yukawa();
    u_ramping::write(this->u_current, this->uramping, screened, notice);
}
