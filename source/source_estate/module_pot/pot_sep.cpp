#include "pot_sep.h"

#include "source_base/timer.h"
#include "source_base/tool_title.h"

namespace elecstate
{
void PotSep::cal_fixed_v(double* vl_pseudo)
{
    ModuleBase::TITLE("PotSep", "cal_fixed_v");
    ModuleBase::timer::start("PotSep", "cal_fixed_v");

    for (int ir = 0; ir < this->rho_basis_->nrxx; ++ir)
    {
        vl_pseudo[ir] += this->vsep_r_[ir];
    }

    ModuleBase::timer::end("PotSep", "cal_fixed_v");
    return;
}
} // namespace elecstate
