#include "rho_tau_lcao.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_hamilt/module_gint/gint_interface.h"

void LCAO_domain::dm2rho(std::vector<hamilt::HContainer<double>*> &dmr,
    const int nspin,
    Charge* chr,
    const double nelec,
    const double omega,
    const bool skip_normalize)
{
    ModuleBase::TITLE("LCAO_domain", "dm2rho");
    ModuleBase::timer::start("LCAO_domain", "dm2rho");

    for (int is = 0; is < nspin; is++)
    {
        ModuleBase::GlobalFunc::ZEROS(chr->rho[is], chr->nrxx);
    }

    if (XC_Functional::get_ked_flag())
    {
        for (int is = 0; is < nspin; ++is)
        {
            ModuleBase::GlobalFunc::ZEROS(chr->kin_r[is], chr->nrxx);
        }
        ModuleGint::cal_gint_rho_tau(dmr, nspin, chr->rho, chr->kin_r);
    }
    else
    {
        ModuleGint::cal_gint_rho(dmr, nspin, chr->rho);
    }

    // omega must be ucell.omega (current cell volume), NOT rhopw->omega which
    // is stale in variable-cell calculations (pw_rho/pw_rhod are not rebuilt
    // on cell change). See Charge::renormalize_rho for details.
    if(!skip_normalize)chr->renormalize_rho(nelec, omega);

    // symmetrize of charge density should be here, mohan 20251023

    ModuleBase::timer::end("LCAO_domain", "dm2rho");
    return;
}


void LCAO_domain::dm2tau(std::vector<hamilt::HContainer<double>*> &dmr,
    const int nspin,
    Charge* chr)
{
    ModuleBase::TITLE("LCAO_domain", "dm2tau");
    ModuleBase::timer::start("LCAO_domain", "dm2tau");

    for (int is = 0; is < nspin; is++)
    {
        ModuleBase::GlobalFunc::ZEROS(chr->kin_r[is], chr->nrxx);
    }
    ModuleGint::cal_gint_tau(dmr, nspin, chr->kin_r);

    ModuleBase::timer::end("LCAO_domain", "dm2tau");
}
