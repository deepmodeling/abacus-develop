#include "esolver_ks.h"

#include "source_base/global_function.h"
#include "source_hsolver/hsolver.h"
#include "source_io/module_output/output_log.h"
#include "source_io/module_parameter/parameter.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_pw/module_pwdft/dftu_base_io.h"

#include <iostream>
#include <string>

namespace ModuleESolver
{
void ESolver_KS::iter_init(UnitCell &ucell, const int istep, const int iter)
{
    if (this->inp_->dft_plus_u > 0)
    {
        const DFTU_BASE::OccmatOutputCfg occmat_cfg{this->inp_->out_freq_ion, this->inp_->out_freq_elec,
            this->scf_iter_limit(istep), this->inp_->out_occ_mat, this->inp_->dft_plus_u, this->inp_->out_app_flag};
        DFTU_BASE::prepare_ion_step_output(PARAM.globalv.global_out_dir, istep, iter, occmat_cfg);
    }

    if (this->inp_->esolver_type != "tddft")
    {
        ModuleIO::write_head(GlobalV::ofs_running, istep, iter, this->basisname);
    }

    iter_time = ModuleBase::get_time();

    // Reset DeltaSpin RMS for this SCF iteration. If DeltaSpin is enabled, use 0
    // (meaning "lambda loop not yet run this iteration"); otherwise -1 (no RMS column).
    this->ds_rms_ = this->inp_->sc_mag_switch ? 0.0 : -1.0;

    const std::string policy = this->diag_policy(istep);
    if (policy == "ksdft")
    {
        diag_ethr = hsolver::set_diagethr_ks(
            this->inp_->basis_type, policy, this->inp_->calculation, this->inp_->init_chg, this->inp_->precision, istep,
            iter, drho, this->inp_->pw_diag_thr, diag_ethr, this->inp_->nelec, this->inp_->scf_thr);
    }
    else if (policy == "sdft")
    {
        diag_ethr = hsolver::set_diagethr_sdft(
            this->inp_->basis_type, policy, this->inp_->calculation, this->inp_->init_chg, istep, iter, drho,
            this->inp_->pw_diag_thr, diag_ethr, this->inp_->nbands, esolver_KS_ne, this->inp_->nelec,
            this->inp_->scf_thr);
    }

    const mixing_driver::MixingStatus status = this->prepare_mixing(ucell, istep, iter);
    if (status.uramping_enabled && this->inp_->dft_plus_u)
    {
        const bool rearm_restart =
            this->dftu_->prepare_uramping(iter, status.restarted, status.allow_u_advance, std::cout);
        if (rearm_restart)
        {
            const int iter_limit = this->scf_iter_limit(istep);
            this->p_chgmix->rearm_mixing_restart(iter_limit);
        }
    }
}

mixing_driver::MixingStatus ESolver_KS::prepare_mixing(UnitCell &ucell, const int istep, const int iter)
{
    // Preserve the base charge snapshot for solvers with their own mixing policy.
    this->chr.save_rho_before_sum_band();
    return mixing_driver::MixingStatus();
}

} // namespace ModuleESolver
