#include "esolver_ks.h"

#include "source_base/global_variable.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/timer_wrapper.h"
#include "source_estate/elecstate_print.h"
#include "source_estate/module_charge/chg_drho.h"
#include "source_estate/module_charge/chg_rhog_io.h"
#include "source_estate/module_charge/chg_routine.h"
#include "source_estate/update_pot.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_energy/write_eig_occ.h"
#include "source_io/module_json/output_info.h"
#include "source_io/module_parameter/parameter.h"
#include "source_io/module_parameter/tb09_augmentation_mode.h"
#include "source_pw/module_pwdft/dftu_base.h"

#include <iostream>

namespace ModuleESolver
{

void ESolver_KS::iter_finish(
    UnitCell &ucell,
    const int istep,
    int &iter,
    bool &conv_esolver)
{
    finish_density_iteration(ucell, istep, iter, conv_esolver, {});
}

void ESolver_KS::finish_density_iteration(
    UnitCell &ucell,
    int istep,
    int &iter,
    bool &conv_esolver,
    const std::function<void()> &after_charge_mixing)
{
    const bool tb09 = XC_Functional::is_tb09();
    const int iter_limit = this->scf_iter_limit(istep);
    const bool two_fermi = PARAM.globalv.two_fermi;
    const bool model_changed =
        module_charge::update_pot_model(iter, this->drho, this->kv, *this->pelec->pot, this->p_chgmix);

    // 1.1) print out band gap
    if (!two_fermi)
    {
        this->pelec->cal_bandgap();
    }
    else
    {
        this->pelec->cal_bandgap_updw();
    }

    // 1.2) print out eigenvalues and occupations
    if (this->inp_->out_band[0] && !this->defer_iter_output(istep))
    {
        if (iter % this->inp_->out_freq_elec == 0 || iter == iter_limit || conv_esolver)
        {
            this->write_iter_bands();
        }
    }

    // 2.1) compute magnetization for nspin=2 or nspin=4
    ucell.magnet.compute_mag(
        ucell.omega, this->chr.nrxx, this->chr.nxyz, this->chr.rho, this->inp_->nspin, two_fermi, this->inp_->nelec,
        this->pelec->nelec_spin.data());

    // 2.2) charge mixing
    // SCF will continue if U is not converged for uramping calculation
    bool converged_u = true;
    // to avoid unnecessary dependence on dft+u, refactor is needed
#ifdef __LCAO
    if (this->inp_->dft_plus_u)
    {
        converged_u = this->dftu_->u_converged();
    }
#endif

    module_charge::ScfMixingCtx ctx;
    ctx.iter_limit = iter_limit;
    ctx.hsolver_error = hsolver_error;
    ctx.scf_thr = this->scf_thr;
    ctx.model_changed = model_changed;
    ctx.scf_ene_thr = this->scf_ene_thr;
    ctx.converged_u = converged_u;
    ctx.ks_run = PARAM.globalv.ks_run;
    ctx.drho = this->drho;
    ctx.oscillate_esolver = this->oscillate_esolver;
    ctx.conv_esolver = conv_esolver;
    double dkin = 0.0;
    if (tb09)
    {
        // Use the unmixed output and the input to the same Hamiltonian.
        dkin = module_charge::cal_dkin(
            &this->chr, this->inp_->nelec, *this->chr.rhopw, p_chgmix->get_mixing_config(), ucell.omega);
        ctx.kinetic_converged = dkin < this->scf_thr && this->chr.tb09_projector_residual < this->scf_thr;
    }
    const DensityStage stage = this->density_stage(istep, iter);
    if (stage == DensityStage::predictor)
    {
        // Build the endpoint potential from the full predicted density, including tau.
        // Mixing it with the old endpoint would spoil the subsequent midpoint estimate.
        ctx.conv_esolver = false;
        ctx.oscillate_esolver = false;
    }
    else
    {
        module_charge::chgmixing_ks(
            iter, ucell, this->pelec, this->chr, *this->chr.rhopw, this->p_chgmix, ctx, *this->inp_);
    }
    this->drho = ctx.drho;
    this->oscillate_esolver = ctx.oscillate_esolver;
    conv_esolver = ctx.conv_esolver;

    if (after_charge_mixing)
    {
        after_charge_mixing();
    }
    if (tb09)
    {
        if (!conv_esolver && !this->oscillate_esolver && iter < iter_limit)
        {
            this->pelec->pot->update_from_charge(&this->chr, &ucell);
        }
    }
    else
    {
        elecstate::update_pot(ucell, this->pelec, this->chr, conv_esolver);
        this->pelec->cal_energies(
            1, this->inp_->imp_sol, this->inp_->sc_mag_switch, this->inp_->dft_plus_u,
            this->inp_->assume_isolated); // Harris-Foulkes functional
        this->pelec->cal_energies(
            2, this->inp_->imp_sol, this->inp_->sc_mag_switch, this->inp_->dft_plus_u,
            this->inp_->assume_isolated); // Kohn-Sham functional

        if (iter == 1)
        {
            this->pelec->f_en.etot_old = this->pelec->f_en.etot;
        }
        this->pelec->f_en.etot_delta = this->pelec->f_en.etot - this->pelec->f_en.etot_old;
        this->pelec->f_en.etot_old = this->pelec->f_en.etot;

        if (XC_Functional::get_ked_flag())
        {
            // Kinetic-energy-density residuals use the grid storing kin_r and kin_r_save.
            dkin = module_charge::cal_dkin(
                &this->chr, this->inp_->nelec, *this->chr.rhopw, p_chgmix->get_mixing_config(), ucell.omega);
        }
    }

    // Iter finish
    const bool output_charge = iter % this->inp_->out_freq_elec == 0 || conv_esolver || iter == iter_limit;
    const bool write_restart = this->inp_->out_chg[0] != -1 && this->inp_->calculation != "nscf";
    if (!this->defer_iter_output(istep) && output_charge && write_restart)
    {
        const System_para &system = PARAM.globalv;
        const bool write_tau = XC_Functional::get_ked_flag();
        const bool writer_pool = GlobalV::MY_POOL == 0;
        const bool log_write = (conv_esolver || iter == iter_limit) && GlobalV::MY_RANK == 0;
        const Parallel::ParaWorld pw_world = Parallel::make_pw_world();
        module_charge::write_density_restart(
            &this->chr, this->pw_rhod, ucell.GT, system.global_out_dir, this->inp_->suffix, this->inp_->nspin,
            system.gamma_only_pw, write_tau, writer_pool, pw_world, log_write, &GlobalV::ofs_warning,
            &GlobalV::ofs_running);
    }

    // the end, print time
    double duration = ModuleBase::get_duration(iter_time, ModuleBase::get_time());

    if (tb09)
    {
        std::cout << " TB09 ITER " << iter << "  DRHO " << this->drho << "  DKIN " << dkin;
        if (TB09::has_one_center(this->inp_->tb09_augmentation))
        {
            std::cout << "  DPROJ " << this->chr.tb09_projector_residual;
        }
        std::cout << "  TIME(s) " << duration << '\n';
        return;
    }

    // print energies
    elecstate::print_etot(
        ucell.magnet, *pelec, conv_esolver, iter, iter_limit, drho, dkin, duration, *this->inp_, two_fermi, diag_ethr,
        0, true, this->ds_rms_);

    module_charge::print_corr_iter(this->kv, this->inp_->sccs_debug, this->drho, *this->pelec->pot);

    if (!this->defer_iter_output(istep))
    {
        this->record_iteration(ucell, this->drho, duration);
    }
}

void ESolver_KS::write_iter_bands()
{
    if (this->inp_->out_band[0])
    {
        ModuleIO::write_eig_iter(
            this->pelec->ekb, this->pelec->wg, *this->pelec->klist, this->inp_->nbands, this->inp_->nspin);
    }
}

void ESolver_KS::record_iteration(const UnitCell &ucell, double residual, double duration)
{
    // PW RT-TDDFT passes statistics accumulated over accepted retry subintervals; SCF passes its current residual.
#ifdef __JSON
    Json::add_output_scf_mag(
        ucell.magnet.tot_mag, ucell.magnet.abs_mag, this->pelec->f_en.etot * ModuleBase::Ry_to_eV,
        this->pelec->f_en.etot_delta * ModuleBase::Ry_to_eV, residual, duration);
#endif //__JSON
}

} // namespace ModuleESolver
