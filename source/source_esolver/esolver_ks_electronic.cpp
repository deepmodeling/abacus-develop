#include "esolver_ks.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/tool_quit.h"
#include "source_estate/elecstate_print.h"
#include "source_estate/electronic_control.h"
#include "source_estate/module_charge/chg_drho.h"
#include "source_estate/module_charge/chg_routine.h"
#include "source_estate/module_charge/chg_rhog_io.h"
#include "source_estate/update_pot.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_hsolver/hsolver.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_pw/module_pwdft/dftu_base_io.h"

namespace ModuleESolver
{

bool ESolver_KS::runner(
    UnitCell &cell,
    const int istep,
    elecstate::ElectronicStep &step,
    double &energy_ry,
    ModuleBase::matrix &force)
{
    if (this->electronic_step_ != nullptr)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS", "an electronic step is already active");
    }

    struct ElectronicStepGuard
    {
        elecstate::ElectronicStep **step_address;
        ~ElectronicStepGuard() { *step_address = nullptr; }
    } guard{&this->electronic_step_};

    this->electronic_step_ = &step;
    if (this->inp_->basis_type == "pw")
    {
        const int functional_type = XC_Functional::get_func_type();
        if (functional_type == 5 || (functional_type == 3 && this->general_exx_info_.cal_exx))
        {
            ModuleBase::WARNING_QUIT(
                "ESolver_KS", "constant-potential PW hybrid meta-GGA is unsupported");
        }
    }
    elecstate::prepare_electronic_step(cell, this->pelec, step, *this->inp_);
    this->conv_esolver = false;
    this->runner(cell, istep);
    if (!this->conv_esolver)
    {
        return false;
    }

    energy_ry = this->cal_energy();
    this->cal_force(cell, force);
    elecstate::complete_electronic_step(
        cell, this->pelec, this->pw_rhod, this->solvent, *this->inp_, this->conv_esolver, step);
    return true;
}

void ESolver_KS::iter_finish(
    UnitCell &ucell,
    const int istep,
    int &iter,
    bool &conv_esolver)
{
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

    // 2.3) Update potentials (should be done every SF iter)
    elecstate::update_pot(ucell, this->pelec, this->chr, conv_esolver);

    // 3.1) calculate energies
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

    // 4) get meta-GGA related parameters
    double dkin = 0.0; // for meta-GGA
    if (XC_Functional::get_ked_flag())
    {
        // Taoni fix 20261204: Kinetic-energy-density residuals always use the grid storing kin_r and kin_r_save.
        dkin = module_charge::cal_dkin(
            &this->chr, this->inp_->nelec, *this->chr.rhopw, p_chgmix->get_mixing_config(), ucell.omega);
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

    // print energies
    elecstate::print_etot(
        ucell.magnet, *pelec, conv_esolver, iter, iter_limit, drho, dkin, duration, *this->inp_, two_fermi, diag_ethr,
        0, true, this->ds_rms_);

    module_charge::print_corr_iter(this->kv, this->inp_->sccs_debug, this->drho, *this->pelec->pot);

    if (!this->defer_iter_output(istep))
    {
        this->record_iteration(ucell, this->drho, duration);
    }

    if (this->electronic_step_ != nullptr && conv_esolver)
    {
        const bool refresh_exx =
            iter == 1 && this->general_exx_info_.cal_exx && !this->general_exx_info_.separate_loop;
        conv_esolver = !this->oscillate_esolver && !refresh_exx;
    }
}

} // namespace ModuleESolver
