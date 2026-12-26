#include "esolver_double_xc.h"

#include "source_base/global_variable.h"
#include "source_base/tool_quit.h"
#include "source_estate/module_charge/chg_dmr.h"
#include "source_estate/module_charge/chg_symm.h"
#include "source_estate/module_pot/potential_new.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_ctrl/ctrl_iter_lcao.h"
#include "source_io/module_ctrl/ctrl_scf_lcao.h"
#include "source_io/module_parameter/parameter.h"
#include "source_lcao/allocate_dm.h"
#include "source_lcao/force_stress_lcao.h"
#include "source_lcao/module_deltaspin/deltaspin_lcao.h"
#include "source_lcao/module_deltaspin/spin_constrain.h"
#include "source_lcao/module_operator_lcao/veff_lcao.h"
#include "source_lcao/rho_tau_lcao.h"
#include "source_lcao/setup_dftu_lcao.h"
#include "source_pw/module_pwdft/dftu_base_io.h"

#ifdef __MLALGO
#include "source_lcao/module_deepks/deepks_pair.h"
#include "source_lcao/module_deepks/lcao_deepks_io.h"
#endif
#if defined(__EXX) && defined(__MLALGO)
#include "source_lcao/module_ri/exx_lri_interface.h"
#endif

#include <algorithm>
#include <type_traits>

namespace ModuleESolver
{
template <typename TK, typename TR>
ESolver_DoubleXC<TK, TR>::ESolver_DoubleXC()
{
    this->classname = "ESolver_DoubleXC";
    this->basisname = "LCAO";
}

template <typename TK, typename TR>
ESolver_DoubleXC<TK, TR>::~ESolver_DoubleXC()
{
}

template <typename TK, typename TR>
void ESolver_DoubleXC<TK, TR>::before_all_runners(BaseCell &basecell, const Input_para &inp)
{
    ModuleBase::TITLE("ESolver_DoubleXC", "before_all_runners");
    ModuleBase::timer::start("ESolver_DoubleXC", "before_all_runners");
#ifndef __MLALGO
    ModuleBase::WARNING_QUIT("ESolver_DoubleXC", "DeePKS pair output requires ENABLE_MLALGO=ON");
#endif
    // 1) initialize the main LCAO SCF calculation
    ESolver_KS_LCAO<TK, TR>::before_all_runners(basecell, inp);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    // 2) determine whether either functional requires kinetic energy density
    this->functionals_ = {inp.deepks_pair_base, inp.deepks_pair_target};
    this->kinetic_density_functional_ = inp.dft_functional;
    bool needs_tau = false;
    for (const std::string &functional : this->functionals_)
    {
        const XC_Functional::ScopedType selection(functional);
        if (XC_Functional::get_func_type() > 3 && !xc_uses_exact_exchange(functional))
        {
            ModuleBase::WARNING_QUIT("ESolver_DoubleXC", "unsupported paired XC functional");
        }
        if (XC_Functional::get_ked_flag())
        {
            this->kinetic_density_functional_ = functional;
            needs_tau = true;
        }
    }
    // 3) allocate the shared auxiliary electron density and density matrix
    const XC_Functional::ScopedType selection(this->kinetic_density_functional_);
    this->chr_pair_.set_rhopw(this->pw_rhod);
    this->chr_pair_.allocate(inp.nspin, needs_tau, needs_tau, inp.test_charge);
#ifdef __MLALGO
    LCAO_domain::allocate_dm(this->deepks.ld.pair_dm, &this->kv, &this->pv, inp.nspin);
#endif

    // 4) initialize the auxiliary electronic state and XC potential
    const int nks = this->kv.get_nks();
    this->pelec_pair_.reset(new elecstate::ElecStateLCAO<TK>(&this->chr_pair_, &this->kv, nks, this->pw_big));
    this->pelec_pair_->pot = new elecstate::Potential(
        this->pw_rhod, this->pw_rho, &ucell, &this->locpp.vloc, &this->sf, &this->solvent,
        &this->pelec_pair_->f_en.etxc, &this->pelec_pair_->f_en.vtxc);
    // Common non-XC contributions cancel at the same electronic state.
    const std::vector<std::string> components = {"xc"};
    this->pelec_pair_->pot->pot_register(components, inp);
    this->pelec_pair_->vnew_exist = false;
#if defined(__EXX) && defined(__MLALGO)
    // 5) initialize independent EXX evaluators for the two reference functionals
    for (int side = 0; side < 2; ++side)
    {
        this->pair_exx_[side].init(this->functionals_[side], inp, this->exx_info_, this->exx_nao, ucell, this->kv);
    }
#endif
    ModuleBase::timer::end("ESolver_DoubleXC", "before_all_runners");
}

template <typename TK, typename TR>
void ESolver_DoubleXC<TK, TR>::runner(BaseCell &basecell, const int istep)
{
    if (!this->inp_->deepks_pair_fixed_dm)
    {
        ESolver_KS_LCAO<TK, TR>::runner(basecell, istep);
        return;
    }
    ModuleBase::TITLE("ESolver_DoubleXC", "runner");
    ModuleBase::timer::start("ESolver_DoubleXC", "runner");
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);
    this->before_scf(ucell, istep);
#ifdef __MLALGO
    // Only the overlap is needed to check the input DM in the nonorthogonal basis.
    hamilt::HamiltLCAO<TK, TR> *ham = dynamic_cast<hamilt::HamiltLCAO<TK, TR> *>(this->p_hamilt);
    hamilt::Operator<TK> *op = ham ? ham->getOperator() : nullptr;
    while (op && op->get_cal_type() != hamilt::calculation_type::lcao_overlap)
    {
        op = op->next_op;
    }
    if (!op)
    {
        ModuleBase::WARNING_QUIT("ESolver_DoubleXC", "Missing overlap operator for fixed DM(k)");
    }
    static_cast<hamilt::OperatorLCAO<TK, TR> *>(op)->contributeHR();
    DeePKS_domain::validate_pair_density(
        this->dmat.dm->get_dmk_vec(), *ham->getSR(), this->pv.para_2d(), this->kv, this->inp_->nelec);
#endif
    this->after_scf(ucell, istep, false);
    ModuleBase::timer::end("ESolver_DoubleXC", "runner");
}

template <typename TK, typename TR>
void ESolver_DoubleXC<TK, TR>::after_all_runners(BaseCell &basecell)
{
    if (!this->inp_->deepks_pair_fixed_dm)
    {
        ESolver_KS_LCAO<TK, TR>::after_all_runners(basecell);
    }
#if defined(__EXX) && defined(__MLALGO)
    for (const DeePKS_domain::PairExx<TK> &pair : this->pair_exx_)
    {
        if (pair.evaluator.exd)
        {
            pair.evaluator.exd->exx_ptr->finish_cuda_pool();
        }
        if (pair.evaluator.exc)
        {
            pair.evaluator.exc->exx_ptr->finish_cuda_pool();
        }
    }
#endif
}

template <typename TK, typename TR>
void ESolver_DoubleXC<TK, TR>::before_scf(UnitCell &ucell, const int istep)
{
    ModuleBase::TITLE("ESolver_DoubleXC", "before_scf");
    ModuleBase::timer::start("ESolver_DoubleXC", "before_scf");
    // 1) prepare the main LCAO SCF calculation for the current geometry
    ESolver_KS_LCAO<TK, TR>::before_scf(ucell, istep);

    // 2) initialize the paired density matrix and clear previous force/stress labels
#ifdef __MLALGO
    this->deepks.ld.fs_labels = DeePKSForceStressLabels();
    this->deepks.ld.pair_dm.dm->init_dmr(*this->dmat.dm->get_dmr_vec()[0]);
#endif
    // 3) reuse the core charge initialized by the main SCF calculation
    std::copy_n(this->chr.rho_core, this->chr.nrxx, this->chr_pair_.rho_core);
    std::copy_n(this->chr.rhog_core, this->chr.ngmc, this->chr_pair_.rhog_core);
#if defined(__EXX) && defined(__MLALGO)
    for (int side = 0; side < 2; ++side)
    {
        this->pair_exx_[side].prepare_exx_geometry(ucell, this->kv, this->orb_, this->pv, *this->inp_);
    }
#endif
    ModuleBase::timer::end("ESolver_DoubleXC", "before_scf");
}

template <typename TK, typename TR>
void ESolver_DoubleXC<TK, TR>::iter_finish(
    UnitCell &ucell,
    const int istep,
    int &iter,
    bool &conv_esolver)
{
    ModuleBase::TITLE("ESolver_DoubleXC", "iter_finish");
    ModuleBase::timer::start("ESolver_DoubleXC", "iter_finish");

    // 1) sample the output density matrix before SCF mixing
#ifdef __MLALGO
    const int electronic_step = iter;
    const int frequency_elec = this->inp_->deepks_out_freq_elec;
    const int frequency_exx = this->inp_->deepks_out_freq_exx;
    int exx_outer_step = -1;
#ifdef __EXX
    if (this->exx_info_.info_global.cal_exx && this->inp_->calculation != "nscf")
    {
        exx_outer_step = this->exx_info_.info_ri.real_number ? this->exx_nao.exd->get_two_level_step()
                                                             : this->exx_nao.exc->get_two_level_step();
    }
#endif
    // Preserve the output DM before mixing if this step can be sampled upon inner-loop convergence.
    const bool possible_sample =
        LCAO_deepks_io::is_sample_due(electronic_step, exx_outer_step, true, frequency_elec, frequency_exx);
    if (possible_sample)
    {
        this->deepks.ld.pair_dm.dm->get_dmk_vec() = this->dmat.dm->get_dmk_vec();
    }
#endif

    hamilt::HamiltLCAO<TK, TR> *hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<TK, TR> *>(this->p_hamilt);

    if (!hamilt_lcao)
    {
        ModuleBase::WARNING_QUIT("ESolver_DoubleXC::iter_finish", "p_hamilt does not exist");
    }

    const std::vector<std::vector<TK>> &dm_vec = this->dmat.dm->get_dmk_vec();

    // 2) calculate the local occupation number matrix and energy correction in DFT+U
    const int iter_limit = this->scf_iter_limit(istep);
    const DFTU_BASE::OccmatOutputCfg occmat_cfg{this->inp_->out_freq_ion, this->inp_->out_freq_elec, iter_limit,
        this->inp_->out_occ_mat, this->inp_->dft_plus_u, this->inp_->out_app_flag};
    // Read globalv values once into locals so the repeated DFT+U call sites
    // below do not each re-enter the global dependency surface.
    const std::string &global_out_dir = PARAM.globalv.global_out_dir;
    const bool gamma_only_local = PARAM.globalv.gamma_only_local;
    finish_dftu_lcao<TK>(
        conv_esolver, this->inp_->dft_plus_u, this->dftu_.get(), ucell, dm_vec, this->kv,
        this->p_chgmix->get_mixing_beta(), hamilt_lcao, this->inp_->nspin, gamma_only_local);

    // mohan add 2025-11: push DFT+U energy from Plus_U_Base to ElecState.
    // Covers both dft_plus_u==1 (new method, energy accumulated by DFTU_onsite::contributeHR
    // via cal_pot_onsite) and dft_plus_u==2 (old method, energy from cal_energy_correction).
    if (this->inp_->dft_plus_u)
    {
        this->pelec->set_dftu_energy(this->dftu_->get_energy());
    }

    // 3) for DeePKS, update the density matrix and energy corrections
    this->deepks.delta_e(ucell, this->kv, this->orb_, this->pv, this->gd, dm_vec, this->pelec->f_en, *this->inp_);

    // 4) for DeltaSpin, calculate atomic magnetic moments
    cal_mi_lcao_wrapper<TK>(iter, *this->inp_);
    if (this->inp_->sc_mag_switch)
    {
        spinconstrain::SpinConstrain<TK> &sc = spinconstrain::SpinConstrain<TK>::getScInstance();
        const double escon = sc.cal_escon();
        this->pelec->set_spin_constrain_energy(escon);
    }

    // 5) call iter_finish() of ESolver_KS, where the band gap is calculated,
    // eig and occ are printed, magnetization is calculated,
    // charge mixing is performed, potential is updated,
    // Harris-Foulkes and Kohn-Sham energies are computed, and meta-GGA terms,
    // JSON output and density restart files are handled
    ESolver_KS::iter_finish(ucell, istep, iter, conv_esolver);
#ifdef __MLALGO
    const bool sample_checkpoint =
        (exx_outer_step >= 0 || !conv_esolver) &&
        LCAO_deepks_io::is_sample_due(electronic_step, exx_outer_step, conv_esolver, frequency_elec, frequency_exx);
    if (sample_checkpoint)
    {
        this->deepks.ld.pair_dm.dm->cal_dmr(-1);
        {
            const XC_Functional::ScopedType selection(this->kinetic_density_functional_);
            // Keep rho and tau on the same normalization as the sampled DM.
            const bool skip_normalization = true;
            LCAO_domain::dm2rho(
                this->deepks.ld.pair_dm.dm->get_dmr_vec(), this->inp_->nspin, &this->chr_pair_, this->inp_->nelec,
                ucell.omega, skip_normalization);
        }
        module_charge::symmetrize_rho(this->inp_->nspin, this->chr_pair_, this->pw_rho, ucell.symm);
    }
#endif

    // 6) overwrite occ_mat.txt with the latest occupation matrix and the
    // actual charge-density residual; ESolver_KS::iter_finish() above has
    // computed drho for this electronic step.
    const DFTU_BASE::OccmatStepInfo occmat_step{istep, iter, this->scf_thr, this->drho};
    const DFTU_BASE::OccmatSocLayout occmat_soc_layout = DFTU_BASE::lcao_soc_layout(this->inp_->dft_plus_u);
    DFTU_BASE::write_latest_occmat(*this->dftu_, ucell, global_out_dir, occmat_step, occmat_cfg, occmat_soc_layout);

    // append the current SCF-iteration section to occ_matg{#}.txt
    // LCAO computes the occupation matrix in every electronic iteration, so
    // the snapshot always carries a real matrix.
    DFTU_BASE::append_ion_step_snapshot(
        *this->dftu_, ucell, global_out_dir, occmat_step, conv_esolver, true, occmat_cfg, occmat_soc_layout);

    // 7) update grid-integration precision
    const bool precision_switched = this->gint_precision_controller_.update_after_iteration(this->drho, this->scf_thr);
    this->gint_info_->set_exec_precision(this->gint_precision_controller_.current_precision());
    if (precision_switched)
    {
        GlobalV::ofs_running << "\n >> Gint precision switched: fp32 -> fp64 (drho = " << this->drho << ")"
                             << std::endl;
        std::cout << " >> NOTICE: Gint grid-integration precision switched from fp32 to fp64" << std::endl;
    }

    // 8) mix the density matrix after a mixing restart when mixing_dmr is enabled,
    // except at convergence or the maximum iteration count.
    if (iter != iter_limit && !conv_esolver)
    {
        if (this->inp_->mixing_restart > 0 && this->p_chgmix->mixing_restart_count > 0 && this->inp_->mixing_dmr)
        {
            // Extract the contiguous per-spin DMR buffers expected by the
            // stateless mixing kernel.
            const std::vector<hamilt::HContainer<double> *> &dmr_containers = this->dmat.dm->get_dmr_vec();
            const std::vector<std::vector<double>> &dmr_save = this->dmat.dm->get_dmr_save();
            std::vector<double *> dmr_out;
            std::vector<const double *> dmr_in;
            for (std::size_t is = 0; is < dmr_containers.size(); ++is)
            {
                dmr_out.push_back(dmr_containers[is]->get_wrapper());
                dmr_in.push_back(dmr_save[is].data());
            }
            module_charge::mix_dmr(
                dmr_out, dmr_in, dmr_containers[0]->get_nnr(), this->p_chgmix->get_mixing(),
                this->p_chgmix->get_dmr_mdata(), this->p_chgmix->get_mixing_config());
        }
    }

    // 9) evaluate the two XC Hamiltonians and energies at the sampled density
#ifdef __MLALGO
    if (sample_checkpoint)
    {
        const std::vector<double> cutoffs = this->orb_.cutoffs();
        for (int side = 0; side < 2; ++side)
        {
            this->deepks.ld.pair_hr[side].reset(new hamilt::HContainer<double>(&this->pv));
            hamilt::HContainer<double> *hr = this->deepks.ld.pair_hr[side].get();
            const XC_Functional::ScopedType selection(this->functionals_[side]);
#ifdef __EXX
            this->pair_exx_[side].set_xc_parameters();
#endif
            this->pelec_pair_->pot->update_from_charge(&this->chr_pair_, &ucell);
            if (std::is_same<TK, double>::value)
            {
                hr->fix_gamma();
            }
            hamilt::Veff<hamilt::OperatorLCAO<TK, double>> xc_operator(
                nullptr, this->kv.kvec_d, this->pelec_pair_->pot, hr, &ucell, cutoffs, &this->gd, this->inp_->nspin);
            this->deepks.ld.pair_energy[side] = this->pelec_pair_->f_en.etxc - this->pelec_pair_->f_en.etxcc;
#ifdef __EXX
            this->deepks.ld.pair_energy[side] += this->pair_exx_[side].evaluate(
                *this->deepks.ld.pair_dm.dm, ucell, this->kv, this->pv, this->inp_->nspin, *hr);
#endif
            xc_operator.contributeHR();
        }
    }
#endif

    ModuleIO::ctrl_iter_lcao<TK, TR>(
        ucell, *this->inp_, this->kv, this->pelec, *this->dmat.dm, this->pv, this->gd, this->psi, this->chr,
        this->p_chgmix, hamilt_lcao, this->orb_, this->deepks, this->exx_nao, this->exx_info_, iter, istep,
        conv_esolver, this->scf_ene_thr);
    this->scf_nmax_flag = this->scf_nmax_flag || (!conv_esolver && iter >= iter_limit);
#ifdef __MLALGO
    // A precision switch requires rebuilding the sampled density in double precision.
    if (!conv_esolver || precision_switched)
    {
        this->deepks.ld.pair_hr[0].reset();
        this->deepks.ld.pair_hr[1].reset();
    }
#endif
    ModuleBase::timer::end("ESolver_DoubleXC", "iter_finish");
}

template <typename TK, typename TR>
void ESolver_DoubleXC<TK, TR>::after_scf(UnitCell &ucell, const int istep, const bool conv_esolver)
{
    ModuleBase::TITLE("ESolver_DoubleXC", "after_scf");
    ModuleBase::timer::start("ESolver_DoubleXC", "after_scf");

    // 1) retain occupations and eigenvalues for force/stress
#ifdef __MLALGO
    if (this->inp_->cal_force || this->inp_->cal_stress)
    {
        this->pelec_pair_->ekb = this->pelec->ekb;
        this->pelec_pair_->wg = this->pelec->wg;
    }

    // 2) reuse the paired Hamiltonians and energies if the final step was sampled
    if (!this->deepks.ld.pair_hr[0] || !this->deepks.ld.pair_hr[1])
    {
        this->deepks.ld.pair_dm.dm->get_dmk_vec() = this->dmat.dm->get_dmk_vec();
        this->deepks.ld.pair_dm.dm->cal_dmr(-1);
        {
            const XC_Functional::ScopedType selection(this->kinetic_density_functional_);
            // Keep rho and tau on the same normalization as the sampled DM.
            const bool skip_normalization = true;
            LCAO_domain::dm2rho(
                this->deepks.ld.pair_dm.dm->get_dmr_vec(), this->inp_->nspin, &this->chr_pair_, this->inp_->nelec,
                ucell.omega, skip_normalization);
        }
        module_charge::symmetrize_rho(this->inp_->nspin, this->chr_pair_, this->pw_rho, ucell.symm);

        const std::vector<double> cutoffs = this->orb_.cutoffs();
        for (int side = 0; side < 2; ++side)
        {
            this->deepks.ld.pair_hr[side].reset(new hamilt::HContainer<double>(&this->pv));
            hamilt::HContainer<double> *hr = this->deepks.ld.pair_hr[side].get();
            const XC_Functional::ScopedType selection(this->functionals_[side]);
#ifdef __EXX
            this->pair_exx_[side].set_xc_parameters();
#endif
            this->pelec_pair_->pot->update_from_charge(&this->chr_pair_, &ucell);
            if (std::is_same<TK, double>::value)
            {
                hr->fix_gamma();
            }
            hamilt::Veff<hamilt::OperatorLCAO<TK, double>> xc_operator(
                nullptr, this->kv.kvec_d, this->pelec_pair_->pot, hr, &ucell, cutoffs, &this->gd, this->inp_->nspin);
            this->deepks.ld.pair_energy[side] = this->pelec_pair_->f_en.etxc - this->pelec_pair_->f_en.etxcc;
#ifdef __EXX
            this->deepks.ld.pair_energy[side] += this->pair_exx_[side].evaluate(
                *this->deepks.ld.pair_dm.dm, ucell, this->kv, this->pv, this->inp_->nspin, *hr);
#endif
            xc_operator.contributeHR();
        }
    }
#endif

    this->istep_ = istep;

    hamilt::HamiltLCAO<TK, TR> *hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<TK, TR> *>(this->p_hamilt);

    if (!hamilt_lcao)
    {
        ModuleBase::WARNING_QUIT("ESolver_DoubleXC::after_scf", "p_hamilt does not exist");
    }

    // 3) calculate the kinetic energy density for ELF output if requested
    if (!this->inp_->deepks_pair_fixed_dm && this->inp_->out_elf[0] > 0)
    {
        LCAO_domain::dm2tau(this->dmat.dm->get_dmr_vec(), this->inp_->nspin, this->pelec->charge);
    }

    //! 4) call after_scf() of ESolver_KS
    if (!this->inp_->deepks_pair_fixed_dm)
    {
        ESolver_KS::after_scf(ucell, istep, conv_esolver);
    }

    // 5) write LCAO output using the ionic step and release paired Hamiltonians.
    const bool is_final_step =
        this->inp_->deepks_pair_fixed_dm || (ucell.last_ion_step && this->final_electronic_step_);
    ModuleIO::ctrl_scf_lcao<TK, TR>(
        ucell, *this->inp_, this->kv, this->pelec, this->dmat.dm, this->pv, this->gd, this->psi, hamilt_lcao,
        *this->dftu_, this->two_center_bundle_, this->orb_, this->pw_wfc, this->pw_rho, this->pw_big, this->sf,
        this->pw_rhod, this->locpp.vloc, this->solvent, this->rdmft_solver, this->deepks, this->exx_nao,
        this->exx_info_, conv_esolver, this->scf_nmax_flag, is_final_step, istep, GlobalV::ofs_running);
#ifdef __MLALGO
    this->deepks.ld.pair_hr[0].reset();
    this->deepks.ld.pair_hr[1].reset();
#endif

    //! 6) Clean up the adjacency records in RA when forces and stress are not needed
    if (!this->inp_->cal_force && !this->inp_->cal_stress)
    {
        this->RA.delete_grid();
    }

    ModuleBase::timer::end("ESolver_DoubleXC", "after_scf");
}

template <typename TK, typename TR>
void ESolver_DoubleXC<TK, TR>::cal_force(BaseCell &basecell, ModuleBase::matrix &force)
{
    ModuleBase::TITLE("ESolver_DoubleXC", "cal_force");
    ModuleBase::timer::start("ESolver_DoubleXC", "cal_force");
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    // 1) evaluate force/stress for the two functionals at the converged electronic state
#ifdef __MLALGO
    if (this->conv_esolver)
    {
        std::vector<ModuleBase::matrix> forces(2);
        std::vector<ModuleBase::matrix> stresses(2);
        const FSCalcConfig cfg{this->inp_->nspin, this->inp_->nbands, this->inp_->t_in_h, this->inp_->sc_mag_switch,
            this->inp_->device, PARAM.globalv.domag, PARAM.globalv.domag_z, this->inp_->gga_grad,
            PARAM.globalv.gamma_only_pw, this->inp_->imp_sol};
        for (int side = 0; side < 2; ++side)
        {
            const XC_Functional::ScopedType selection(this->functionals_[side]);
#ifdef __EXX
            this->pair_exx_[side].set_xc_parameters();
#endif
            this->pelec_pair_->pot->update_from_charge(&this->chr_pair_, &ucell);
            Force_Stress_LCAO<TK> calculator(this->RA, ucell.nat);
            const vdw::VdwResult *vdw_result = this->get_vdw_result();
#ifdef __EXX
            Exx_NAO<TK> &side_exx = this->pair_exx_[side].evaluator;
            const Exx_Info &side_info = this->pair_exx_[side].info;
#else
            Exx_NAO<TK> &side_exx = this->exx_nao;
            const Exx_Info &side_info = this->exx_info_;
#endif
            calculator.getForceStress(
                ucell, vdw_result, this->inp_->cal_force, this->inp_->cal_stress, this->gd, this->pv,
                *this->basis_index_, this->pelec_pair_.get(), this->deepks.ld.pair_dm, this->psi,
                this->two_center_bundle_, this->orb_, forces[side], stresses[side], this->locpp, this->sf, this->kv,
                this->pw_rho, this->solvent, *this->dftu_, this->deepks, side_exx, &ucell.symm, side_info, cfg, nullptr,
                nullptr);
        }
        if (this->inp_->cal_force)
        {
            this->deepks.ld.fs_labels.force.swap(forces);
        }
        if (this->inp_->cal_stress)
        {
            this->deepks.ld.fs_labels.stress.swap(stresses);
        }
    }
#endif
    // 2) calculate the main force/stress and write the labels
    ESolver_KS_LCAO<TK, TR>::cal_force(ucell, force);
#ifdef __MLALGO
    // 3) clear the force/stress label buffers
    this->deepks.ld.fs_labels = DeePKSForceStressLabels();
#endif
    ModuleBase::timer::end("ESolver_DoubleXC", "cal_force");
}

template class ESolver_DoubleXC<double, double>;
template class ESolver_DoubleXC<std::complex<double>, double>;
template class ESolver_DoubleXC<std::complex<double>, std::complex<double>>;
} // namespace ModuleESolver
