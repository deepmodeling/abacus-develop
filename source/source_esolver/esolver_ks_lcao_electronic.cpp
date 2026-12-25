#include "esolver_ks_lcao.h"

#include "source_base/tool_quit.h"
#include "source_estate/module_charge/chg_routine.h"
#include "source_estate/module_charge/chg_dmr.h"
#include "source_estate/module_dm/dm_routine.h"
#include "source_hamilt/hamilt_hs_adapter.h"
#include "source_lcao/hamilt_lcao.h"
#include "source_lcao/module_deltaspin/deltaspin_lcao.h"
#include "source_lcao/module_deltaspin/spin_constrain.h"
#include "source_lcao/setup_dftu_lcao.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_pw/module_pwdft/dftu_base_io.h"
#include "source_io/module_ctrl/ctrl_iter_lcao.h"

#include <cmath>
#ifdef __EXX
#include "../source_lcao/module_ri/exx_lri_interface.h"
#endif

namespace ModuleESolver
{

namespace
{
#ifdef __EXX
template <typename TK, typename Tdata>
void check_exx_loop(
    const Exx_LRI_Interface<TK, Tdata> &exx,
    const double total_energy_ry,
    const int iter,
    const double scf_ene_thr)
{
    const double delta_ry = total_energy_ry - exx.etot_last_outer_loop;
    const double ediff = std::abs(delta_ry) * ModuleBase::Ry_to_eV;
    if (exx.two_level_step == 0 || (iter != 1 && !(ediff < scf_ene_thr)))
    {
        ModuleBase::WARNING_QUIT(
            "ESolver_KS_LCAO", "constant-potential EXX outer loop did not converge; increase exx_hybrid_step");
    }
}
#endif

} // namespace

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::iter_finish(
    UnitCell &ucell,
    const int istep,
    int &iter,
    bool &conv_esolver)
{
    ModuleBase::TITLE("ESolver_KS_LCAO", "iter_finish");

    hamilt::HamiltLCAO<TK, TR>* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<TK, TR> *>(this->p_hamilt);

    if (!hamilt_lcao)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_LCAO::iter_finish", "p_hamilt does not exist");
    }

    const std::vector<std::vector<TK>> &dm_vec = this->dmat.dm->get_dmk_vec();

    // 1) calculate the local occupation number matrix and energy correction in DFT+U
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

    // 2) for DeePKS, update the density matrix and energy corrections
    this->deepks.delta_e(ucell, this->kv, this->orb_, this->pv, this->gd, dm_vec, this->pelec->f_en, *this->inp_);

    // 3) for DeltaSpin, calculate atomic magnetic moments
    cal_mi_lcao_wrapper<TK>(iter, *this->inp_);
    if (this->inp_->sc_mag_switch)
    {
        spinconstrain::SpinConstrain<TK>& sc = spinconstrain::SpinConstrain<TK>::getScInstance();
        const double escon = sc.cal_escon();
        this->pelec->set_spin_constrain_energy(escon);
    }

    // call iter_finish() of ESolver_KS, where the band gap is calculated,
    // eig and occ are printed, magnetization is calculated,
    // charge mixing is performed, potential is updated,
    // Harris-Foulkes and Kohn-Sham energies are computed, and meta-GGA terms,
    // JSON output and density restart files are handled
    ESolver_KS::iter_finish(ucell, istep, iter, conv_esolver);

#ifdef __EXX
    if (this->electronic_step_ && conv_esolver && exx_info_.info_global.cal_exx && exx_info_.info_global.separate_loop)
    {
        if (exx_info_.info_ri.real_number)
        {
            check_exx_loop(*this->exx_nao.exd, this->pelec->f_en.etot, iter, this->scf_ene_thr);
        }
        else
        {
            check_exx_loop(*this->exx_nao.exc, this->pelec->f_en.etot, iter, this->scf_ene_thr);
        }
    }
#endif

    // overwrite occ_mat.txt with the latest occupation matrix and the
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

    const bool precision_switched = this->gint_precision_controller_.update_after_iteration(this->drho, this->scf_thr);
    this->gint_info_->set_exec_precision(this->gint_precision_controller_.current_precision());
    if (precision_switched)
    {
        GlobalV::ofs_running << "\n >> Gint precision switched: fp32 -> fp64 (drho = " << this->drho << ")"
                             << std::endl;
        std::cout << " >> NOTICE: Gint grid-integration precision switched from fp32 to fp64" << std::endl;
    }

    // Mix the density matrix after a mixing restart when mixing_dmr is enabled,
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

    // control the output related to the finished iteration
    ModuleIO::ctrl_iter_lcao<TK, TR>(
        ucell, *this->inp_, this->kv, this->pelec, *this->dmat.dm, this->pv, this->gd, this->psi, this->chr,
        this->p_chgmix, hamilt_lcao, this->orb_, this->deepks, this->exx_nao, this->exx_info_, iter, istep,
        conv_esolver, this->scf_ene_thr);
}

template void ESolver_KS_LCAO<double, double>::iter_finish(
    UnitCell&, int, int&, bool&);
template void ESolver_KS_LCAO<std::complex<double>, double>::iter_finish(
    UnitCell&, int, int&, bool&);
template void ESolver_KS_LCAO<std::complex<double>, std::complex<double>>::iter_finish(
    UnitCell&, int, int&, bool&);

} // namespace ModuleESolver
