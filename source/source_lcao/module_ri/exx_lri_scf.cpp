#include "exx_lri_scf.h"
#include "exx_lri_interface.h"
#include "source_base/formatter.h"
#include "source_base/timer_wrapper.h"
#include "source_base/tool_quit.h"
#include "source_cell/unitcell.h"
#include "source_estate/elecstate_lcao.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_hs/restart_exx_csr.h"
#include "source_io/module_parameter/parameter.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

ExxLriScf::Step ExxLriScf::outer_step(std::size_t outer_index, bool from_initial_dm, std::size_t limit,
                                     int inner_iterations, double delta_ev, double energy_threshold_ev)
{
    const std::size_t hybrid_steps = outer_index + (from_initial_dm ? 1 : 0);
    const bool density_converged = hybrid_steps > 0 && inner_iterations == 1;
    // Even with an initial DM, the first cycle has no previous energy to compare.
    const bool energy_converged = outer_index > 0 && delta_ev < energy_threshold_ev;
    if (density_converged || energy_converged)
    {
        return Step::Converged;
    }
    return hybrid_steps >= limit ? Step::Limit : Step::Repeat;
}

bool ExxLriScf::finish_step(Step step, int scf_nmax, int& iter)
{
    // Both LCAO solvers have already recorded the inner iteration. On failure
    // scf_loop increments iter before checking the bound, so 0 restarts at 1
    // and scf_nmax exits without another density or exchange update.
    if (step == Step::Repeat)
    {
        iter = 0;
    }
    else if (step == Step::Limit)
    {
        iter = scf_nmax;
    }
    return step == Step::Converged;
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::exx_iter_finish(const K_Vectors& kv,
        const UnitCell& ucell,
        hamilt::Hamilt<T>& hamilt,
        elecstate::ElecState& elec,
        module_dm::DensityMatrix<T,double>* dm, // mohan add 2025-11-04
        const Parallel_Orbitals& pv,
        Charge_Mixing& chgmix,
        const double& scf_ene_thr,
        int& iter,
        const int istep,
        bool& conv_esolver)
{
    ModuleBase::TITLE("Exx_LRI_Interface","exx_iter_finish");

    // Legacy restart timing: write Hexx(R) at the first electronic iteration of
    // every outer EXX step (not only at the end of the SCF), so a restart
    // snapshot is available while the calculation is running.
    const Input_para& inp = PARAM.inp;
    const bool separate_loop = this->info_global.separate_loop;
    const elecstate::TDFieldManager* field = elec.pot->td_field_manager();
    const bool from_initial_dm = istep == 0 && field == nullptr && this->exx_ptr->get_info_ri().has_initial_dm;
    const bool hexx_timing =
        (this->two_level_step > 0 || istep > 0 || from_initial_dm) && (!separate_loop || iter == 1);
    const bool hexx_freq = (inp.out_freq_ion <= 0) || (istep % inp.out_freq_ion == 0);
    if (inp.out_mat_exx[0] && this->info_global.cal_exx && hexx_timing && hexx_freq)
    {
        ModuleIO::write_Hexxs_csr(PARAM.globalv.global_out_dir, ucell, this->get_Hexxs(), elec.f_en.exx,
                                  inp.out_mat_exx[1], istep, inp.out_app_flag, pv);
    }

    if (this->info_global.cal_exx && conv_esolver)
    {
        // Kerker mixing does not work for the density matrix.
        // In the separate loop case, it can still work in the subsequent inner loops where Hexx(DM) is fixed.
        // In the non-separate loop case where Hexx(DM) is updated in every iteration of the 2nd loop, it should be
        // closed.
        if (!this->info_global.separate_loop)
        {
            chgmix.close_kerker_gg0();
        }
        // mohan update 2025-11-04
        this->dm_last_step = dm;
        const int two_level_step_before = this->two_level_step;
        const ExxLriScf::Step step = this->exx_after_converge(
            ucell, hamilt, *dm, kv, pv, inp.nspin, iter, istep, elec.f_en.etot, scf_ene_thr, field);
        if (step == ExxLriScf::Step::Limit)
        {
            const std::string warning = FmtCore::format(
                "EXX outer loop reached exx_hybrid_step = %zu without convergence. Last inner iterations = %d.",
                this->hybrid_step_, iter);
            std::cout << " " << warning << std::endl;
            ModuleBase::WARNING("Exx_LRI_Interface::exx_iter_finish", warning);
        }
        const int scf_nmax = chgmix.get_mixing_config().scf_nmax;
        conv_esolver = ExxLriScf::finish_step(step, scf_nmax, iter);

        // After semilocal preconvergence, exx_after_converge switches the XC functional (PBE->hybrid),
        // but v_eff was already set for this (converged) iteration under the OLD functional.
        // Without this refresh, the 1st iteration of the EXX loop builds H from the stale GGA v_eff
        // and then adds Hexx on top of it, double-counting exchange.
        // Usually only that one iteration is affected and the loop washes it out;
        // but when the 2nd loop converges immediately (density already exact, e.g. a minimal basis fixed by symmetry)
        // the polluted H is the final one -- it gets diagonalized and written out by out_mat_hs.
        // cal_converged() is used rather than a bare update_from_charge() so that vnew (used
        // by force_scc) and descf stay consistent with the refreshed v_eff.
        if (step == ExxLriScf::Step::Repeat && !from_initial_dm && two_level_step_before == 0 && this->two_level_step == 1)
        {
            elec.cal_converged();
        }
    }
}

template<typename T, typename Tdata>
ExxLriScf::Step Exx_LRI_Interface<T, Tdata>::exx_after_converge(
    const UnitCell& ucell,
    hamilt::Hamilt<T>& hamilt,
    const module_dm::DensityMatrix<T, double>& dm,
    const K_Vectors& kv,
    const Parallel_Orbitals& pv,
    const int& nspin,
    const int iter,
    const int& istep,
    const double& etot,
    const double& scf_ene_thr,
    const elecstate::TDFieldManager* field)
{   // only called if (this->info_global.cal_exx)
    ModuleBase::TITLE("Exx_LRI_Interface","exx_after_converge");

    const bool has_initial_dm = this->exx_ptr->get_info_ri().has_initial_dm;
    const bool from_initial_dm = istep == 0 && field == nullptr && has_initial_dm;
    const bool has_hybrid_step = this->two_level_step > 0 || from_initial_dm;
    if (!this->info_global.separate_loop)
    {
        this->hybrid_step_ = 1;
        if (has_hybrid_step || istep > 0)
        {
            this->restart_exx_ = true;
            return ExxLriScf::Step::Converged;
        }
        else
        {
            // Run the second SCF with Hexx updated at every electronic step.
            XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func);
            std::cout << " Entering 2nd SCF, where EXX is updated" << std::endl;
            this->two_level_step++;
            return ExxLriScf::Step::Repeat;
        }
    }
    else
    {
        double ediff = 0.0;
        if (this->two_level_step > 0)
        {
            ediff = std::abs(etot - etot_last_outer_loop) * ModuleBase::Ry_to_eV;
            std::cout << FmtCore::format(" deltaE (eV) from outer loop: %.8e \n", ediff);
        }
        const ExxLriScf::Step step =
            ExxLriScf::outer_step(two_level_step, from_initial_dm, hybrid_step_, iter, ediff, scf_ene_thr);
        if (step != ExxLriScf::Step::Repeat)
        {
            this->restart_exx_ = true;
            return step;
        }
        else
        {
            this->etot_last_outer_loop = etot;
            // Switch to the hybrid functional after semilocal preconvergence.
            if (!has_hybrid_step)
            {
                XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func);
            }

            std::cout << " Updating EXX " << std::flush;
            const ModuleBase::TimePoint start = ModuleBase::get_time();

            // Keep the mixing history initialized from the input DM(k) or wavefunctions.
            const bool flag_restart = this->two_level_step == 0 && !has_initial_dm;

            const ModuleBase::Vector3<double>* source_A = nullptr;
            if (field != nullptr && field->gauge() == 2)
            {
                source_A = &field->A_right_ha();
            }
            const bool mix_density = true;
            const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>> Ds =
                this->prepare_exx_density(dm.get_dmk_vec(), ucell, kv, pv, nspin, flag_restart, source_A, mix_density);
            if(this->exx_spacegroup_symmetry && this->exx_ptr->info.exx_symmetry_realspace)
                { this->cal_exx_elec(Ds, ucell, pv, &this->symrot_); }
            else
                { this->cal_exx_elec(Ds, ucell, pv); }    // restore DM but not Hexx

            this->two_level_step++;

            const ModuleBase::TimePoint end = ModuleBase::get_time();
            std::cout << "and rerun SCF\t"
                << std::setprecision(3) << std::scientific
                << ModuleBase::get_duration(start, end)
                << std::defaultfloat << " (s)" << std::endl;
            return ExxLriScf::Step::Repeat;
        }
    }
}

template void Exx_LRI_Interface<double, double>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<double>&, elecstate::ElecState&,
    module_dm::DensityMatrix<double, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template ExxLriScf::Step Exx_LRI_Interface<double, double>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<double>&, const module_dm::DensityMatrix<double, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);
template void Exx_LRI_Interface<std::complex<double>, double>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<std::complex<double>>&, elecstate::ElecState&,
    module_dm::DensityMatrix<std::complex<double>, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template ExxLriScf::Step Exx_LRI_Interface<std::complex<double>, double>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<std::complex<double>>&, const module_dm::DensityMatrix<std::complex<double>, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);
template void Exx_LRI_Interface<std::complex<double>, std::complex<double>>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<std::complex<double>>&, elecstate::ElecState&,
    module_dm::DensityMatrix<std::complex<double>, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template ExxLriScf::Step Exx_LRI_Interface<std::complex<double>, std::complex<double>>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<std::complex<double>>&, const module_dm::DensityMatrix<std::complex<double>, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);
template void Exx_LRI_Interface<double, std::complex<double>>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<double>&, elecstate::ElecState&,
    module_dm::DensityMatrix<double, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template ExxLriScf::Step Exx_LRI_Interface<double, std::complex<double>>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<double>&, const module_dm::DensityMatrix<double, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);
