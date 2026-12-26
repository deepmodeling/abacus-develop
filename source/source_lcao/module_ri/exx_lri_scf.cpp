#include "exx_lri_interface.h"
#ifdef __CUDA
#include "ri_rs/gamma_exchange.h"
#endif

#include "source_base/formatter.h"
#include "source_base/tool_quit.h"
#include "source_estate/elecstate_lcao.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_hs/restart_exx_csr.h"
#include "source_io/module_parameter/parameter.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <sys/time.h>

ExxLriScf::Step ExxLriScf::outer_step(std::size_t updates, std::size_t limit, int inner_iterations,
                                       double delta_ev, double energy_threshold_ev)
{
    // Only a completed exchange update can satisfy an outer criterion, even at the limit.
    if (updates > 0 && (inner_iterations == 1 || delta_ev < energy_threshold_ev))
    {
        return Step::Converged;
    }
    return updates >= limit ? Step::Limit : Step::Repeat;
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
void Exx_LRI_Interface<T, Tdata>::exx_hamilt2rho(elecstate::ElecState& elec, const Parallel_Orbitals& pv, const int iter)
{
    ModuleBase::TITLE("Exx_LRI_Interface","exx_hamilt2density");
    if (XC_Functional::get_func_type() == 4 || XC_Functional::get_func_type() == 5)
    {
        if (this->hexx_loaded_ && !this->restart_exx_
            && this->two_level_step == 0 && iter == 1)
        {
            // E_exx was read together with Hexx(R) from the CSR header. Convert it
            // back to the un-scaled value expected by Eexx (see set_exx below).
            this->exx_ptr->Eexx = this->eexx_loaded_ / this->info_global.hybrid_alpha;
        }
        bool cal_exx = this->info_global.cal_exx;
        double hybrid_alpha = this->info_global.hybrid_alpha;
        elec.set_exx(this->get_Eexx(), cal_exx, hybrid_alpha);
    }
    else
    {
        elec.f_en.exx = 0.;
    }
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
    const Input_para& input = PARAM.inp;
    const bool separate_loop = this->info_global.separate_loop;
    const bool hexx_timing = (this->two_level_step > 0 || istep > 0) && (!separate_loop || iter == 1);
    const bool hexx_freq = (input.out_freq_ion <= 0) || (istep % input.out_freq_ion == 0);
    if (input.out_mat_exx[0] && this->info_global.cal_exx && hexx_timing && hexx_freq)
    {
        ModuleIO::write_Hexxs_csr(PARAM.globalv.global_out_dir, ucell, this->get_Hexxs(), elec.f_en.exx,
                                  input.out_mat_exx[1], istep, input.out_app_flag, pv);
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
            ucell,
            hamilt,
            *dm,
            kv,
            pv,
            input.nspin,
            iter,
            istep,
            elec.f_en.etot,
            scf_ene_thr, elec.pot->td_field_manager());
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

#ifdef __CUDA
        // Only the final hybrid occupations diagnose metallicity reliably.
        if (conv_esolver && ri_rs && ri_rs->linear)
            ri_rs->linear->layout.check_occupations(elec.wg, kv.wk);
#endif

        // On the first hybrid step, rebuild v_eff to remove the previous
        // GGA exchange before adding Hexx. Refresh vnew and descf together
        // for force_scc, even when the second loop converges immediately.
        if (step == ExxLriScf::Step::Repeat && two_level_step_before == 0 && this->two_level_step == 1)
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
    // Keep the energy paired with Hexxs until the next electronic update.
    // no separate_loop case
    if (!this->info_global.separate_loop)
    {
        this->hybrid_step_ = 1;

        // Switch to updating exchange at every iteration after the first SCF.
        if (this->two_level_step || istep > 0)
        {
            this->restart_exx_ = true;
            return ExxLriScf::Step::Converged;
        }
        else
        {
            // update exx and redo scf
            XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func);
            std::cout << " Entering 2nd SCF, where EXX is updated" << std::endl;
            this->two_level_step++;
            return ExxLriScf::Step::Repeat;
        }
    }
    else
    { // has separate_loop case
        const double ediff = std::abs(etot - etot_last_outer_loop) * ModuleBase::Ry_to_eV;
        ExxLriScf::Step step = ExxLriScf::outer_step(two_level_step, hybrid_step_, iter, ediff, scf_ene_thr);
#ifdef __CUDA
        const bool converged = step == ExxLriScf::Step::Converged;
        if (ri_rs && ri_rs->linear && ri_rs->config.linear.mix_operator
            && ri_rs->linear->mixing.require_physical(converged, two_level_step, hybrid_step_))
        {
            step = two_level_step >= hybrid_step_ ? ExxLriScf::Step::Limit : ExxLriScf::Step::Repeat;
        }
#endif
        if (two_level_step)
            { std::cout << FmtCore::format(" deltaE (eV) from outer loop: %.8e \n", ediff); }
        if (step != ExxLriScf::Step::Repeat)
        {
            this->restart_exx_ = true;
            return step;
        }
        else
        {
            this->etot_last_outer_loop = etot;
            if (this->two_level_step == 0)
                { XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func); }

            std::cout << " Updating EXX " << std::flush;
            timeval t_start;       gettimeofday(&t_start, nullptr);

            // if init_wfc == "file", DM is calculated in the 1st iter of the 1st two-level step, so we mix it here
            const bool flag_restart = this->two_level_step == 0 && PARAM.inp.init_wfc != "file";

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

            timeval t_end;       gettimeofday(&t_end, nullptr);
            std::cout << "and rerun SCF\t"
                << std::setprecision(3) << std::scientific
                << (double)(t_end.tv_sec-t_start.tv_sec) + (double)(t_end.tv_usec-t_start.tv_usec)/1000000.0
                << std::defaultfloat << " (s)" << std::endl;
            return ExxLriScf::Step::Repeat;
        }
    }
}

template void Exx_LRI_Interface<double, double>::exx_hamilt2rho(
    elecstate::ElecState&, const Parallel_Orbitals&, int);
template void Exx_LRI_Interface<double, double>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<double>&, elecstate::ElecState&,
    module_dm::DensityMatrix<double, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template ExxLriScf::Step Exx_LRI_Interface<double, double>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<double>&, const module_dm::DensityMatrix<double, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);

template void Exx_LRI_Interface<double, std::complex<double>>::exx_hamilt2rho(
    elecstate::ElecState&, const Parallel_Orbitals&, int);
template void Exx_LRI_Interface<double, std::complex<double>>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<double>&, elecstate::ElecState&,
    module_dm::DensityMatrix<double, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template ExxLriScf::Step Exx_LRI_Interface<double, std::complex<double>>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<double>&, const module_dm::DensityMatrix<double, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);

template void Exx_LRI_Interface<std::complex<double>, double>::exx_hamilt2rho(
    elecstate::ElecState&, const Parallel_Orbitals&, int);
template void Exx_LRI_Interface<std::complex<double>, double>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<std::complex<double>>&, elecstate::ElecState&,
    module_dm::DensityMatrix<std::complex<double>, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template ExxLriScf::Step Exx_LRI_Interface<std::complex<double>, double>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<std::complex<double>>&, const module_dm::DensityMatrix<std::complex<double>, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);

template void Exx_LRI_Interface<std::complex<double>, std::complex<double>>::exx_hamilt2rho(
    elecstate::ElecState&, const Parallel_Orbitals&, int);
template void Exx_LRI_Interface<std::complex<double>, std::complex<double>>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<std::complex<double>>&, elecstate::ElecState&,
    module_dm::DensityMatrix<std::complex<double>, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template ExxLriScf::Step Exx_LRI_Interface<std::complex<double>, std::complex<double>>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<std::complex<double>>&, const module_dm::DensityMatrix<std::complex<double>, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);
