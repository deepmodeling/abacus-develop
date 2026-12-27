#include "exx_lri_scf.h"
#include "exx_lri_interface.h"
#include "source_base/formatter.h"
#include "source_base/tool_title.h"
#include "source_cell/unitcell.h"
#include "source_estate/elecstate_lcao.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_hs/restart_exx_csr.h"
#include "source_io/module_parameter/parameter.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <sys/time.h>

template <typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::exx_iter_finish(const K_Vectors& kv,
                                                 const UnitCell& ucell,
                                                 hamilt::Hamilt<T>& hamilt,
                                                 elecstate::ElecState& elec,
                                                 module_dm::DensityMatrix<T, double>* dm,
                                                 const Parallel_Orbitals& pv,
                                                 Charge_Mixing& chgmix,
                                                 const double& scf_ene_thr,
                                                 int& iter,
                                                 const int istep,
                                                 bool& conv_esolver)
{
    ModuleBase::TITLE("Exx_LRI_Interface", "exx_iter_finish");

    // Write the restart snapshot on the first inner iteration of each separate EXX step.
    const Input_para& inp = PARAM.inp;
    const bool separate_loop = this->info_global.separate_loop;
    const bool hexx_timing = (this->two_level_step > 0 || istep > 0) && (!separate_loop || iter == 1);
    const bool hexx_freq = (inp.out_freq_ion <= 0) || (istep % inp.out_freq_ion == 0);
    if (inp.out_mat_exx[0] && this->info_global.cal_exx && hexx_timing && hexx_freq)
    {
        ModuleIO::write_Hexxs_csr(PARAM.globalv.global_out_dir, ucell, this->get_Hexxs(), elec.f_en.exx,
                                  inp.out_mat_exx[1], istep, inp.out_app_flag, pv);
    }

    if (this->info_global.cal_exx && conv_esolver)
    {
        // Kerker mixing is incompatible with updating the density matrix on every iteration.
        if (!separate_loop)
        {
            chgmix.close_kerker_gg0();
        }
        this->dm_last_step = dm;
        const int two_level_step_before = this->two_level_step;
        const elecstate::TDFieldManager* field = elec.pot->td_field_manager();
        conv_esolver = this->exx_after_converge(
            ucell, hamilt, *dm, kv, pv, inp.nspin, iter, istep, elec.f_en.etot, scf_ene_thr, field);

        // Rebuild v_eff after switching from GGA to hybrid exchange. Refresh vnew
        // and descf together for force_scc even if the second loop converges immediately.
        if (!conv_esolver && two_level_step_before == 0 && this->two_level_step == 1)
        {
            elec.cal_converged();
        }
    }
}

template <typename T, typename Tdata>
bool Exx_LRI_Interface<T, Tdata>::exx_after_converge(
    const UnitCell& ucell,
    hamilt::Hamilt<T>& hamilt,
    const module_dm::DensityMatrix<T, double>& dm,
    const K_Vectors& kv,
    const Parallel_Orbitals& pv,
    const int& nspin,
    int& iter,
    const int& istep,
    const double& etot,
    const double& scf_ene_thr,
    const elecstate::TDFieldManager* field)
{
    ModuleBase::TITLE("Exx_LRI_Interface", "exx_after_converge");

    if (!this->info_global.separate_loop)
    {
        this->hybrid_step_ = 1;
        // Switch to updating exchange on every iteration after the first SCF.
        if (!this->two_level_step && istep <= 0)
        {
            XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func);
            iter = 0;
            std::cout << " Entering 2nd SCF, where EXX is updated" << std::endl;
            this->two_level_step++;
            return false;
        }
    }
    else
    {
        const double ediff = std::abs(etot - etot_last_outer_loop) * ModuleBase::Ry_to_eV;
        if (two_level_step)
        {
            std::cout << FmtCore::format(" deltaE (eV) from outer loop: %.8e \n", ediff);
        }
        if (!ExxLriScf::outer_loop_finished(two_level_step, hybrid_step_, iter, ediff, scf_ene_thr))
        {
            this->etot_last_outer_loop = etot;
            if (this->two_level_step == 0)
            {
                XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func);
            }

            std::cout << " Updating EXX " << std::flush;
            timeval t_start;
            gettimeofday(&t_start, nullptr);

            // File-initialized wavefunctions already supplied a density on the first iteration.
            const bool flag_restart = this->two_level_step == 0 && PARAM.inp.init_wfc != "file";
            const ModuleBase::Vector3<double>* source_A = nullptr;
            if (field != nullptr && field->gauge() == 2)
            {
                source_A = &field->A_right_ha();
            }
            this->update_exx_from_density(dm, ucell, kv, pv, nspin, flag_restart, source_A);

            iter = 0;
            this->two_level_step++;

            timeval t_end;
            gettimeofday(&t_end, nullptr);
            std::cout << "and rerun SCF\t"
                      << std::setprecision(3) << std::scientific
                      << static_cast<double>(t_end.tv_sec - t_start.tv_sec)
                             + static_cast<double>(t_end.tv_usec - t_start.tv_usec) / 1000000.0
                      << std::defaultfloat << " (s)" << std::endl;
            return false;
        }
    }

    // Keep the energy paired with Hexxs until the next electronic update.
    this->restart_exx_ = true;
    return true;
}

template void Exx_LRI_Interface<double, double>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<double>&, elecstate::ElecState&,
    module_dm::DensityMatrix<double, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template bool Exx_LRI_Interface<double, double>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<double>&, const module_dm::DensityMatrix<double, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int&, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);
template void Exx_LRI_Interface<std::complex<double>, double>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<std::complex<double>>&, elecstate::ElecState&,
    module_dm::DensityMatrix<std::complex<double>, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template bool Exx_LRI_Interface<std::complex<double>, double>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<std::complex<double>>&, const module_dm::DensityMatrix<std::complex<double>, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int&, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);
template void Exx_LRI_Interface<std::complex<double>, std::complex<double>>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<std::complex<double>>&, elecstate::ElecState&,
    module_dm::DensityMatrix<std::complex<double>, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template bool Exx_LRI_Interface<std::complex<double>, std::complex<double>>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<std::complex<double>>&, const module_dm::DensityMatrix<std::complex<double>, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int&, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);
template void Exx_LRI_Interface<double, std::complex<double>>::exx_iter_finish(
    const K_Vectors&, const UnitCell&, hamilt::Hamilt<double>&, elecstate::ElecState&,
    module_dm::DensityMatrix<double, double>*, const Parallel_Orbitals&, Charge_Mixing&,
    const double&, int&, int, bool&);
template bool Exx_LRI_Interface<double, std::complex<double>>::exx_after_converge(
    const UnitCell&, hamilt::Hamilt<double>&, const module_dm::DensityMatrix<double, double>&,
    const K_Vectors&, const Parallel_Orbitals&, const int&, int&, const int&, const double&,
    const double&, const elecstate::TDFieldManager*);
