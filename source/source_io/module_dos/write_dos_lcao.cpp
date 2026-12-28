#include "write_dos_lcao.h"
#include "cal_dos.h"
#include "cal_pdos_gamma.h"
#include "cal_pdos_multik.h"
#include "write_dos.h"
#include "write_pdos_text.h"
#include "source_base/global_variable.h"
#include "source_base/parallel_common.h"
#include "source_base/tool_quit.h"
#include "source_io/module_output/write_notice.h"

#include <exception>
#include <fstream>
#include <sstream>

namespace ModuleIO
{


template <typename T>
void write_dos_lcao(
        const psi::Psi<T>* psi,
        hamilt::Hamilt<T>* p_ham,
        const Parallel_Orbitals &pv, 
        const UnitCell& ucell,
        const K_Vectors& kv,
        const int nbands,
        const elecstate::Efermi &energy_fermi,
        const ModuleBase::matrix& ekb,
        const ModuleBase::matrix& wg,
        const double& dos_edelta_ev,
        const double& dos_scale,
        const double& bcoeff,
        const int out_dos,
        const int out_app_flag,
        const int precision,
        const int istep,
        const int nspin,
        const int nlocal,
        const bool dos_setemax,
        const double dos_emax_ev,
        const bool dos_setemin,
        const double dos_emin_ev,
        const bool two_fermi,
        const int bndpar,
        const std::string& global_out_dir,
        std::ofstream &ofs_running)
{
    ModuleBase::TITLE("ModuleIO", "write_dos_lcao");
    
    const int nspin0 = (nspin == 2) ? 2 : 1;

    double emax = 0.0;
    double emin = 0.0;

    prepare_dos(ofs_running,
            energy_fermi,
            ekb,
            kv.get_nks(),
            nbands,
            dos_edelta_ev,
            dos_scale,
            emax,
            emin,
            dos_setemax,
            dos_emax_ev,
            dos_setemin,
            dos_emin_ev,
            two_fermi);

    write_dos_spectra(kv, ekb, wg, nbands, nspin, emin, emax,
                      dos_edelta_ev, bcoeff, out_dos, istep, out_app_flag,
                      precision, bndpar, global_out_dir, GlobalV::MY_RANK, ofs_running);

    // out_dos >= 1: always compute PDOS alongside DOS (LCAO only)
    const std::vector<ModuleBase::matrix> pdos = cal_pdos(psi,
            p_ham,
            pv,
            kv,
            nspin0,
            nbands,
            ekb,
            emax,
            emin,
            dos_edelta_ev,
            bcoeff,
            nlocal,
            nspin);

    std::string error;
    if (GlobalV::MY_RANK == 0)
    {
        if (out_dos == 2)
        {
            const std::string path = global_out_dir + "pdos.npy";
            try
            {
                write_pdos_npy(ucell, pdos, nspin, emin, dos_edelta_ev, path);
                ModuleIO::write_notice(ofs_running, "PDOS", path);
            }
            catch (const std::exception& e)
            {
                error = path + ": " + e.what();
            }
        }
        else
        {
            write_pdos_text(ucell, pdos.data(), nspin, nlocal, pdos.front().nc,
                            emin, dos_edelta_ev, global_out_dir, istep, out_app_flag, precision, ofs_running);
        }
    }
    if (out_dos == 2)
    {
        Parallel_Common::bcast_string(error);
        if (!error.empty()) { ModuleBase::WARNING_QUIT("write_dos_lcao", error); }
    }

    ofs_running << " #DOS CALCULATION ENDS#" << std::endl;

    return;
}


template void write_dos_lcao(
        const psi::Psi<double>* psi,
        hamilt::Hamilt<double>* p_ham,
        const Parallel_Orbitals &pv, 
        const UnitCell& ucell,
        const K_Vectors& kv,
        const int nbands,
        const elecstate::Efermi &energy_fermi,
        const ModuleBase::matrix& ekb,
        const ModuleBase::matrix& wg,
        const double& dos_edelta_ev,
        const double& dos_scale,
        const double& bcoeff,
        const int out_dos,
        const int out_app_flag,
        const int precision,
        const int istep,
        const int nspin,
        const int nlocal,
        const bool dos_setemax,
        const double dos_emax_ev,
        const bool dos_setemin,
        const double dos_emin_ev,
        const bool two_fermi,
        const int bndpar,
        const std::string& global_out_dir,
        std::ofstream &ofs_running);


template void write_dos_lcao(
        const psi::Psi<std::complex<double>>* psi,
        hamilt::Hamilt<std::complex<double>>* p_ham,
        const Parallel_Orbitals &pv, 
        const UnitCell& ucell,
        const K_Vectors& kv,
        const int nbands,
        const elecstate::Efermi &energy_fermi,
        const ModuleBase::matrix& ekb,
        const ModuleBase::matrix& wg,
        const double& dos_edelta_ev,
        const double& dos_scale,
        const double& bcoeff,
        const int out_dos,
        const int out_app_flag,
        const int precision,
        const int istep,
        const int nspin,
        const int nlocal,
        const bool dos_setemax,
        const double dos_emax_ev,
        const bool dos_setemin,
        const double dos_emin_ev,
        const bool two_fermi,
        const int bndpar,
        const std::string& global_out_dir,
        std::ofstream &ofs_running);

}
