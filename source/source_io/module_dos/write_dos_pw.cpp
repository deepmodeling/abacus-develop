#include "write_dos_pw.h"
#include "cal_dos.h"
#include "write_dos.h"

ModuleIO::DosEnergyGrid ModuleIO::write_dos_pw(
        const UnitCell& ucell,
        const ModuleBase::matrix& ekb,
        const ModuleBase::matrix& wg,
        const K_Vectors& kv,
        const int nbands,
        const int istep_in,
        const elecstate::Efermi &energy_fermi,
        const double& dos_edelta_ev,
        const double& dos_scale,
        const double& bcoeff,
        const int nspin,
        const int out_dos,
        const bool dos_setemax,
        const double dos_emax_ev,
        const bool dos_setemin,
        const double dos_emin_ev,
        const bool two_fermi,
        const int out_app_flag,
        const int precision,
        const int bndpar,
        const std::string& global_out_dir,
        const int rank,
        std::ofstream& ofs_running)
{
    ModuleBase::TITLE("ModuleIO", "write_dos_pw");

    double emax = 0.0;
    double emin = 0.0;

    const DosEnergyGrid grid = prepare_dos(ofs_running,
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
                      dos_edelta_ev, bcoeff, out_dos, istep_in, out_app_flag,
                      precision, bndpar, global_out_dir, rank, ofs_running);

    ofs_running << " #DOS CALCULATION ENDS# " << std::endl;
    return grid;
}
