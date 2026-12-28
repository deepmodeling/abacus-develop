#include "write_dos_pw.h"
#include "cal_dos.h"
#include "source_base/parallel_reduce.h"

void ModuleIO::write_dos_pw(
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
        std::ofstream& ofs_running)
{
    ModuleBase::TITLE("ModuleIO", "write_dos_pw");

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

    for (int is = 0; is < nspin0; ++is)
    {
        // DOS_ispin contains not smoothed dos
        // unified naming with the LCAO DOS/PDOS output: doss{spin}g{geom}.txt
        std::stringstream ss;
        ss << global_out_dir << "doss" << is + 1;

        // Modes 0 and 1 reuse the fixed name (mode 0 overwrites, mode 1 appends
        // a new DOS block per written step); only mode 2 keeps the g{N} suffix.
        if(istep_in>=0 && out_app_flag==2)
        {
            ss << "g" << istep_in+1;
        }

        ss << ".txt";

        ModuleBase::GlobalFunc::OUT(ofs_running, "DOS file", ss.str());

        ModuleIO::cal_dos(is,
                ss.str(),
                dos_edelta_ev,
                emax,
                emin,
                bcoeff,
                kv.get_nks(),
                kv.get_nkstot(),
                kv.wk,
                kv.isk,
                nbands,
                ekb,
                wg,
                istep_in,
                out_app_flag,
                precision,
                bndpar,
                kv.para_k.kpar,
                nullptr);
    }


    ofs_running << " #DOS CALCULATION ENDS# " << std::endl;
}
