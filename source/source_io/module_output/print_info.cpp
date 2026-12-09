#include "print_info.h"

#include "source_base/global_variable.h"
#include "source_basis/module_pw/pw_basis_big.h" // use PW_Basis_Big
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_io/module_parameter/parameter.h"

namespace ModuleIO
{

void print_td_header(const int &totstep, std::ostream *out)
{
    const int display_step = totstep + 1;
    *out << " -------------------------------------------" << std::endl;
    *out << " STEP OF ELECTRON EVOLVE : " << display_step << std::endl;
    *out << " -------------------------------------------" << std::endl;
}

void print_parameters(const UnitCell &ucell, K_Vectors &kv, const Input_para &inp)
{
    ModuleBase::TITLE("ModuleIO", "print_parameters");

    if (inp.calculation == "scf" || inp.calculation == "relax" || inp.calculation == "cell-relax" ||
        inp.calculation == "nscf" || inp.calculation == "get_pchg" || inp.calculation == "get_wf" ||
        inp.calculation == "md")
    {
        std::cout << " ----------------------------------------------------------------" << std::endl;
        if (inp.calculation == "scf")
        {
            std::cout << " Self-consistent calculations for electrons" << std::endl;
        }
        else if (inp.calculation == "test")
        {
            std::cout << " Test run" << std::endl;
        }
        if (inp.calculation == "relax")
        {
            std::cout << " Ion relaxation calculations" << std::endl;
        }
        if (inp.calculation == "cell-relax")
        {
            std::cout << " Cell relaxation calculations" << std::endl;
        }
        if (inp.calculation == "md")
        {
            std::cout << " Molecular Dynamics simulations" << std::endl;

            std::cout << " ---------------------------------------------------------" << std::endl;

            constexpr int label_width = 26;
            const std::ios::fmtflags saved_flags = std::cout.flags();
            std::cout << std::left;
            if (PARAM.mdp.md_type == "fire")
            {
                std::cout << " " << std::setw(label_width) << "ENSEMBLE" << ": " << "FIRE" << std::endl;
            }
            else if (PARAM.mdp.md_type == "nve")
            {
                std::cout << " " << std::setw(label_width) << "ENSEMBLE" << ": " << "NVE" << std::endl;
            }
            else if (PARAM.mdp.md_type == "nvt")
            {
                std::cout << " " << std::setw(label_width) << "ENSEMBLE" << ": "
                          << "NVT    mode: " << PARAM.mdp.md_thermostat << std::endl;
            }
            else if (PARAM.mdp.md_type == "npt")
            {
                std::cout << " " << std::setw(label_width) << "ENSEMBLE" << ": "
                          << "NPT    mode: " << PARAM.mdp.md_pmode << std::endl;
            }
            else if (PARAM.mdp.md_type == "langevin")
            {
                std::cout << " " << std::setw(label_width) << "ENSEMBLE" << ": " << "Langevin" << std::endl;
            }
            else if (PARAM.mdp.md_type == "msst")
            {
                std::cout << " " << std::setw(label_width) << "ENSEMBLE" << ": " << "MSST" << std::endl;
            }

            if (inp.esolver_type == "tddft")
            {
                std::cout << " " << std::setw(label_width) << "MD time step (fs)" << ": " << inp.mdp.md_dt << std::endl;
                std::cout << " " << std::setw(label_width) << "Electronic time step (fs)" << ": " << inp.td_dt
                          << std::endl;
                std::cout << " " << std::setw(label_width) << "Electronic steps per MD" << ": " << inp.estep_per_md
                          << std::endl;
            }
            else
            {
                std::cout << " " << std::setw(label_width) << "Time interval (fs)" << ": " << PARAM.mdp.md_dt
                          << std::endl;
            }
            std::cout.flags(saved_flags);
        }
        std::cout << " ----------------------------------------------------------------" << std::endl;

        std::cout << " " << std::setw(8) << "SPIN" << std::setw(16) << "KPOINTS" << std::setw(12) << "PROCESSES"
                  << std::setw(14) << "THREADS/PROC" << std::setw(14) << "THREADS/TOTAL";

        const bool orbinfo =
            (inp.basis_type == "lcao" || inp.basis_type == "lcao_in_pw" ||
                (inp.basis_type == "pw" && inp.init_wfc.substr(0, 3) == "nao"));

        std::cout << std::endl;
        std::cout << " " << std::setw(8) << inp.nspin;

        if (PARAM.globalv.gamma_only_local)
        {
            std::cout << std::setw(16) << "Gamma";
        }
        else
        {
            const int nkstot = kv.get_nkstot();
            const int nkpoints_real = (inp.nspin == 2) ? (nkstot / 2) : nkstot;
            std::cout << std::setw(16) << nkpoints_real;
        }

        std::cout << std::setw(12) << GlobalV::NPROC << std::setw(14) << PARAM.globalv.nthread_per_proc << std::setw(14)
                  << PARAM.globalv.nthread_per_proc * GlobalV::NPROC;

        std::cout << std::endl;

        std::cout << " ----------------------------------------------------------------" << std::endl;
        if (inp.basis_type == "lcao")
        {
            std::cout << " Use Systematically Improvable Atomic bases" << std::endl;
        }
        else if (inp.basis_type == "lcao_in_pw")
        {
            std::cout << " Expand Atomic bases into plane waves" << std::endl;
        }
        else if (inp.basis_type == "pw")
        {
            std::cout << " Use plane wave basis" << std::endl;
        }
        std::cout << " ----------------------------------------------------------------" << std::endl;

        //----------------------------------
        // second part
        //----------------------------------
        if (orbinfo)
        {
            std::cout << " TOTAL NBASE" << " " << PARAM.globalv.nlocal << std::endl;
        }

        std::cout << " " << std::setw(8) << "ELEMENT";

        if (orbinfo)
        {
            std::cout << std::setw(16) << "ORBITALS";
            std::cout << std::setw(12) << "NBASE";
        }
        std::cout << std::setw(12) << "NATOM";

        std::cout << std::endl;

        const std::string spectrum = "spdfghi";
        for (int it = 0; it < ucell.ntype; ++it)
        {
            std::cout << " " << std::setw(8) << ucell.atoms[it].label;

            if (orbinfo)
            {
                std::stringstream orb;
                int norb = 0;

                for (int L = 0; L <= ucell.atoms[it].nwl; ++L) // pengfei Li 16-2-29
                {
                    norb += (2 * L + 1) * ucell.atoms[it].l_nchi[L];
                    orb << ucell.atoms[it].l_nchi[L];
                    orb << spectrum[L];
                }
                orb << "-" << ucell.atoms[it].Rcut << "au";

                std::cout << std::setw(16) << orb.str();
                std::cout << std::setw(12) << norb;
            }

            std::cout << std::setw(12) << ucell.atoms[it].na;
            std::cout << std::endl;
        }

        std::cout << " ----------------------------------------------------------------" << std::endl;
        std::cout << " Initial plane wave basis and FFT box" << std::endl;
        std::cout << " ----------------------------------------------------------------" << std::endl;
    }

    return;
}

void print_time(time_t &time_start, time_t &time_finish)
{
    // print out information before ABACUS ends
    std::cout << "\n START  Time  : " << ctime(&time_start);
    std::cout << " FINISH Time  : " << ctime(&time_finish);
    std::cout << " TOTAL  Time  : " << int(difftime(time_finish, time_start)) << std::endl;
    std::cout << " SEE INFORMATION IN : " << PARAM.globalv.global_out_dir << std::endl;

    GlobalV::ofs_running << "\n Start  Time  : " << ctime(&time_start);
    GlobalV::ofs_running << " Finish Time  : " << ctime(&time_finish);

    double total_time = difftime(time_finish, time_start);
    int hour = total_time / 3600;
    int mins = (total_time - 3600 * hour) / 60;
    int secs = total_time - 3600 * hour - 60 * mins;
    GlobalV::ofs_running << " Total  Time  : " << unsigned(hour) << " h " << unsigned(mins) << " mins "
                         << unsigned(secs) << " secs " << std::endl;
}

void print_rhofft(
    ModulePW::PW_Basis *pw_rhod,
    ModulePW::PW_Basis *pw_rho,
    ModulePW::PW_Basis_Big *pw_big,
    std::ofstream &ofs)
{
    const Input_para &inp = PARAM.inp;
    const bool double_grid = PARAM.globalv.double_grid;
    const bool explicit_grid = inp.nx * inp.ny * inp.nz > 0;
    constexpr int label_width = 26;
    const std::ios::fmtflags saved_flags = std::cout.flags();
    std::cout << std::left;
    std::cout << " " << std::setw(label_width) << "UNIFORM GRID DIM" << ": " << pw_rho->nx << " * " << pw_rho->ny
              << " * " << pw_rho->nz << std::endl;
    std::cout << " " << std::setw(label_width) << "UNIFORM GRID DIM (BIG)" << ": " << pw_big->nbx << " * "
              << pw_big->nby << " * " << pw_big->nbz << std::endl;
    if (double_grid)
    {
        std::cout << " " << std::setw(label_width) << "UNIFORM GRID (DENSE)" << ": " << pw_rhod->nx << " * "
                  << pw_rhod->ny << " * " << pw_rhod->nz << std::endl;
    }
    std::cout.flags(saved_flags);

    ofs << "\n\n";
    ofs << " >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>" << std::endl;
    ofs << " |                                                                    |" << std::endl;
    ofs << " |           #Setup Plane Waves of Charge/Potential#                  |" << std::endl;
    ofs << " |                                                                    |" << std::endl;
    ofs << " <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<" << std::endl;
    ofs << "\n";
    ofs << " SETUP PLANE WAVES FOR CHARGE/POTENTIAL" << std::endl;

    if (explicit_grid)
    {
        ofs << " FFT DIMENSIONS ARE FROM INPUT" << std::endl;
    }

    // Explicit single-grid dimensions take precedence over a larger ecutrho.
    if (explicit_grid && !double_grid && !pw_rho->full_pw && inp.ecutrho / inp.ecutwfc > 4 + 1e-8)
    {
        const std::string message = "Explicit FFT dimensions select a single grid. The density basis uses 4*ecutwfc; "
                                    "the supplied ecutrho is unused for this basis.";
        std::cout << " " << message << std::endl;
        ofs << " " << message << std::endl;
    }

    if (pw_rho->full_pw)
    {
        ofs << " All plane waves on the FFT grid are included (of_full_pw)." << std::endl;
    }
    else
    {
        const double ecut = pw_rho->ggecut * pw_rho->tpiba2;
        ModuleBase::GlobalFunc::OUT(ofs, "Energy cutoff for charge/potential (Ry)", ecut);
    }

    ModuleBase::GlobalFunc::OUT(ofs, "FFT grid for charge/potential", pw_rho->nx, pw_rho->ny, pw_rho->nz);
    ModuleBase::GlobalFunc::OUT(ofs, "Number of FFT grids this proc.", pw_rho->nrxx);
    ModuleBase::GlobalFunc::OUT(ofs, "Division for big FFT grid", pw_big->bx, pw_big->by, pw_big->bz);
    ModuleBase::GlobalFunc::OUT(ofs, "FFT (big) grid for charge/potential", pw_big->nbx, pw_big->nby, pw_big->nbz);
    ModuleBase::GlobalFunc::OUT(ofs, "Number of FFT (big) grids this proc.", pw_big->nbxx);

    ModuleBase::GlobalFunc::OUT(ofs, "Number of plane waves", pw_rho->npwtot);
    ModuleBase::GlobalFunc::OUT(ofs, "Number of sticks on FFT x-y plane", pw_rho->nstot);

    ofs << "\n PARALLEL PW FOR CHARGE/POTENTIAL" << std::endl;
    ofs << " " << std::setw(8) << "PROC" << std::setw(15) << "COLUMNS(POT)" << std::setw(15) << "PW" << std::endl;

    for (int i = 0; i < GlobalV::NPROC_IN_POOL; ++i)
    {
        ofs << " " << std::setw(8) << i + 1 << std::setw(15) << pw_rho->nst_per[i] << std::setw(15)
            << pw_rho->npw_per[i] << std::endl;
    }
    ofs << " --------------- SUM -------------------" << std::endl;
    ofs << " " << std::setw(8) << GlobalV::NPROC_IN_POOL << std::setw(15) << pw_rho->nstot << std::setw(15)
        << pw_rho->npwtot << std::endl;

    ofs << std::endl;
    ModuleBase::GlobalFunc::OUT(ofs, "Number of |g|", pw_rho->ngg);
    ModuleBase::GlobalFunc::OUT(ofs, "Max |g|", pw_rho->gg_uniq[pw_rho->ngg - 1]);
    ModuleBase::GlobalFunc::OUT(ofs, "Min |g|", pw_rho->gg_uniq[0]);

    if (double_grid)
    {
        ofs << std::endl;
        ofs << std::endl;
        ofs << std::endl;
        if (inp.ndx * inp.ndy * inp.ndz > 0)
        {
            ofs << "use input fft dimensions for the dense part of charge density." << std::endl;
        }
        if (pw_rhod->full_pw)
        {
            ofs << " All plane waves on the dense FFT grid are included (of_full_pw)." << std::endl;
        }
        else
        {
            const double ecut = pw_rhod->ggecut * pw_rhod->tpiba2;
            ModuleBase::GlobalFunc::OUT(ofs, "energy cutoff for dense charge/potential (unit:Ry)", ecut);
        }

        ModuleBase::GlobalFunc::OUT(ofs, "fft grid for dense charge/potential", pw_rhod->nx, pw_rhod->ny, pw_rhod->nz);

        ModuleBase::GlobalFunc::OUT(ofs, "nrxx", pw_rhod->nrxx);

        ofs << "\n SETUP PLANE WAVES FOR DENSE CHARGE/POTENTIAL" << std::endl;
        ModuleBase::GlobalFunc::OUT(ofs, "Number of plane waves", pw_rhod->npwtot);
        ModuleBase::GlobalFunc::OUT(ofs, "Number of sticks", pw_rhod->nstot);

        ofs << "\n PARALLEL PW FOR dense CHARGE/POTENTIAL" << std::endl;
        ofs << " " << std::setw(8) << "PROC" << std::setw(15) << "COLUMNS(POT)" << std::setw(15) << "PW" << std::endl;

        for (int i = 0; i < GlobalV::NPROC_IN_POOL; ++i)
        {
            ofs << " " << std::setw(8) << i + 1 << std::setw(15) << pw_rhod->nst_per[i] << std::setw(15)
                << pw_rhod->npw_per[i] << std::endl;
        }
        ofs << " --------------- sum -------------------" << std::endl;
        ofs << " " << std::setw(8) << GlobalV::NPROC_IN_POOL << std::setw(15) << pw_rhod->nstot << std::setw(15)
            << pw_rhod->npwtot << std::endl;

        ModuleBase::GlobalFunc::OUT(ofs, "number of |g|", pw_rhod->ngg);
        ModuleBase::GlobalFunc::OUT(ofs, "max |g|", pw_rhod->gg_uniq[pw_rhod->ngg - 1]);
        ModuleBase::GlobalFunc::OUT(ofs, "min |g|", pw_rhod->gg_uniq[0]);
    }
}

void print_wfcfft(const Input_para &inp, ModulePW::PW_Basis_K &pw_wfc, std::ofstream &ofs)
{
    ofs << "\n\n";
    ofs << " >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>" << std::endl;
    ofs << " |                                                                    |" << std::endl;
    ofs << " |              #Setup Plane Waves of Wave Functions#                 |" << std::endl;
    ofs << " | Use the kinetic energy cutoff and the lattice vectors to generate  |" << std::endl;
    ofs << " | the dimensions of FFT grid, which is used to represent the wave    |" << std::endl;
    ofs << " | functions of electrons.                                            |" << std::endl;
    ofs << " |                                                                    |" << std::endl;
    ofs << " <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<" << std::endl;
    ofs << "\n";
    ofs << " SETUP PLANE WAVES FOR WAVE FUNCTIONS" << std::endl;

    double ecut = inp.ecutwfc;
    if (std::abs(ecut - pw_wfc.gk_ecut * pw_wfc.tpiba2) > 1e-6)
    {
        ecut = pw_wfc.gk_ecut * pw_wfc.tpiba2;
        ofs << "Energy cutoff for wavefunc is incompatible with nx, ny, nz and "
               "it will be reduced!"
            << std::endl;
    }
    ModuleBase::GlobalFunc::OUT(ofs, "Energy cutoff for wavefunc (unit:Ry)", ecut);
    ModuleBase::GlobalFunc::OUT(ofs, "FFT grid for wave functions", pw_wfc.nx, pw_wfc.ny, pw_wfc.nz);
    ModuleBase::GlobalFunc::OUT(ofs, "Number of total plane waves", pw_wfc.npwtot);
    ModuleBase::GlobalFunc::OUT(ofs, "Number of sticks on FFT x-y plane", pw_wfc.nstot);

    ofs << "\n PARALLEL PW FOR WAVE FUNCTIONS" << std::endl;
    ofs << " " << std::setw(8) << "PROC" << std::setw(15) << "COLUMNS(POT)" << std::setw(15) << "PW" << std::endl;

    for (int i = 0; i < GlobalV::NPROC_IN_POOL; ++i)
    {
        ofs << " " << std::setw(8) << i + 1 << std::setw(15) << pw_wfc.nst_per[i] << std::setw(15) << pw_wfc.npw_per[i]
            << std::endl;
    }

    ofs << " --------------- sum -------------------" << std::endl;
    ofs << " " << std::setw(8) << GlobalV::NPROC_IN_POOL << std::setw(15) << pw_wfc.nstot << std::setw(15)
        << pw_wfc.npwtot << std::endl;
    ModuleBase::GlobalFunc::DONE(ofs, "INIT PLANEWAVE");
}

void print_screen(const int &stress_step, const int &force_step, const int &istep)
{
    std::cout << "\n ================================================================" << std::endl;
    GlobalV::ofs_running << " ================================================================" << std::endl;

    if (PARAM.inp.calculation == "scf")
    {
        std::cout << " SELF-CONSISTENT: " << std::endl;
        GlobalV::ofs_running << " SELF-CONSISTENT" << std::endl;
    }
    else if (PARAM.inp.calculation == "nscf")
    {
        std::cout << " NONSELF-CONSISTENT: " << std::endl;
        GlobalV::ofs_running << " NONSELF-CONSISTENT" << std::endl;
    }
    else if (PARAM.inp.calculation == "md")
    {
        std::cout << " STEP OF MOLECULAR DYNAMICS: " << unsigned(istep) << std::endl;
        GlobalV::ofs_running << " STEP OF MOLECULAR DYNAMICS: " << unsigned(istep) << std::endl;
    }
    else
    {
        if (PARAM.inp.calculation == "relax")
        {
            std::cout << " Ionic_Step: " << unsigned(istep) << std::endl;
            GlobalV::ofs_running << " Ionic_Step: " << unsigned(istep) << std::endl;
        }
        else if (PARAM.inp.calculation == "cell-relax")
        {
            std::cout << " Ionic_Step: " << unsigned(istep);
            std::cout << " (CELL# " << unsigned(stress_step);
            std::cout << " IONS# " << unsigned(force_step) << ")" << std::endl;
            GlobalV::ofs_running << " Ionic_Step: " << unsigned(istep);
            GlobalV::ofs_running << " (CELL# " << unsigned(stress_step);
            GlobalV::ofs_running << " IONS# " << unsigned(force_step) << ")" << std::endl;
        }
    }

    std::cout << " ================================================================" << std::endl;
    GlobalV::ofs_running << " ================================================================" << std::endl;
}

void print_kpar(const int &nks, const int &kpar_lcao)
{
    assert(nks > 0);
    assert(kpar_lcao > 0);

    // 15) if kpar is not divisible by nks, print a warning
    if (kpar_lcao > 1)
    {
        if (nks % kpar_lcao != 0)
        {
            ModuleBase::WARNING("ModuleIO::print_kpar", "nks is not divisible by kpar.");
            std::cout << "\n%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%"
                         "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%"
                         "%%%%%%%%%%%%%%%%%%%%%%%%%%"
                      << std::endl;
            std::cout << " Warning: nks (" << nks << ") is not divisible by kpar (" << kpar_lcao << ")." << std::endl;
            std::cout << " This may lead to poor load balance. It is strongly suggested to" << std::endl;
            std::cout << " set nks to be divisible by kpar, but if this is really what" << std::endl;
            std::cout << " you want, please ignore this warning." << std::endl;
            std::cout << "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%"
                         "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%"
                         "%%%%%%%%%%%%\n";
        }
    }
}

} // namespace ModuleIO
