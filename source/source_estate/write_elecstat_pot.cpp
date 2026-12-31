#include "source_base/element_name.h"
#include "source_base/timer.h"
#include "source_io/module_parameter/parameter.h"
#include "source_estate/module_pot/h_hartree_pw.h"
#include "source_estate/module_pot/efield.h"
#include "source_io/module_output/cube_io.h"
#include "source_io/module_output/output_log.h"
#include "write_elecstat_pot.h"

namespace ModuleIO
{

void write_elecstat_pot(
#ifdef __MPI
    const int& bz,
    const int& nbz,
#endif
    const std::string& fn,
    const int& istep,
    ModulePW::PW_Basis* rho_basis,
    const Charge* const chr,
    const UnitCell* ucell,
    const double* v_eff,
    const surchem& solvent,
    const std::vector<double>* pcc_potential,
    const std::vector<double>* solvent_potential,
    const Input_para& input,
    const bool append,
    std::ofstream& ofs_running)
{
    ModuleBase::TITLE("ModuleIO", "write_elecstat_pot");
    ModuleBase::timer::start("ModuleIO", "write_elecstat_pot");

    std::vector<double> v_elecstat(rho_basis->nrxx, 0.0);

    if (solvent_potential != nullptr && solvent_potential->size() != static_cast<std::size_t>(rho_basis->nrxx))
    {
        ModuleBase::WARNING_QUIT("write_elecstat_pot", "Solvent potential does not match the output grid");
    }

    const int nspin = input.nspin;
    const int efield = input.efield_flag;
    const int dip_corr = input.dip_cor_flag;
    const int imp_sol = input.imp_sol;

    //==========================================
    // Hartree potential
    //==========================================
    ModuleBase::matrix vh(nspin, rho_basis->nrxx);
    vh = elecstate::H_Hartree_pw::v_hartree(*ucell, rho_basis, nspin, chr->rho);

    //==========================================
    //! Dipole correction
    //==========================================
    ModuleBase::matrix v_efield;
    if (efield>0 && dip_corr>0)
    {
        v_efield.create(nspin, rho_basis->nrxx);
        v_efield = elecstate::Efield::add_efield(*ucell,
                                                 const_cast<ModulePW::PW_Basis*>(rho_basis),
                                                 nspin,
                                                 chr->rho,
                                                 solvent);
    }

    //==========================================
    //! Add hartree potential and local pseudopot
    //==========================================
    for (int ir = 0; ir < rho_basis->nrxx; ir++)
    {
        // the spin index is 0
        v_elecstat[ir] = vh(0, ir) + v_eff[ir];

        if (efield>0 && dip_corr>0)
        {
            v_elecstat[ir] += v_efield(0, ir);
        }
        if (pcc_potential != nullptr)
        {
            v_elecstat[ir] += (*pcc_potential)[ir];
        }
        if (solvent_potential != nullptr)
        {
            v_elecstat[ir] += (*solvent_potential)[ir];
        }
        if (imp_sol == 1)
        {
            v_elecstat[ir] += solvent.delta_phi[ir];
        }
    }

    //-------------------------------------------
    //! Get the vacuum level of the system
    //-------------------------------------------
    ModuleIO::output_vacuum_level(ucell,
                                  input,
                                  chr->rho,
                                  v_elecstat.data(),
                                  rho_basis->nx,
                                  rho_basis->ny,
                                  rho_basis->nz,
                                  rho_basis->nxyz,
                                  rho_basis->nrxx,
                                  rho_basis->nplane,
                                  rho_basis->startz_current,
                                  ofs_running);

    //-------------------------------------------
    //! Write down the electrostatic potential
    //-------------------------------------------
    int is = -1;
    double ef_tmp = 0.0;
    int out_fermi = 0;

    ModuleIO::write_vdata_palgrid(*chr->pgrid,
        v_elecstat.data(),
        is,
        nspin,
        istep,
        fn,
        ef_tmp,
        ucell,
        input.out_pot[1],
        out_fermi,
        PARAM.globalv.two_fermi,
        false,
        append,
        ofs_running,
        "electrostatic potential");

    ModuleBase::timer::end("ModuleIO", "write_elecstat_pot");
    return;
}

} // namespace ModuleIO
