#include "ctrl_output_fp.h" // use ctrl_output_fp()

#include "source_base/fs_compat.h"                   // use ModuleBase::ensure_directory
#include "source_basis/module_pw/pw_basis_big.h"   // use PW_Basis_Big
#include "source_estate/elecstate.h"               // use elecstate::ElecState
#include "source_estate/module_charge/charge.h"    // use Charge
#include "source_estate/module_charge/chg_symm.h"  // use module_charge::cal_rhog_symm
#include "source_estate/module_pot/sol_grid_field.h" // use SolventGridField
#include "source_estate/write_elecstat_pot.h"      // use write_elecstat_pot
#include "source_hamilt/module_xc/xc_functional.h" // use XC_Functional
#include "source_io/module_dipole/dipole_io.h"     // use write_dipole
#include "source_io/module_elf/write_elf.h"
#include "source_io/module_output/cube_io.h"            // use write_vdata_palgrid
#include "source_io/module_parameter/input_parameter.h" // use Input_para

#ifdef __LIBXC
#include "source_io/module_chgpot/write_libxc_r.h"
#endif

namespace ModuleIO
{

void ctrl_output_fp(UnitCell& ucell,
                    const Input_para& inp,
                    elecstate::ElecState* pelec,
                    ModulePW::PW_Basis_Big* pw_big,
                    ModulePW::PW_Basis* pw_rhod,
                    Charge& chr,
                    surchem& solvent,
                    Parallel_Grid& para_grid,
                    const int istep,
                    std::ofstream& ofs_running)
{
    ModuleBase::TITLE("ModuleIO", "ctrl_output_fp");
    ModuleBase::timer::start("ModuleIO", "ctrl_output_fp");

    const int out_app_flag = inp.out_app_flag;
    const bool gamma_only = PARAM.globalv.gamma_only_local;
    const int nspin = inp.nspin;
    const std::string global_out_dir = PARAM.globalv.global_out_dir;
    const std::string global_chg_dir = PARAM.globalv.global_chg_dir;
    const std::string global_pot_dir = PARAM.globalv.global_pot_dir;
    const std::string global_elf_dir = PARAM.globalv.global_elf_dir;
    const std::string global_dip_dir = PARAM.globalv.global_dip_dir;

    const int output_frequency = inp.out_freq_ion;
    // Print the global electronic step for TDDFT and the ionic step otherwise.
    int istep_in = -1;
    if (output_frequency > 0)
    {
        if (istep % output_frequency == 0)
        {
            istep_in = istep;
        }
    }

    std::string geom_block;
    bool should_output = (output_frequency == 0);
    if (istep_in >= 0)
    {
        // Modes 0 and 1 reuse a fixed filename: mode 0 truncates and overwrites
        // it at every write, while mode 1 appends one complete frame per written
        // step. Only mode 2 keeps a per-step g{index} suffix, which makes every
        // file hold exactly one frame.
        if (out_app_flag == 2)
        {
            geom_block = "g" + std::to_string(istep + 1);
        }
        should_output = true;
    }

    // Mirror the out_wfc_lcao convention: in append mode the first ionic step
    // (istep == 0, always written because every out_freq_ion divides it)
    // truncates the fixed-name cube files and later steps append one complete
    // frame each. Single-point SCF/NSCF runs stop at istep == 0, so they keep
    // overwriting instead of stacking on a stale file from an earlier run.
    const bool append_cube = (out_app_flag == 1) && (istep > 0);

    // 4) write charge density
    if (inp.out_chg[0] > 0 && should_output)
    {
        // Mode-2 CHG/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_chg_dir);
        for (int is = 0; is < nspin; ++is)
        {
            std::string fn = global_chg_dir + "chg";

            std::string spin_block;
            if (nspin == 2 || nspin == 4)
            {
                spin_block = "s" + std::to_string(is + 1);
            }
            else if (nspin == 1)
            {
                // do nothing
            }

            fn += spin_block + geom_block + ".cube";

            const std::string desc_chg = ModuleIO::make_data_desc("Charge density", "Magnetization density m", is, nspin);

            ModuleIO::write_vdata_palgrid(para_grid,
                                          chr.rho[is],
                                          is,
                                          nspin,
                                          istep, // change istep_in to istep, mohan 20260222
                                          fn,
                                          pelec->eferm.get_efval(is),
                                          &(ucell),
                                          inp.out_chg[1],
                                          1,
                                          PARAM.globalv.two_fermi,
                                          false,
                                          append_cube,
                                          ofs_running,
                                          desc_chg);

            if (XC_Functional::get_ked_flag())
            {
                fn = global_chg_dir + "tau";

                fn += spin_block + geom_block + ".cube";

                const std::string desc_tau = ModuleIO::make_data_desc("Kinetic energy density", "Kinetic energy density magnetization m", is, nspin);

                ModuleIO::write_vdata_palgrid(para_grid,
                                              chr.kin_r[is],
                                              is,
                                              nspin,
                                              istep,
                                              fn,
                                              pelec->eferm.get_efval(is),
                                              &(ucell),
                                              11, // default precision
                                              1,  // default out_fermi
                                              PARAM.globalv.two_fermi,
                                              false,
                                              append_cube,
                                              ofs_running,
                                              desc_tau);
            }
        }
    }

    // 5) write potential
    if ((inp.out_pot[0] == 1 || inp.out_pot[0] == 3) && should_output)
    {
        // Mode-2 POT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_pot_dir);
        for (int is = 0; is < nspin; is++)
        {
            std::string fn = global_pot_dir + "pot";

            std::string spin_block;
            if (nspin == 2 || nspin == 4)
            {
                spin_block = "s" + std::to_string(is + 1);
            }
            else if (nspin == 1)
            {
                // do nothing
            }

            fn += spin_block + geom_block + ".cube";

            const std::string desc_pot = ModuleIO::make_data_desc("Effective potential", "Effective magnetic field b", is, nspin);

            ModuleIO::write_vdata_palgrid(para_grid,
                                          pelec->pot->get_eff_v(is),
                                          is,
                                          nspin,
                                          istep,
                                          fn,
                                          0.0, // efermi
                                          &(ucell),
                                          inp.out_pot[1], // precision
                                          0,              // out_fermi
                                          PARAM.globalv.two_fermi,
                                          false,
                                          append_cube,
                                          ofs_running,
                                          desc_pot);
        }
    }
    else if (inp.out_pot[0] == 2 && should_output)
    {
        // Mode-2 POT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_pot_dir);
        std::string fn = global_pot_dir + "potes";
        fn += geom_block + ".cube";

        const std::vector<double>* pcc_potential = pelec->pot->isolated_electron_potential();
        const std::vector<double>* solvent_potential = pelec->pot->find_sol_pot();
        ModuleIO::write_elecstat_pot(
#ifdef __MPI
            pw_big->bz,
            pw_big->nbz,
#endif
            fn,
            istep,
            pw_rhod,
            &chr,
            &(ucell),
            pelec->pot->get_fixed_v(),
            solvent,
            pcc_potential,
            solvent_potential,
            inp.out_pot[1],
            append_cube,
            ofs_running);
    }

    // 5b) write the implicit-solvent dielectric function and cavity
    if (inp.out_sol[0] == 1 && should_output)
    {
        const std::vector<elecstate::SolventGridField> fields = pelec->pot->sol_out_fields();
        for (const elecstate::SolventGridField& field : fields)
        {
            const std::string fn = global_out_dir + "sol_" + field.name + geom_block + ".cube";
            const std::string data_desc = "implicit solvent " + field.name;
            ModuleIO::write_vdata_palgrid(para_grid,
                                          field.values.data(),
                                          -1, // spin-independent field
                                          nspin,
                                          istep,
                                          fn,
                                          0.0, // efermi
                                          &(ucell),
                                          inp.out_sol[1], // precision
                                          0, // out_fermi
                                          false, // two_fermi, unused without out_fermi
                                          false, // reduce_all_pool
                                          append_cube,
                                          ofs_running,
                                          data_desc);
        }
    }

    // 6) write ELF
    if (inp.out_elf[0] > 0 && should_output)
    {
        // write_elf() consumes chr.kin_r; the final tau written by sum_band
        // must be symmetrized before output (the tau buffer is allocated
        // because ELF output was requested).
        for (int is = 0; is < nspin; is++)
        {
            module_charge::cal_rhog_symm(is, chr, pw_rhod, ucell.symm);
        }

        std::string out_dir = global_elf_dir;
        // Mode-2 ELF/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(out_dir);
        ModuleIO::write_elf(out_dir,
                            istep,
                            nspin,
                            chr.rho,
                            chr.kin_r,
                            pw_rhod,
                            para_grid,
                            &(ucell),
                            inp.out_elf[1],
                            geom_block,
                            PARAM.globalv.two_fermi,
                            append_cube,
                            ofs_running);
    }

#ifdef __LIBXC
    // 7) write xc(r)
    if (inp.out_xc_r[0] >= 0 && should_output)
    {
        // Mode-2 CHG/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_chg_dir);
        ModuleIO::write_libxc_r(inp.out_xc_r[0],
                                XC_Functional::get_func_id(),
                                pw_rhod->nrxx, // number of real-space grid
                                ucell.omega,   // volume of cell
                                ucell.tpiba,
                                chr,
                                ucell,
                                *pw_big,
                                *pw_rhod,
                                global_chg_dir,
                                istep,
                                out_app_flag,
                                ofs_running);
    }
#endif

    // RT-TDDFT response analysis requires every dipole sample, independently of snapshot output.
    const bool is_tddft = inp.esolver_type == "tddft";
    const bool output_dipole = is_tddft || should_output;
    if (inp.out_dipole == 1 && output_dipole)
    {
        // Mode-2 DIP/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_dip_dir);
        // RT-TDDFT keeps a single appended time series with a fixed name so the
        // response analysis sees every electronic step. Other calculations treat
        // the dipole as a per-step snapshot: mode 0 truncates, mode 1 appends,
        // and mode 2 writes one g{step} file per written step.
        const bool dipole_geom_block = (!is_tddft) && (out_app_flag == 2);
        const bool dipole_append = is_tddft || ((out_app_flag == 1) && (istep > 0));
        const int dipole_channels = nspin == 4 ? 1 : nspin;
        // In a spinor density only channel zero is charge; the other three channels are magnetization.
        for (int is = 0; is < dipole_channels; ++is)
        {
            std::stringstream ss_dipole;
            ss_dipole << global_dip_dir << "dipole_s" << is + 1;
            if (dipole_geom_block)
            {
                ss_dipole << "g" << istep + 1;
            }
            ss_dipole << ".txt";
            ModuleIO::write_dipole(ucell, chr.rho[is], pw_rhod, istep, ss_dipole.str(), ofs_running, dipole_append);
        }
    }

    ModuleBase::timer::end("ModuleIO", "ctrl_output_fp");
}

} // namespace ModuleIO
