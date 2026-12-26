#include "elecstate.h"
#include "occupy.h"
#include "source_base/formatter.h"
#include "source_base/global_variable.h"
#include "source_base/parallel_common.h"
#include "source_estate/module_pot/efield.h"
#include "source_estate/module_pot/gatefield.h"
#include "source_estate/module_pot/h_hartree_pw.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/parameter.h"
namespace elecstate
{
/**
 * Notes on refactor of ESolver's functions
 *
 * the print of SCF iteration on-the-fly information.
 * 1. Previously it is expected for nspin 1, 2, and 4, also with xc_type 3/5 or not, the information will organized in
 * different ways. This brings inconsistencies between patterns of print and make it hard to vectorize information.
 * 2. the function print_etot actually do two kinds of things, 1) print information into running_*.log, 2) print
 * information onto screen. These two tasks are, in no way should be placed/implemented in one function directly
 * 3. there are information redundance: the istep of SCF can provide information determing whether print out the SCF
 * iteration info. table header or not, rather than dividing into two functions and hard code the format.
 *
 * For nspin 1, print: ITER, ETOT, EDIFF, DRHO, TIME
 * 	   nspin 2, print: ITER, TMAG, AMAG, ETOT, EDIFF, DRHO, TIME
 * 	   nspin 4 with nlcc, print: ITER, TMAGX, TMAGY, TMAGZ, AMAG, ETOT, EDIFF, DRHO, TIME
 * xc type_id 3/5: DKIN
 *
 * Based on summary above, there are several groups of info:
 * 1. counting: ITER
 * 2. (optional) magnetization: TMAG or TMAGX-TMAGY-TMAGZ, AMAG
 * 3. energies: ETOT, EDIFF
 * 4. densities: DRHO, DKIN(optional)
 * 5. time: TIME
 */
void print_scf_iterinfo(const std::string& ks_solver,
                        const int& istep,
                        const int& witer,
                        const std::vector<double>& mag,
                        const int& wmag,
                        const double& etot,
                        const double& ediff,
                        const int& wener,
                        const std::vector<double>& drho,
                        const int& wrho,
                        const double& time,
                        const int& wtime,
                        const double& ds_rms)
{
    std::map<std::string, std::string> iter_header_dict
        = {{"cg", "CG"},
           {"lapack", "LA"},
           {"genelpa", "GE"},
           {"elpa", "EL"},
           {"dav", "DA"},
           {"dav_subspace", "DS"},
           {"lobpcg", "LB"},
           {"scalapack_gvx", "GV"},
           {"cusolver", "CU"},
           {"bpcg", "BP"},
           {"ppcg", "PP"},
           {"pexsi", "PE"},
           {"cusolvermp", "CM"},
           {"sdft", "CT"}}; // CT = Chebyshev Trace, for pure SDFT (nbands=0) where no H diagonalization is performed
    // ITER column
    std::vector<std::string> th_fmt = {" %-" + std::to_string(witer) + "s"}; // table header: th: ITER
    std::vector<std::string> td_fmt
        = {" " + iter_header_dict[ks_solver] + "%-" + std::to_string(witer - 2) + ".0f"}; // table data: td: GE10086
    // magnetization column, might be non-exist, but size of mag can only be 0, 2 or 4
    for (int i = 0; i < mag.size(); i++)
    {
        th_fmt.emplace_back(" %" + std::to_string(wmag) + "s");
    }
    for (int i = 0; i < mag.size(); i++)
    {
        td_fmt.emplace_back(" %" + std::to_string(wmag) + ".2e");
    } // hard-code precision here
    // energies
    for (int i = 0; i < 2; i++)
    {
        th_fmt.emplace_back(" %" + std::to_string(wener) + "s");
    }
    for (int i = 0; i < 2; i++)
    {
        td_fmt.emplace_back(" %" + std::to_string(wener) + ".8e");
    }
    // densities column, size can be 1 or 2, DRHO or DRHO, DKIN
    for (int i = 0; i < drho.size(); i++)
    {
        th_fmt.emplace_back(" %" + std::to_string(wrho) + "s");
    }
    for (int i = 0; i < drho.size(); i++)
    {
        td_fmt.emplace_back(" %" + std::to_string(wrho) + ".4e");
    }
    // DeltaSpin RMS column (optional, same width/format as DRHO/DKIN)
    if (ds_rms >= 0)
    {
        th_fmt.emplace_back(" %" + std::to_string(wrho) + "s");
        td_fmt.emplace_back(" %" + std::to_string(wrho) + ".4e");
    }
    // time column, trivial
    th_fmt.emplace_back(" %" + std::to_string(wtime) + "s\n");
    td_fmt.emplace_back(" %" + std::to_string(wtime) + ".2f\n");
    // contents
    std::vector<std::string> titles;
    std::vector<double> values;
    switch (mag.size())
    {
    case 2:
        titles = {"ITER",
                  FmtCore::center("TMAG", wmag),
                  FmtCore::center("AMAG", wmag),
                  FmtCore::center("ETOT/eV", wener),
                  FmtCore::center("EDIFF/eV", wener),
                  FmtCore::center("DRHO", wrho)};
        values = {double(istep), mag[0], mag[1], etot, ediff, drho[0]};
        break;
    case 4:
        titles = {"ITER",
                  FmtCore::center("TMAGX", wmag),
                  FmtCore::center("TMAGY", wmag),
                  FmtCore::center("TMAGZ", wmag),
                  FmtCore::center("AMAG", wmag),
                  FmtCore::center("ETOT/eV", wener),
                  FmtCore::center("EDIFF/eV", wener),
                  FmtCore::center("DRHO", wrho)};
        values = {double(istep), mag[0], mag[1], mag[2], mag[3], etot, ediff, drho[0]};
        break;
    default:
        titles = {"ITER", FmtCore::center("ETOT/eV", wener), FmtCore::center("EDIFF/eV", wener), FmtCore::center("DRHO", wrho)};
        values = {double(istep), etot, ediff, drho[0]};
        break;
    }
    if (drho.size() > 1)
    {
        titles.push_back(FmtCore::center("DKIN", wrho));
        values.push_back(drho[1]);
    }
    // DeltaSpin RMS column: shown only when a valid RMS value is provided (>= 0).
    // Placed after DKIN (if any) and before TIME.
    if (ds_rms >= 0)
    {
        titles.push_back(FmtCore::center("RMS", wrho));
        values.push_back(ds_rms);
    }
    titles.push_back(FmtCore::center("TIME/s", wtime));
    values.push_back(time);
    std::string buf;
    if (istep == 1)
    {
        for (int i = 0; i < titles.size(); i++)
        {
            buf += FmtCore::format(th_fmt[i].c_str(), titles[i]);
        }
    }
    for (int i = 0; i < values.size(); i++)
    {
        buf += FmtCore::format(td_fmt[i].c_str(), values[i]);
    }
    std::cout << buf << std::flush;
}

/// @brief print total free energy and other energies
/// @param ucell: unit cell
/// @param converged: if converged
/// @param iter_in: iter
/// @param scf_thr: threshold for scf
/// @param duration: time of each iteration
/// @param pw_diag_thr: threshold for diagonalization
/// @param avg_iter: averaged diagonalization iteration of each scf iteration
/// @param print: if print to screen
void print_etot(const Magnetism& magnet,
                const ElecState& elec,
                const bool converged,
                const int& iter_in,
                const int iter_limit,
                const double& scf_thr,
                const double& scf_thr_kin,
                const double& duration,
                const Input_para& inp,
                const bool two_fermi,
                const double& pw_diag_thr,
                const double& avg_iter,
                const bool print,
                const double& ds_rms)
{
    ModuleBase::TITLE("energy", "print_etot");
    const int iter = iter_in;
    const int nrxx = elec.charge->nrxx;
    const int nxyz = elec.charge->nxyz;

    GlobalV::ofs_running << std::setprecision(6);
    GlobalV::ofs_running << std::setiosflags(std::ios::right);

    ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Electron density deviation", scf_thr);

    if (inp.basis_type == "pw")
    {
        ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Diago Threshold", pw_diag_thr);
    }

    std::vector<std::string> titles;
    std::vector<double> energies_Ry;
    std::vector<double> energies_eV;

    // For DFT+U calculations, print the full energy table at every
    // electronic step so E_plusU can be monitored. Charge-density and
    // wavefunction output remain gated by out_freq_elec elsewhere.
    const bool print_table = (iter % inp.out_freq_elec == 0) || converged
                             || (iter == iter_limit) || inp.dft_plus_u;
    if (print_table)
    {
        int n_order = std::max(0, Occupy::gaussian_type);

        //! Kohn-Sham functional energy
        titles.push_back("E_KohnSham");
        energies_Ry.push_back(elec.f_en.etot);

        //! Kohn-Sham energy with sigma->0
        titles.push_back("E_KS(sigma->0)");
        energies_Ry.push_back(elec.f_en.etot - elec.f_en.demet / (2 + n_order));

        //! Harris functional energy
        titles.push_back("E_Harris");
        energies_Ry.push_back(elec.f_en.etot_harris);

        //! band energy
        titles.push_back("E_band");
        energies_Ry.push_back(elec.f_en.eband);

        //! one-electron energy
        titles.push_back("E_one_elec");
        energies_Ry.push_back(elec.f_en.eband + elec.f_en.deband);

        //! Hartree energy
        titles.push_back("E_Hartree");
        energies_Ry.push_back(elec.f_en.hartree_energy);

        //! exchange-correlation energy
        titles.push_back("E_xc");
        energies_Ry.push_back(elec.f_en.etxc - elec.f_en.etxcc);

        //! Ewald energy
        titles.push_back("E_Ewald");
        energies_Ry.push_back(elec.f_en.ewald_energy);

        //! entropy energy
        titles.push_back("E_entropy(-TS)");
        energies_Ry.push_back(elec.f_en.demet);

        //! correction energy for scf
        titles.push_back("E_descf");
        energies_Ry.push_back(elec.f_en.descf);

        //! local potential energy
        titles.push_back("E_localpp");
        energies_Ry.push_back(elec.f_en.e_local_pp);

        //! vdw energy
        std::string vdw_method = inp.vdw_method;
        if (vdw_method == "d2") // Peize Lin add 2014-04, update 2021-03-09
        {
            titles.push_back("E_vdwD2");
            energies_Ry.push_back(elec.f_en.evdw);
        }
        else if (vdw_method == "d3_0" || vdw_method == "d3_bj") // jiyy add 2019-05, update 2021-05-02
        {
            titles.push_back("E_vdwD3");
            energies_Ry.push_back(elec.f_en.evdw);
        }
        else if (vdw_method == "d4")
        {
            titles.push_back("E_vdwD4");
            energies_Ry.push_back(elec.f_en.evdw);
        }

        // mohan add 20251108
        if (inp.dft_plus_u)
        {
            titles.push_back("E_plusU");
            energies_Ry.push_back(elec.f_en.edftu);
        }

        //! hybrid functional energy
        titles.push_back("E_exx");
        energies_Ry.push_back(elec.f_en.exx);

        //! solvation energy
        if (inp.imp_sol)
        {
            titles.push_back("E_sol_el");
            energies_Ry.push_back(elec.f_en.esol_el);
            titles.push_back("E_sol_cav");
            energies_Ry.push_back(elec.f_en.esol_cav);
        }

        if (inp.assume_isolated == "pcc_0d" || inp.assume_isolated == "pcc_2d")
        {
            titles.push_back("E_pcc");
            energies_Ry.push_back(elec.f_en.correction_el);
        }
        else if (inp.assume_isolated == "mt_0d" || inp.assume_isolated == "mt_2d")
        {
            titles.push_back("E_mt");
            energies_Ry.push_back(elec.f_en.correction_el);
        }

        //! electric field energy
        if (inp.efield_flag)
        {
            titles.push_back("E_efield");
            energies_Ry.push_back(elecstate::Efield::etotefield);
        }

        //! Ionic energy of the time-dependent scalar field
        if (inp.esolver_type == "tddft" && (inp.td_stype == 0 || inp.td_stype == 3))
        {
            titles.push_back("E_td_ion");
            energies_Ry.push_back(elec.f_en.td_ion);
        }

        //! gate energy
        if (inp.gate_flag)
        {
            titles.push_back("E_gatefield");
            energies_Ry.push_back(elecstate::Gatefield::etotgatefield);
        }

        //! deepks energy
#ifdef __MLALGO
        if (inp.deepks_scf)
        {
            titles.push_back("E_DeePKS");
            energies_Ry.push_back(elec.f_en.edeepks_delta);
        }
        if (inp.ml_exx)
        {
            titles.push_back("E_ML-EXX");
            energies_Ry.push_back(elec.f_en.ml_exx);
        }
#endif
    }
    else
    {
        titles.push_back("E_KohnSham");
        energies_Ry.push_back(elec.f_en.etot);
        titles.push_back("E_Harris");
        energies_Ry.push_back(elec.f_en.etot_harris);
    }

    // print out the Fermi energy if needed
    if (two_fermi)
    {
        titles.push_back("E_Fermi_up");
        energies_Ry.push_back(elec.eferm.ef_up);
        titles.push_back("E_Fermi_dw");
        energies_Ry.push_back(elec.eferm.ef_dw);
    }
    else
    {
        titles.push_back("E_Fermi");
        energies_Ry.push_back(elec.eferm.ef);
    }

    // print out the band gap if needed
    if (!two_fermi)
    {
        titles.push_back("E_gap(k)"); // gap of given k-points
        energies_Ry.push_back(elec.bandgap);
    }
    else
    {
        titles.push_back("E_gap_up(k)");
        energies_Ry.push_back(elec.bandgap_up);
        titles.push_back("E_gap_dw(k)");
        energies_Ry.push_back(elec.bandgap_dw);
    }
    energies_eV.resize(energies_Ry.size());
    std::transform(energies_Ry.begin(), energies_Ry.end(), energies_eV.begin(), [](double ener) { return ener * ModuleBase::Ry_to_eV; });

    // for each SCF step, we print out energy
    FmtTable table(/*titles=*/{"Energy", "Rydberg", "eV"},
                   /*nrows=*/titles.size(),
                   /*formats=*/{"%-14s", "%20.10f", "%20.10f"},
                   /*indents=*/1,
                   /*align=*/{/*value*/ FmtTable::Align::LEFT, /*title*/ FmtTable::Align::CENTER});
    // print out the titles
    table << titles << energies_Ry << energies_eV;

    GlobalV::ofs_running << table.str() << std::endl;

    if (inp.out_level == "ie" || inp.out_level == "m")
    {
        std::vector<double> mag;
        switch (inp.nspin)
        {
        case 2:
            mag = {magnet.tot_mag, magnet.abs_mag};
            break;
        case 4:
            mag = {magnet.tot_mag_nc[0], magnet.tot_mag_nc[1], magnet.tot_mag_nc[2], magnet.abs_mag};
            break;
        default:
            mag = {};
            break;
        }
        std::vector<double> drho = {scf_thr};
        if (XC_Functional::get_ked_flag())
        {
            drho.push_back(scf_thr_kin);
        }
        // Pure SDFT (nbands=0) uses Chebyshev trace (CT) since no H diagonalization is performed.
        // Mixed SDFT (nbands>0) still diagonalizes KS orbitals, so use the actual ks_solver label.
        const std::string iter_label = (inp.esolver_type == "sdft" && inp.nbands == 0) ? "sdft" : inp.ks_solver;
        elecstate::print_scf_iterinfo(iter_label,
                                      iter,
                                      4,
                                      mag,
                                      9,
                                      elec.f_en.etot * ModuleBase::Ry_to_eV,
                                      elec.f_en.etot_delta * ModuleBase::Ry_to_eV,
                                      16,
                                      drho,
                                      12,
                                      duration,
                                      6,
                                      ds_rms);
    }
    return;
}

/// @brief function to print name, value and value*Ry_to_eV
/// @param name: name
/// @param value: value
void print_format(const std::string& name, const double& value)
{
    GlobalV::ofs_running << std::setiosflags(std::ios::showpos);
    GlobalV::ofs_running << " " << std::setw(16) << name << std::setw(30) << value << std::setw(30) << value * ModuleBase::Ry_to_eV << std::endl;
    GlobalV::ofs_running << std::resetiosflags(std::ios::showpos);
    return;
}
} // namespace elecstate
