#include "source_io/module_ctrl/ctrl_output_td_pw.h"

#include "source_base/constants.h"
#include "source_base/formatter.h"
#include "source_base/fs_compat.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "source_io/module_efield/td_efield_io.h"
#include "source_io/module_efield/td_vecpot_io.h"
#include "source_io/module_output/output_log.h"
#include "source_io/module_output/td_conserv_io.h"
#include "source_io/module_output/write_notice.h"

#include <iomanip>
#include <sstream>
#include <vector>

namespace ModuleIO
{
void write_orb_deriv(
    const std::string &directory,
    int totstep,
    double time_fs,
    const std::array<double, 2> &deriv,
    std::ofstream *log)
{
    const std::string path = directory + "pt_deriv.txt";
    const std::ios::openmode mode = totstep == 0 ? std::ios::out : std::ios::app;
    std::ofstream output(path.c_str(), mode);
    if (!output)
    {
        ModuleBase::WARNING_QUIT("write_orb_deriv", "Cannot open " + path);
    }
    if (totstep == 0)
    {
        output << "# D_S  = sum_ik w_ik ||H_k psi_ik||^2\n"
               << "# D_PT = sum_ik w_ik ||(1-P_k) H_k psi_ik||^2\n"
               << "# w_ik is the weighted occupation of band i at k.\n"
               << "# P_k projects onto bands at k with the same occupation as band i.\n"
               << "# D_S and D_PT in Hartree_atomic_time^(-2)\n"
               << std::left << std::setw(6) << "#step" << "  " << std::right << std::setw(10) << "time_fs"
               << "  " << std::setw(19) << "D_S" << "  " << std::setw(19) << "D_PT" << '\n';
        const std::string full_path = ModuleBase::absolute_path_for_log(path);
        write_notice(*log, "orbital time derivative norms", full_path);
    }
    output << std::setw(6) << totstep + 1 << "  " << std::fixed << std::setprecision(6) << std::setw(10) << time_fs
           << std::scientific << std::setprecision(12) << "  " << std::setw(19) << deriv[0] << "  " << std::setw(19)
           << deriv[1] << '\n';
    output.close();
    if (!output)
    {
        ModuleBase::WARNING_QUIT("write_orb_deriv", "Failed to write " + path);
    }
}

//! Format an interval in fs for substep and retry messages.
std::string td_interval_text(const double &left, const double &right)
{
    std::ostringstream interval;
    interval << std::setprecision(12) << "[" << left << ", " << right << "] fs";
    return interval.str();
}

void out_ion_force(
    std::ofstream *log,
    const UnitCell &cell,
    const pw::IonForce &force,
    const bool &details,
    const bool &out_stat)
{
    out_force_parts(log, cell, force.position, details);
    if (details)
    {
        print_force(*log, cell, "POSITION+FIELD FORCE (eV/Angstrom)", force.position.total, false);
        print_force(*log, cell, "NUCLEAR VELOCITY FORCE (eV/Angstrom)", force.vel_force, false);
        print_force(*log, cell, "CONSTRAINT REACTION (eV/Angstrom)", force.reaction, false);
    }
    print_force(*log, cell, "TOTAL-FORCE (eV/Angstrom)", force.total, false);
    print_net_force(*log, force.net_force);
    if (out_stat)
    {
        const std::ios::fmtflags flags = log->flags();
        const std::streamsize precision = log->precision();
        *log << " RT ionic inertia: relative residual=" << std::scientific << std::setprecision(12) << force.residual
             << '\n';
        log->flags(flags);
        log->precision(precision);
    }
}

void prep_td_out(
    const elecstate::TDFieldManager &field,
    const std::string &out_dir,
    bool out_a,
    bool out_e,
    bool read_a,
    int rank,
    std::ofstream *log)
{
    if (rank != 0)
    {
        return;
    }
    if (out_e)
    {
        init_efield_out(out_dir, field, false, log);
    }
    if (out_a)
    {
        if (read_a)
        {
            // Check for input/output path overlap before preparing the vector-potential output file.
            check_td_vecpot_paths("", out_dir);
        }
        prep_td_vecpot_out(out_dir, false, log);
    }
}

void out_td_field(
    const elecstate::TDFieldManager &field,
    const std::string &out_dir,
    int totstep,
    bool out_a,
    bool out_e,
    int rank)
{
    if (rank != 0)
    {
        return;
    }
    if (out_a)
    {
        const ModuleBase::Vector3<double> &vecpot = field.A_right_ha();
        write_td_vecpot(out_dir, totstep, vecpot);
    }
    if (out_e)
    {
        append_efield(field, out_dir);
    }
}

void out_td_energy(
    const std::string &out_dir,
    int totstep,
    double dt,
    double potential,
    double total,
    double total_field,
    double kinetic,
    double vel_corr,
    double smearing,
    double elec_field,
    double ion_field,
    bool out_stat,
    int rank,
    std::ofstream *log,
    std::ostream *out)
{
    // Only the shared energy file needs a designated writer rank.
    if (rank == 0 && out_stat)
    {
        write_td_energy(
            out_dir, totstep, dt, potential, total, total_field, kinetic, vel_corr, smearing, elec_field, ion_field,
            log);
    }

    // Use the same accepted RT energy as cal_energy() so the standalone and MD potential outputs agree.
    const std::ios::fmtflags flags = out->flags();
    const std::streamsize precision = out->precision();
    *out << " Potential (Ry): " << std::defaultfloat << std::setprecision(15) << potential << std::endl;
    out->flags(flags);
    out->precision(precision);

    const std::vector<std::string> labels{
        "E_potential", "E_ionic_kinetic", "E_velocity_corr", "E_total", "E_elec_field", "E_ion_field", "E_total_field"};
    const std::vector<double> energy_ry{potential, kinetic, vel_corr, total, elec_field, ion_field, total_field};
    std::vector<double> energy_ev(energy_ry.size());
    for (std::size_t i = 0; i < energy_ry.size(); ++i)
    {
        energy_ev[i] = energy_ry[i] * ModuleBase::Ry_to_eV;
    }
    FmtTable table(
        {"RT energy", "Rydberg", "eV"}, labels.size(), {"%-16s", "%20.10f", "%20.10f"}, 1,
        {FmtTable::Align::LEFT, FmtTable::Align::CENTER});
    table << labels << energy_ry << energy_ev;
    const std::ios::fmtflags log_flags = log->flags();
    const std::streamsize log_prec = log->precision();
    *log << " RT endpoint energy: step " << totstep + 1 << ", time " << std::fixed << std::setprecision(6)
         << totstep * dt * ModuleBase::AU_to_FS << " fs\n"
         << table.str() << '\n';
    log->flags(log_flags);
    log->precision(log_prec);
}

void print_td_trial(
    const double &left,
    const double &right,
    const int &depth,
    std::ostream *log,
    std::ostream *out)
{
    const std::streamsize precision = log->precision();
    *log << " TD trial: [" << std::setprecision(12) << left << ", " << right << "] fs, depth=" << depth << '\n';
    log->precision(precision);

    if (depth > 0)
    {
        const std::string text = td_interval_text(left, right);
        *out << " TD substep: " << text << std::endl;
    }
}

void print_td_result(
    const int &iter,
    const double &res,
    const bool &conv,
    const bool &accepted,
    std::ostream *log)
{
    // Report convergence and acceptance separately because an iteration-limited endpoint can still advance propagation.
    const std::ios::fmtflags flags = log->flags();
    const std::streamsize precision = log->precision();
    *log << " TD trial result: iterations=" << iter << ", residual=" << std::scientific << std::setprecision(12) << res
         << ", converged=" << conv << ", accepted=" << accepted << '\n';
    // Restore stream formatting so TD diagnostics leave subsequent shared-log output unchanged.
    log->flags(flags);
    log->precision(precision);
}

void print_td_retry(const double &left, const double &right, std::ostream *out)
{
    const std::string interval = td_interval_text(left, right);
    *out << " TD retry: SCF not converged; splitting " << interval << " into two half steps." << std::endl;
}

void print_td_step(
    const int &totstep,
    const int &iters,
    const double &residual,
    const bool &converged,
    std::ostream *log)
{
    const std::ios::fmtflags flags = log->flags();
    const std::streamsize precision = log->precision();
    *log << std::scientific << std::setprecision(15) << " TD step result: step=" << totstep + 1
         << " electronic_iterations=" << iters << " electronic_residual=" << residual << " converged=" << converged
         << '\n';
    log->flags(flags);
    log->precision(precision);
}

void print_td_vecpot(const ModuleBase::Vector3<double> &vecpot, std::ofstream *log)
{
    ModuleBase::GlobalFunc::OUT(*log, "Cartesian vector potential Ax(t)", vecpot[0]);
    ModuleBase::GlobalFunc::OUT(*log, "Cartesian vector potential Ay(t)", vecpot[1]);
    ModuleBase::GlobalFunc::OUT(*log, "Cartesian vector potential Az(t)", vecpot[2]);
}
} // namespace ModuleIO
