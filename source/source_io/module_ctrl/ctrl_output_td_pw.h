#ifndef CTRL_OUTPUT_TD_PW_H
#define CTRL_OUTPUT_TD_PW_H

#include "source_base/vector3.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_pw/module_rt/td_ion_accel.h"

#include <array>
#include <fstream>
#include <ostream>
#include <string>

namespace ModuleIO
{
//! Write the two occupation-weighted orbital derivative norms on the output rank.
void write_orb_deriv(
    const std::string &directory,
    int totstep,
    double time_fs,
    const std::array<double, 2> &deriv,
    std::ofstream *log);

//! Print accepted endpoint forces and optionally their effective-inertia residual.
void out_ion_force(
    std::ofstream *log,
    const UnitCell &cell,
    const pw::IonForce &force,
    const bool &details,
    const bool &out_stat);

//! Prepare enabled field files on the designated writer rank.
void prep_td_out(
    const elecstate::TDFieldManager &field,
    const std::string &out_dir,
    bool out_a,
    bool out_e,
    bool read_a,
    int rank,
    std::ofstream *log);

//! Write the current field samples without advancing the field.
void out_td_field(
    const elecstate::TDFieldManager &field,
    const std::string &out_dir,
    int totstep,
    bool out_a,
    bool out_e,
    int rank);

//! Print accepted RT endpoint energies and the MD potential, and write optional statistics.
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
    std::ostream *out);

//! Log the trial interval in fs and its subdivision depth, and print substeps.
void print_td_trial(
    const double &left,
    const double &right,
    const int &depth,
    std::ostream *log,
    std::ostream *out);

//! Log the trial iteration count, residual, convergence and acceptance status.
void print_td_result(
    const int &iter,
    const double &res,
    const bool &conv,
    const bool &accepted,
    std::ostream *log);

//! Report that an unconverged trial interval will be split into two half steps.
void print_td_retry(const double &left, const double &right, std::ostream *out);

//! Report electronic statistics for the accepted subintervals of one original step.
void print_td_step(
    const int &totstep,
    const int &iters,
    const double &residual,
    const bool &converged,
    std::ostream *log);

//! Print the prepared Cartesian vector potential in Hartree atomic units.
void print_td_vecpot(const ModuleBase::Vector3<double> &vecpot, std::ofstream *log);
} // namespace ModuleIO
#endif
