#ifndef OUTPUT_LOG
#define OUTPUT_LOG

#include <fstream>
#include <string>

#include "source_base/global_variable.h"
#include "source_base/matrix.h"
#include "source_base/vector3.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_pw/module_pwdft/force_result.h"

namespace elecstate
{
struct Efermi;
}

namespace ModuleIO
{

/// Write the active MT or PCC contribution to a detailed force log in eV/Angstrom.
void print_isolated_force(std::ofstream &log,
                          const UnitCell &cell,
                          const ModuleBase::matrix &force,
                          const std::string &method);

//! Write net-force treatment and optional position-force contributions in eV/Angstrom.
void out_force_parts(
    std::ofstream *log,
    const UnitCell &cell,
    const PWForceResult &result,
    const bool &details);

/// @brief Write the PW force summary and optional contributions in eV/Angstrom to the running log.
void out_force_pw(
    std::ofstream *log,
    const UnitCell &cell,
    const PWForceResult &result,
    const bool &details);

/// @brief output if is convergence and energy after scf
/// @param convergence if is convergence
/// @param energy the total energy in Ry
/// @param ofs_running the output stream
void output_convergence_after_scf(const bool &convergence, double &energy, std::ofstream &ofs_running);

/// @brief output after relaxation
/// @param conv_ion if is convergence for ions
/// @param conv_esolver if is convergence for electrons
/// @param ofs_running the output stream
void output_after_relax(bool conv_ion, bool conv_esolver, std::ofstream &ofs_running);

/// @brief output the fermi energy
/// @param convergence if is convergence
/// @param eferm the fermi energy structure (supports single and two fermi energies)
/// @param ofs_running the output stream
void output_efermi(const bool &convergence, const elecstate::Efermi &eferm, std::ofstream &ofs_running);

/// @brief calculate and output the vacuum level
/// Isolated slabs require a single plateau along the configured open axis.
/// Other cells use the potential at the smoothed density minimum.
///
/// @param ucell the unitcell
/// @param input spin and isolation settings
/// @param rho charge density
/// @param v_elecstat electrostatic potential
/// @param ofs_running the output stream
void output_vacuum_level(
    const UnitCell *ucell,
    const Input_para &input,
    const double *const *rho,
    const double *v_elecstat,
    const int &nx,
    const int &ny,
    const int &nz,
    const int &nxyz,
    const int &nrxx,
    const int &nplane,
    const int &startz_current,
    std::ostream &ofs_running);

/// @brief Write a per-atom force table to the running log. MD requires test_force.
/// @param ofs the output stream
/// @param cell the unitcell
/// @param name force term name
/// @param force Atomic forces in Ry/Bohr.
/// @param ry True keeps Ry/Bohr; false converts to eV/Angstrom.
void print_force(
    std::ofstream &ofs,
    const UnitCell &cell,
    const std::string &name,
    const ModuleBase::matrix &force,
    bool ry = true);

/// @brief output the net force vector and the magnitude of the force drift
/// @param ofs the output stream
/// @param net_force the sum of all atomic forces, in Ry/Bohr
void print_net_force(std::ofstream &ofs, const ModuleBase::Vector3<double> &net_force);

/// @brief output stress components
/// @param name stress term name
/// @param f stress components
/// @param ry true if the unit of force is a.u.
void print_stress(
    const std::string &name,
    const ModuleBase::matrix &scs,
    const bool screen,
    const bool ry,
    std::ofstream &ofs);

/// @brief write head for scf iteration
/// @param ofs_running output stream
/// @param istep the ion step
/// @param iter the scf iteration step
/// @param basisname basis set name
void write_head(
    std::ofstream &ofs_running,
    const int &istep,
    const int &iter,
    const std::string &basisname);

/// @brief write head for scf iteration
/// @param ofs_running output stream
/// @param istep the ion step
/// @param estep the electron step
/// @param iter the scf iteration step
/// @param basisname basis set name
void write_head_td(
    std::ofstream &ofs_running,
    const int &istep,
    const int &estep,
    const int &iter,
    const std::string &basisname);
} // namespace ModuleIO

#endif
