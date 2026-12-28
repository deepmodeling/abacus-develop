#ifndef CAL_LDOS_H
#define CAL_LDOS_H

#include "source_estate/elecstate_lcao.h"
#include "source_pw/module_pwdft/elecstate_pw.h"

#include "source_estate/fp_energy.h" // eferm
#include "source_estate/module_charge/charge.h" // chr
#include "source_lcao/allocate_dm.h" // module_dm::Setup_DM
#include "source_cell/klist.h" // K_Vectors
#include "source_cell/module_neighbor/sltk_grid_driver.h" // Grid_Driver
#include "source_base/matrix.h" // matrix

#include <fstream>

namespace ModuleIO
{
template <typename T>
class Cal_ldos
{
  public:
    Cal_ldos(){};
    ~Cal_ldos(){};

    static void cal_ldos_lcao(
        const elecstate::Efermi &eferm, // mohan add 2025-11-02
        const Charge &chr, // mohan add add 2025-11-02
        const module_dm::Setup_DM<T> &dmat, // mohan add 2025-11-02
		const K_Vectors &kv, // k points, mohan add 2025-11-02
        const ModuleBase::matrix &ekb, // mohan add 2025-11-02
        const ModuleBase::matrix &wg, // mohan add 2025-11-02
		const psi::Psi<T>& psi,
		const Parallel_Grid& pgrid,
		const Parallel_Orbitals& pv,
		const Grid_Driver& grid_driver,
		const UnitCell& ucell,
		const std::vector<double>& stm_bias,
		const int nspin,
		const int istep,
		const std::string& global_out_dir,
		const bool two_fermi,
		const int out_ldos_precision,
		std::ofstream& ofs_running);

}; // namespace Cal_ldos

/**
 * @brief Read-only view of the KS-PW state consumed by the LDOS/STM writers.
 *
 * The writers only read these arrays, so they are passed explicitly instead of
 * through an elecstate::ElecStatePW pointer. This also removes the need to
 * downcast a base ElecState pointer to a concrete precision/device type.
 */
struct Ldos_Pw_State
{
    const Charge& chr;             ///< charge density on the real-space grid
    ModulePW::PW_Basis_K& basis;   ///< plane-wave basis; its FFT scratch space is reused
    const K_Vectors& kv;           ///< k points, weights and spin indices
    const ModuleBase::matrix& ekb; ///< band energies
    const ModuleBase::matrix& wg;  ///< band occupations
    const elecstate::Efermi& eferm; ///< Fermi energies
};

template <typename Device>
void cal_ldos_pw(const Ldos_Pw_State& state,
                 const psi::Psi<std::complex<double>, Device>& psi,
                 const Device* ctx,
                 const Parallel_Grid& pgrid,
                 const UnitCell& ucell,
                 const std::vector<int>& out_ldos,
                 const std::vector<double>& stm_bias,
                 const int nspin,
                 const int istep,
                 const std::string& global_out_dir,
                 const bool two_fermi,
                 const int nbands,
                 const double dos_edelta_ev,
                 const double dos_scale,
                 const bool dos_setemax,
                 const double dos_emax_ev,
                 const bool dos_setemin,
                 const double dos_emin_ev,
                 const double dos_sigma,
                 const std::vector<double>& ldos_line,
                 std::ofstream& ofs_running);

template <typename Device>
void stm_mode_pw(const Ldos_Pw_State& state,
                 const psi::Psi<std::complex<double>, Device>& psi,
                 const Device* ctx,
                 const Parallel_Grid& pgrid,
                 const UnitCell& ucell,
                 const std::vector<double>& stm_bias,
                 const int nspin,
                 const int istep,
                 const std::string& global_out_dir,
                 const bool two_fermi,
                 const int out_ldos_precision,
                 std::ofstream& ofs_running);

template <typename Device>
void ldos_mode_pw(const Ldos_Pw_State& state,
                  const psi::Psi<std::complex<double>, Device>& psi,
                  const Device* ctx,
                  const Parallel_Grid& pgrid,
                  const UnitCell& ucell,
                  const int istep,
                  const std::string& global_out_dir,
                  const int nbands,
                  const double dos_edelta_ev,
                  const double dos_scale,
                  const bool dos_setemax,
                  const double dos_emax_ev,
                  const bool dos_setemin,
                  const double dos_emin_ev,
                  const bool two_fermi,
                  const double dos_sigma,
                  const std::vector<double>& ldos_line,
                  std::ofstream& ofs_running);

/*
 * @brief Get grid points and shifts for interpolation.
 *
 * @param start The starting point of the line.
 * @param end The ending point of the line.
 * @param npoints The number of points in the line.
 * @param nx The dimension of 3D grids in the x direction.
 * @param ny The dimension of 3D grids in the y direction.
 * @param nz The dimension of 3D grids in the z direction.
 * @param points The grid index that the points in the line are placed in.
 * @param shifts The shifts along three directions due to the points are not on the grid exactly.
 */
void get_grid_points(const std::vector<double>& start,
                     const std::vector<double>& end,
                     const int& npoints,
                     const int& nx,
                     const int& ny,
                     const int& nz,
                     std::vector<std::vector<int>>& points,
                     std::vector<std::vector<double>>& shifts);

/*
 * @brief Trilinear interpolation of data on a 3D grid.
 *
 * @param points The grid points for interpolation.
 * @param shifts The shifts for interpolation.
 * @param pgrid The parallel grid object.
 * @param data The data to be interpolated.
 * @param results The results of the interpolation.
 */
void trilinear_interpolate(const std::vector<std::vector<int>>& points,
                           const std::vector<std::vector<double>>& shifts,
                           const Parallel_Grid& pgrid,
                           const std::vector<double>& data,
                           std::vector<double>& results);

} // namespace ModuleIO

#endif // CAL_LDOS_H
