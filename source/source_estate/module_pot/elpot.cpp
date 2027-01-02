#include "elpot.h"
#include "efield.h"
#include "h_hartree_pw.h"
#include "potential_new.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/module_parallel/para_world.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_estate/module_charge/charge.h"
#include "source_hamilt/module_surchem/surchem.h"
#include "source_io/module_parameter/input_parameter.h"

#include <cmath>
#include <stdexcept>

namespace
{
int first_plane_at_or_after(int count, double height_angstrom, double bound)
{
    int lo = 0;
    int hi = count;
    while (lo < hi)
    {
        const int mid = lo + (hi - lo) / 2;
        if (static_cast<double>(mid) / count * height_angstrom < bound)
        {
            lo = mid + 1;
        }
        else
        {
            hi = mid;
        }
    }
    return lo;
}
} // namespace

namespace elecstate
{
double electrostatic_reference(
    const UnitCell &cell,
    ModulePW::PW_Basis &basis,
    const Charge &charge,
    const Potential &pot,
    const Input_para &input,
    int axis,
    double min_angstrom,
    double max_angstrom)
{
    const double *fixed = basis.nrxx > 0 ? pot.get_fixed_v() : nullptr;
    const std::vector<double> *isolated_pot = pot.isolated_electron_potential();
    const std::vector<double> *solvent_pot = pot.find_sol_pot();
    const surchem *solvent = pot.solvent();
    const std::vector<double> potential =
        electrostatic_pot(cell, basis, charge, fixed, solvent, input, isolated_pot, solvent_pot);
    return planar_pot_average(cell, basis, potential, axis, min_angstrom, max_angstrom);
}

std::vector<double> electrostatic_pot(
    const UnitCell &cell,
    ModulePW::PW_Basis &basis,
    const Charge &charge,
    const double *fixed,
    const surchem *solvent,
    const Input_para &input,
    const std::vector<double> *isolated_pot,
    const std::vector<double> *solvent_pot)
{
    if (basis.nrxx > 0 && (!fixed || (input.imp_sol == 1 && (!solvent || !solvent->delta_phi))))
    {
        throw std::runtime_error("electrostatic reference requires initialized fixed and solvent potentials");
    }
    if (solvent_pot && solvent_pot->size() != static_cast<std::size_t>(basis.nrxx))
    {
        throw std::runtime_error("Solvent potential does not match the output grid");
    }
    const ModuleBase::matrix hartree = H_Hartree_pw::v_hartree(cell, &basis, input.nspin, charge.rho);
    ModuleBase::matrix dipole;
    const bool add_dipole = input.efield_flag && input.dip_cor_flag;
    if (add_dipole)
    {
        if (!solvent)
        {
            throw std::runtime_error("dipole potential requires the registered solvent state");
        }
        dipole = Efield::add_efield(cell, &basis, input.nspin, charge.rho, *solvent);
    }
    std::vector<double> potential(basis.nrxx);
    for (int ir = 0; ir < basis.nrxx; ++ir)
    {
        potential[ir] = hartree(0, ir) + fixed[ir];
        if (add_dipole)
        {
            potential[ir] += dipole(0, ir);
        }
        if (isolated_pot)
        {
            potential[ir] += (*isolated_pot)[ir];
        }
        if (solvent_pot)
        {
            potential[ir] += (*solvent_pot)[ir];
        }
        if (input.imp_sol == 1 && solvent && solvent->delta_phi)
        {
            potential[ir] += solvent->delta_phi[ir];
        }
    }
    return potential;
}

double checked_window_height(
    const UnitCell &cell,
    int axis,
    double min_angstrom,
    double max_angstrom)
{
    if (axis < 0 || axis > 2 || !std::isfinite(min_angstrom) || !std::isfinite(max_angstrom) || min_angstrom < 0 ||
        max_angstrom <= min_angstrom)
    {
        throw std::runtime_error("invalid electrostatic averaging axis/window");
    }
    const double lattice[3][3] = {{cell.latvec.e11, cell.latvec.e12, cell.latvec.e13},
        {cell.latvec.e21, cell.latvec.e22, cell.latvec.e23}, {cell.latvec.e31, cell.latvec.e32, cell.latvec.e33}};
    const int first = (axis + 1) % 3;
    const int second = (axis + 2) % 3;
    const double cross[3] = {lattice[first][1] * lattice[second][2] - lattice[first][2] * lattice[second][1],
        lattice[first][2] * lattice[second][0] - lattice[first][0] * lattice[second][2],
        lattice[first][0] * lattice[second][1] - lattice[first][1] * lattice[second][0]};
    double area2 = 0.0;
    double volume = 0.0;
    for (int i = 0; i < 3; ++i)
    {
        area2 += cross[i] * cross[i];
        volume += lattice[axis][i] * cross[i];
    }
    const double height_angstrom = cell.lat0_angstrom * std::abs(volume) / std::sqrt(area2);
    // Allow for different Bohr-to-angstrom conversions at the upper cell boundary.
    constexpr double kRelativeHeightTolerance = 1.0e-6;
    if (!std::isfinite(height_angstrom) || height_angstrom <= 0.0 ||
        max_angstrom > height_angstrom * (1.0 + kRelativeHeightTolerance))
    {
        ModuleBase::WARNING_QUIT(
            "checked_window_height", "electrostatic averaging window lies outside the cell height");
    }
    return height_angstrom;
}

std::pair<int, int> pot_window_planes(
    const UnitCell &cell,
    const ModulePW::PW_Basis &basis,
    int axis,
    double min_angstrom,
    double max_angstrom)
{
    const double height_angstrom = checked_window_height(cell, axis, min_angstrom, max_angstrom);
    const int grid[3] = {basis.nx, basis.ny, basis.nz};
    if (grid[0] <= 0 || grid[1] <= 0 || grid[2] <= 0)
    {
        ModuleBase::WARNING_QUIT("pot_window_planes", "invalid distributed FFT grid for electrostatic averaging");
    }

    // Use the same i/n coordinates as the cube writer, including at roundoff-sensitive edges.
    const int count = grid[axis];
    const int first = first_plane_at_or_after(count, height_angstrom, min_angstrom);
    const int end = first_plane_at_or_after(count, height_angstrom, max_angstrom);
    if (first == end)
    {
        ModuleBase::WARNING_QUIT("pot_window_planes", "no FFT points in averaging window");
    }
    return {first, end};
}

double planar_pot_average(
    const UnitCell &cell,
    const ModulePW::PW_Basis &basis,
    const std::vector<double> &potential,
    int axis,
    double min_angstrom,
    double max_angstrom)
{
    const std::pair<int, int> planes = pot_window_planes(cell, basis, axis, min_angstrom, max_angstrom);
    // Check partitions across all pools before each pool averages its own grid.
    int invalid = basis.nrxx < 0 || (basis.nrxx > 0 && basis.nplane <= 0) ||
                  potential.size() != static_cast<std::size_t>(basis.nrxx);
    Parallel_Reduce::reduce_max(invalid);
    if (invalid)
    {
        ModuleBase::WARNING_QUIT("planar_pot_average", "invalid distributed FFT grid for electrostatic averaging");
    }
    double reduction[3] = {0.0, 0.0, 0.0};
    for (int ir = 0; ir < basis.nrxx; ++ir)
    {
        const int xy = ir / basis.nplane;
        const int indices[3] = {xy / basis.ny, xy % basis.ny, ir % basis.nplane + basis.startz_current};
        if (!std::isfinite(potential[ir]))
        {
            reduction[2] += 1.0;
        }
        if (indices[axis] >= planes.first && indices[axis] < planes.second)
        {
            reduction[0] += potential[ir];
            reduction[1] += 1.0;
        }
    }
    // Reduce over this FFT grid's communicator without summing replicated pools.
#ifdef __MPI
    const Parallel::ParaWorld grid_world = Parallel::ParaWorld::make_mpi("electrostatic_grid", basis.pool_world);
#else
    const Parallel::ParaWorld grid_world = Parallel::ParaWorld::serial("electrostatic_grid");
#endif
    Parallel::reduce_all(reduction, 3, grid_world);
    if (reduction[2] || reduction[1] <= 0.0 || !std::isfinite(reduction[0]))
    {
        throw std::runtime_error("non-finite electrostatic potential or no FFT points in averaging window");
    }
    return reduction[0] / reduction[1];
}
} // namespace elecstate
