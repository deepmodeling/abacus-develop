#include "elpot.h"
#include "efield.h"
#include "h_hartree_pw.h"
#include "potential_new.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/module_parallel/para_world.h"
#include "source_estate/module_charge/charge.h"
#include "source_hamilt/module_surchem/surchem.h"
#include "source_io/module_parameter/input_parameter.h"

#include <cmath>
#include <stdexcept>

namespace
{
int first_plane_at_or_after(int count, double height_A, double bound)
{
    int lo = 0;
    int hi = count;
    while (lo < hi)
    {
        const int mid = lo + (hi - lo) / 2;
        if (static_cast<double>(mid) / count * height_A < bound)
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
    double minimum_A,
    double maximum_A)
{
    const double *fixed = basis.nrxx > 0 ? pot.get_fixed_v() : nullptr;
    const std::vector<double> *pcc_potential = pot.pcc_electron_potential();
    const std::vector<double> *solvent_potential = pot.find_sol_pot();
    const surchem *solvent = pot.solvent();
    const std::vector<double> potential =
        electrostatic_potential(cell, basis, charge, fixed, solvent, input, pcc_potential, solvent_potential);
    return planar_potential_average(cell, basis, potential, axis, minimum_A, maximum_A);
}

std::vector<double> electrostatic_potential(
    const UnitCell &cell,
    ModulePW::PW_Basis &basis,
    const Charge &charge,
    const double *fixed,
    const surchem *solvent,
    const Input_para &input,
    const std::vector<double> *pcc_potential,
    const std::vector<double> *solvent_potential)
{
    if (basis.nrxx > 0 && (!fixed || (input.imp_sol == 1 && (!solvent || !solvent->delta_phi))))
    {
        throw std::runtime_error("electrostatic reference requires initialized fixed and solvent potentials");
    }
    if (solvent_potential && solvent_potential->size() != static_cast<std::size_t>(basis.nrxx))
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
        if (pcc_potential)
        {
            potential[ir] += (*pcc_potential)[ir];
        }
        if (solvent_potential)
        {
            potential[ir] += (*solvent_potential)[ir];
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
    double minimum_A,
    double maximum_A)
{
    if (axis < 0 || axis > 2 || !std::isfinite(minimum_A) || !std::isfinite(maximum_A) || minimum_A < 0 ||
        maximum_A <= minimum_A)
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
    const double height_A = cell.lat0_angstrom * std::abs(volume) / std::sqrt(area2);
    constexpr double tolerance_A = 1.0e-10;
    if (!std::isfinite(height_A) || height_A <= 0.0 || maximum_A > height_A + tolerance_A)
    {
        throw std::runtime_error("electrostatic averaging window lies outside the cell height");
    }
    return height_A;
}

std::pair<int, int> potential_window_planes(
    const UnitCell &cell,
    const ModulePW::PW_Basis &basis,
    int axis,
    double minimum_A,
    double maximum_A)
{
    const double height_A = checked_window_height(cell, axis, minimum_A, maximum_A);
    const int grid[3] = {basis.nx, basis.ny, basis.nz};
    if (grid[0] <= 0 || grid[1] <= 0 || grid[2] <= 0)
    {
        throw std::runtime_error("invalid distributed FFT grid for electrostatic averaging");
    }

    // Use the same i/n coordinates as the cube writer, including at roundoff-sensitive edges.
    const int count = grid[axis];
    const int first = first_plane_at_or_after(count, height_A, minimum_A);
    const int end = first_plane_at_or_after(count, height_A, maximum_A);
    if (first == end)
    {
        throw std::runtime_error("no FFT points in averaging window");
    }
    return {first, end};
}

double planar_potential_average(
    const UnitCell &cell,
    const ModulePW::PW_Basis &basis,
    const std::vector<double> &potential,
    int axis,
    double minimum_A,
    double maximum_A)
{
    const std::pair<int, int> planes = potential_window_planes(cell, basis, axis, minimum_A, maximum_A);
    if (basis.nrxx < 0 || (basis.nrxx > 0 && basis.nplane <= 0) ||
        potential.size() != static_cast<std::size_t>(basis.nrxx))
    {
        throw std::runtime_error("invalid distributed FFT grid for electrostatic averaging");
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
