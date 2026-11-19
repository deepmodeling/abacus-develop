#include "relax_geometry.h"

#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_base/matrix.h"
#include "source_base/matrix3.h"
#include "source_base/parallel_common.h"
#include "source_base/vector3.h"
#include "source_cell/atom_spec.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_cell/unitcell.h"
#include "source_cell/update_cell.h"

#include <cassert>
#include <cmath>

namespace relax_geometry
{
double project_ionic_forces(const UnitCell &ucell, const ModuleBase::matrix &force, ModuleBase::matrix &projected_force)
{
    const double to_ev_angstrom = ModuleBase::Ry_to_eV / ModuleBase::BOHR_TO_A;
    projected_force.create(ucell.nat, 3, false);
    int iat = 0;
    for (int it = 0; it < ucell.ntype; ++it)
    {
        const Atom &atom = ucell.atoms[it];
        for (int ia = 0; ia < atom.na; ++ia, ++iat)
        {
            for (int axis = 0; axis < 3; ++axis)
            {
                projected_force(iat, axis) = atom.mbl[ia][axis] == 1 ? force(iat, axis) * to_ev_angstrom : 0.0;
            }
        }
    }
    assert(iat == ucell.nat);
    return projected_force.absmax();
}

double project_cell_stress(
    const UnitCell &ucell,
    const ModuleBase::matrix &stress,
    const std::string &fixed_axes,
    ModuleBase::matrix &projected_virial)
{
    const double virial_scale = ucell.omega * ModuleBase::Ry_to_eV;
    projected_virial = stress * virial_scale;
    if (fixed_axes == "shape" || fixed_axes == "volume")
    {
        const double pressure = (projected_virial(0, 0) + projected_virial(1, 1) + projected_virial(2, 2)) / 3.0;
        if (fixed_axes == "shape")
        {
            projected_virial.zero_out();
            for (int axis = 0; axis < 3; ++axis)
            {
                projected_virial(axis, axis) = pressure;
            }
        }
        else
        {
            for (int axis = 0; axis < 3; ++axis)
            {
                projected_virial(axis, axis) -= pressure;
            }
        }
    }
    else if (fixed_axes != "None")
    {
        // A locked axis fixes a lattice vector, i.e. a row of latvec.
        ModuleBase::matrix lattice_virial = ucell.latvec.to_matrix() * projected_virial;
        for (int row = 0; row < 3; ++row)
        {
            if (ucell.lat_axis_free[row] == 0)
            {
                for (int col = 0; col < 3; ++col)
                {
                    lattice_virial(row, col) = 0.0;
                }
            }
        }
        projected_virial = ucell.GT.to_matrix() * lattice_virial;
    }

    double largest_stress = 0.0;
    for (int row = 0; row < 3; ++row)
    {
        for (int col = 0; col < 3; ++col)
        {
            const double component = std::abs(projected_virial(row, col) / virial_scale);
            if (component > largest_stress)
            {
                largest_stress = component;
            }
        }
    }
    const double to_kbar = ModuleBase::RYDBERG_SI / std::pow(ModuleBase::BOHR_RADIUS_SI, 3) * 1.0e-8;
    return largest_stress * to_kbar;
}

void apply_lattice_step(
    UnitCell &ucell,
    ModuleBase::Matrix3 direction,
    double scale,
    bool fixed_volume,
    bool fixed_ibrav)
{
    // Remove any residual displacement of a locked lattice vector.
    if (ucell.lat_axis_free[0] == 0)
    {
        direction.e11 = 0.0;
        direction.e12 = 0.0;
        direction.e13 = 0.0;
    }
    if (ucell.lat_axis_free[1] == 0)
    {
        direction.e21 = 0.0;
        direction.e22 = 0.0;
        direction.e23 = 0.0;
    }
    if (ucell.lat_axis_free[2] == 0)
    {
        direction.e31 = 0.0;
        direction.e32 = 0.0;
        direction.e33 = 0.0;
    }
    ucell.latvec += direction * scale;

    if (fixed_volume)
    {
        const double volume = std::abs(ucell.latvec.Det()) * std::pow(ucell.lat0, 3);
        ucell.latvec *= std::pow(ucell.omega / volume, 1.0 / 3.0);
    }
    if (fixed_ibrav)
    {
        unitcell::remake_cell(ucell.lat);
    }
}

void apply_ionic_step(
    UnitCell &ucell,
    const ModuleBase::Matrix3 &old_gt,
    ModuleBase::matrix displacement,
    double fraction)
{
    assert(displacement.nr == ucell.nat && displacement.nc == 3);
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        ModuleBase::Vector3<double> cart;
        for (int axis = 0; axis < 3; ++axis)
        {
            cart[axis] = displacement(iat, axis) / ModuleBase::BOHR_TO_A / ucell.lat0;
        }
        const ModuleBase::Vector3<double> direct = cart * old_gt;
        const Atom &atom = ucell.atoms[ucell.iat2it[iat]];
        const ModuleBase::Vector3<int> &movable = atom.mbl[ucell.iat2ia[iat]];
        for (int axis = 0; axis < 3; ++axis)
        {
            displacement(iat, axis) = movable[axis] == 1 ? direct[axis] * fraction : 0.0;
        }
    }

    if (ModuleSymmetry::Symmetry::symm_flag && ucell.symm.all_mbl && ucell.symm.nrotk > 0)
    {
        ucell.symm.symmetrize_vec3_nat(displacement.c);
    }
    unitcell::update_pos_taud(ucell.lat, displacement.c, ucell.ntype, ucell.nat, ucell.atoms);
}

void refresh_cell(UnitCell &ucell, int nspin, std::ofstream &ofs_running)
{
#ifdef __MPI
    // Matrix3 has nine separate members, not an array. Synchronize the lattice
    // before setup_cell_after_vc derives a1/a2/a3, the volume and reciprocal cell.
    ModuleBase::Matrix3 &lat = ucell.latvec;
    double rows[9] = {lat.e11, lat.e12, lat.e13, lat.e21, lat.e22, lat.e23, lat.e31, lat.e32, lat.e33};
    Parallel_Common::bcast_double(rows, 9);
    lat = {rows[0], rows[1], rows[2], rows[3], rows[4], rows[5], rows[6], rows[7], rows[8]};
#endif
    unitcell::setup_cell_after_vc(ucell, ofs_running, nspin);
    ModuleBase::GlobalFunc::DONE(ofs_running, "SETUP UNITCELL");
}
} // namespace relax_geometry
