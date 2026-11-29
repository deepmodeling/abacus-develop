#include "source_pw/module_rt/td_ion_pw.h"

#include "source_base/tool_quit.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_hamilt/module_ewald/h_ewald_pw.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace pw
{
namespace
{
bool same_time(const double a, const double b)
{
    const double scale = std::max({1.0, std::abs(a), std::abs(b)});
    return std::abs(a - b) <= 32.0 * std::numeric_limits<double>::epsilon() * scale;
}
} // namespace

TDIonPath::TDIonPath(
    const unitcell::IonicState &origin,
    const UnitCell &cell,
    const double left,
    const double right)
    : left_(origin), right_(origin)
{
    const double dt = right - left;
    if (!(dt > 0.0) || !same_time(origin.time, left))
    {
        ModuleBase::WARNING_QUIT(
            "TDIonPath", "An ionic path requires a positive interval joined to its accepted origin.");
    }

    // Preserve unwrapped MD displacements so electronic retries sample the same path across periodic boundaries.
    left_.time = left;
    right_.time = right;
    fixed_ = true;
    for (unitcell::IonicAtom &atom : right_.atoms)
    {
        const Atom &source = cell.atoms[atom.type];
        const unitcell::IonicAtom &previous = left_.atoms[atom.id];
        atom.disp = source.dis[atom.index] * cell.latvec * cell.lat0;
        atom.position = previous.position + atom.disp;
        atom.frac = source.taud[atom.index];
        // The actual Verlet drift determines the endpoint of the quadratic prediction.
        atom.velocity = atom.disp * (2.0 / dt) - previous.velocity;
        for (int axis = 0; axis < 3; ++axis)
        {
            if (atom.movable[axis] != 0)
            {
                fixed_ = false;
            }
            else
            {
                atom.velocity[axis] = 0.0;
            }
        }
    }
}

unitcell::IonicState TDIonPath::at(const double time) const
{
    if (!std::isfinite(time))
    {
        ModuleBase::WARNING_QUIT("TDIonPath::at", "Nonfinite ionic sampling time.");
    }
    if (same_time(time, left_.time))
    {
        return left_;
    }
    if (same_time(time, right_.time))
    {
        return right_;
    }
    if (time < left_.time || time > right_.time)
    {
        ModuleBase::WARNING_QUIT("TDIonPath::at", "Ionic sample lies outside the original MD interval.");
    }

    const double dt = right_.time - left_.time;
    const double elapsed = time - left_.time;
    const double fraction = elapsed / dt;
    const ModuleBase::Matrix3 inverse = left_.lattice.Inverse();
    unitcell::IonicState sample = left_;
    sample.time = time;
    for (unitcell::IonicAtom &atom : sample.atoms)
    {
        const unitcell::IonicAtom &origin = left_.atoms[atom.id];
        const ModuleBase::Vector3<double> curve = right_.atoms[atom.id].disp - origin.velocity * dt;
        atom.disp = origin.velocity * elapsed + curve * (fraction * fraction);
        atom.position = origin.position + atom.disp;
        atom.velocity = origin.velocity + curve * (2.0 * fraction / dt);
        atom.frac = atom.position / sample.lat0 * inverse;
        for (int axis = 0; axis < 3; ++axis)
        {
            atom.frac[axis] -= std::floor(atom.frac[axis]);
        }
    }
    return sample;
}

TDIonPW::TDIonPW(
    UnitCell *cell,
    Structure_Factor *sf,
    const Parallel_Grid &grid,
    const ModulePW::PW_Basis &rho_basis,
    Charge *charge,
    const bool *numeric,
    bool has_float)
    : cell_(*cell), sf_(*sf), grid_(grid), rho_basis_(rho_basis), charge_(*charge), has_float_(has_float)
{
    // Cache element core transforms once because ion motion changes only their structure factors on a fixed grid.
    module_charge::cal_core_rad(cell_, numeric, rho_basis_, &core_rad_);
}

void TDIonPW::bind(const unitcell::IonicState &sample)
{
    // Apply endpoint positions and velocities before refreshing its density-dependent quantities.
    bool changed = state_.atoms.empty();
    for (const unitcell::IonicAtom &atom : sample.atoms)
    {
        Atom &target = cell_.atoms[atom.type];
        changed = changed || !(target.taud[atom.index] == atom.frac);
        if (!state_.atoms.empty())
        {
            changed = changed || !(state_.atoms[atom.id].frac == atom.frac);
        }
        target.taud[atom.index] = atom.frac;
        target.tau[atom.index] = atom.frac * cell_.latvec;
        target.vel[atom.index] = atom.velocity;
    }

    if (changed)
    {
        // Refresh endpoint phases used by the ordinary PW force and potential interfaces.
        sf_.cal_phase(cell_, rho_basis_, has_float_);
    }
    state_ = sample;
}

void TDIonPW::update_pot(const unitcell::IonicState &sample, elecstate::Potential *pot)
{
    // The shared geometry always belongs to a density endpoint.
    bool changed = state_.atoms.empty();
    for (const unitcell::IonicAtom &atom : sample.atoms)
    {
        changed = changed || !(state_.atoms[atom.id].frac == atom.frac);
    }
    bind(sample);

    if (changed)
    {
        sf_.cal_sf(cell_, grid_, rho_basis_);
        module_charge::set_rho_core(cell_, sf_.strucFac, core_rad_, charge_.rho_core, charge_.rhog_core, rho_basis_);
    }

    const elecstate::TDFieldManager *field = pot->td_field_manager();
    // Time-dependent scalar fields are part of the fixed potential components.
    if (changed || !field->uses_vector_potential())
    {
        pot->init_pot(&charge_);
    }
    else
    {
        // Reuse the fixed ionic potential and update only charge-dependent terms for an unchanged velocity-gauge
        // endpoint.
        pot->update_from_charge(&charge_, &cell_);
    }
}

const unitcell::IonicState &TDIonPW::state() const { return state_; }

double TDIonPW::cal_ewald(const int &test_energy, std::ofstream *log)
{
    return H_Ewald_pw::compute_ewald(cell_, &rho_basis_, sf_.strucFac, test_energy, *log);
}

} // namespace pw
