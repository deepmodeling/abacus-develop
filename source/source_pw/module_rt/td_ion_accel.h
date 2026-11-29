#ifndef PW_TD_ION_ACCEL_H
#define PW_TD_ION_ACCEL_H

#include "source_base/matrix.h"
#include "source_cell/unitcell.h"
#include "source_pw/module_pwdft/force_result.h"

namespace pw
{
//! Endpoint force contributions in Ry/Bohr and effective-inertia residual.
struct IonForce
{
    PWForceResult position;
    //! Nuclear-velocity contribution dPi/dt.
    ModuleBase::matrix vel_force;
    //! Force maintaining zero acceleration in constrained directions, separate from total.
    ModuleBase::matrix reaction;
    //! Position and nuclear-velocity forces, excluding constraint reactions.
    ModuleBase::matrix total;
    ModuleBase::Vector3<double> net_force{0.0, 0.0, 0.0};
    //! Maximum relative force-balance residual over all movable Cartesian components.
    double residual = 0.0;
};

/** @brief Overwrite endpoint forces from the position force and Hartree-unit nuclear derivatives.
 * @param velocity_dep Enable the effective-inertia equation; false leaves hess and rate unused.
 */
void finish_ion_force(
    const UnitCell &cell,
    const ModuleBase::matrix &hess,
    const ModuleBase::matrix &rate,
    const bool &velocity_dep,
    IonForce *force);

} // namespace pw

#endif
