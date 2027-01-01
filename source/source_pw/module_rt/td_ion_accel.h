#ifndef PW_TD_ION_ACCEL_H
#define PW_TD_ION_ACCEL_H

#include "source_base/matrix.h"
#include "source_cell/unitcell.h"
#include "source_estate/elecstate.h"
#include "source_pw/module_pwdft/force_result.h"
#include "source_pw/module_rt/td_ion_pi_pw.h"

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

//! Combine the Ry/Bohr position force and the nuclear velocity derivatives in Hartree units.
void finish_ion_force(const UnitCell &cell, const PiDerivs &nuclear, IonForce *force);

//! Correct the predicted force after Verlet updates velocities at fixed positions and orbitals.
template <typename Device>
void correct_ion_force(
    UnitCell &cell,
    const PiDerivs &nuclear,
    const hamilt::NLOrbData &nl,
    const elecstate::ElecState &estate,
    const ModulePW::PW_Basis_K &basis,
    const pseudopot_cell_vnl &pp,
    const psi::Psi<std::complex<double>, Device> &wave,
    IonForce *force);
} // namespace pw

#endif
