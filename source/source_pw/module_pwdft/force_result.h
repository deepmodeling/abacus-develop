#ifndef PW_FORCE_RESULT_H
#define PW_FORCE_RESULT_H

#include "source_base/matrix.h"
#include "source_base/vector3.h"

/**
 * @brief PW position and external-field forces in Ry/Bohr.
 * PW RT-TDDFT retains these terms when adding nuclear velocity-derivative forces in its own IonForce result.
 */
struct PWForceResult
{
    //! Sum of position and external-field contributions after symmetry and net-force treatment.
    ModuleBase::matrix total;
    //! Net position and external-field force in Ry/Bohr, before any uniform shift.
    ModuleBase::Vector3<double> net_force{0.0, 0.0, 0.0};

    ModuleBase::matrix local;
    ModuleBase::matrix ion;
    ModuleBase::matrix nonlocal;
    ModuleBase::matrix core;
    ModuleBase::matrix scc;
    ModuleBase::matrix onsite;
    ModuleBase::matrix vdw;
    ModuleBase::matrix field;
    ModuleBase::matrix static_field;
    ModuleBase::matrix gate;
    ModuleBase::matrix solvent;
    ModuleBase::matrix pcc;

    //! Whether assembly removes the uniform net force from total.
    bool shifted = false;
};

#endif
