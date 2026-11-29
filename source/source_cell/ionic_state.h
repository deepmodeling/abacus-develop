#ifndef IONIC_STATE_H
#define IONIC_STATE_H

#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include "source_cell/unitcell.h"

#include <vector>

namespace unitcell
{
//! Stable type-major atom identity and physical Cartesian data.
struct IonicAtom
{
    int id = 0;
    int type = 0;
    int index = 0;
    ModuleBase::Vector3<int> movable;
    ModuleBase::Vector3<double> frac;
    ModuleBase::Vector3<double> position; ///< Continuous Cartesian position in Bohr.
    ModuleBase::Vector3<double> velocity; ///< Bohr per Hartree atomic time.
    ModuleBase::Vector3<double> disp;     ///< Unwrapped MD displacement in Bohr.
};

/**
 * @brief Ionic positions and velocities sampled at one physical time.
 * PW RT-TDDFT uses these values to sample the MD prediction during electronic propagation and retries.
 */
struct IonicState
{
    double time = 0.0;
    double lat0 = 0.0;
    ModuleBase::Matrix3 lattice;
    std::vector<IonicAtom> atoms;
};

//! Capture a complete ionic state at the given Hartree atomic time.
IonicState capture_ions(const UnitCell &cell, double time);

//! Cartesian positions in units of lat0, ordered by atom type.
std::vector<ModuleBase::Vector3<double>> cell_positions(const UnitCell &cell);

//! Compare sampled Cartesian positions without allocating a cell snapshot.
bool same_positions(const UnitCell &cell, const std::vector<ModuleBase::Vector3<double>> &positions);
} // namespace unitcell

#endif
