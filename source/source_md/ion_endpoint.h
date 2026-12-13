#ifndef SOURCE_MD_ION_ENDPOINT_H
#define SOURCE_MD_ION_ENDPOINT_H

#include "source_base/matrix.h"
#include "source_cell/unitcell.h"

namespace ModuleMD
{
/**
 * @brief Optional endpoint evaluation after MD has completed the ionic velocities.
 * PW RT-TDDFT implements this MD-owned contract to refresh traveling-pseudopotential forces and observables.
 */
class IonEndpoint
{
  public:
    virtual ~IonEndpoint() = default;

    /**
     * @brief Evaluate and publish the completed ionic endpoint.
     * @param cell UnitCell with synchronized endpoint positions and full-step velocities.
     * @param istep Local MD node index, including initialization at zero.
     * @param[out] force Final type-major forces in Ry/Bohr, supplied on every call.
     * @param[out] energy Final potential energy in Ry, supplied on every call.
     */
    virtual void finish_ions(
        UnitCell *cell,
        int istep,
        ModuleBase::matrix *force,
        double *energy) = 0;
};
} // namespace ModuleMD

#endif
