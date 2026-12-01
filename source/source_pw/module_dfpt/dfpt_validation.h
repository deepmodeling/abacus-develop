#ifndef DFPT_VALIDATION_H
#define DFPT_VALIDATION_H

#include "source_base/matrix.h"

namespace ModuleDFPT
{

/// A response calculation requires a converged ground-state SCF endpoint.
void validate_scf_convergence(bool converged);

/// Reject fractional occupations and an occupied/empty degeneracy or
/// inversion. Eigenvalues use Ry. A fully occupied supplied band set is
/// allowed: its conduction complement can contain uncomputed PW states.
void validate_insulating_occupations(const ModuleBase::matrix &weights, const ModuleBase::matrix &eigenvalues);

} // namespace ModuleDFPT
#endif // DFPT_VALIDATION_H
