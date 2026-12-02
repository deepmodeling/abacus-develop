#ifndef DFPT_VALIDATION_H
#define DFPT_VALIDATION_H

#include "source_base/matrix.h"
#include "source_base/vector3.h"

#include <vector>

namespace ModuleDFPT
{

/// A response calculation requires a converged ground-state SCF endpoint.
void validate_scf_convergence(bool converged);

/// Reject fractional occupations and an occupied/empty degeneracy or
/// inversion. Eigenvalues use Ry. A fully occupied supplied band set is
/// allowed: its conduction complement can contain uncomputed PW states.
void validate_insulating_occupations(const ModuleBase::matrix &weights, const ModuleBase::matrix &eigenvalues);

/// Retain requested bands up to the actual basis capacity, including all
/// occupied states. Empty eigenstates are useful but are not mandatory.
int response_band_count(int requested, int occupied, int capacity);

/// Check the occupied/empty gap over the UNION of k and k+q spectra.
/// Each row contains only computed bands; no padded eigenvalues are used.
void validate_response_spectra(const std::vector<std::vector<double>> &spectra, int occupied);

/// Guard for callers without the original full uniform mesh. Such an IBZ
/// list cannot seed a per-q response list or a genuine full-mesh fallback.
void validate_response_symmetry(const ModuleBase::Vector3<double> &q_fractional, bool ibz_requested);

} // namespace ModuleDFPT
#endif // DFPT_VALIDATION_H
