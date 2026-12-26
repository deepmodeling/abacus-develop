#ifndef DFPT_SYMM_Q_H
#define DFPT_SYMM_Q_H

#include "dfpt_symm.h"

#include <complex>
#include <vector>

namespace ModuleDFPT
{

/// One UNITARY little-group operation for a cell-periodic q response.
/// Atomic displacements have cell phase exp(i*2pi*q.L), as in build_dv.
struct QModeOp
{
    ModeOpImage spatial;
    ModuleBase::Vector3<double> q_shift; ///< q*kg-q, an integer reciprocal vector
    /// Conjugate displacement action: exp(+i*2pi*q.L_a), where
    /// tau_a*S+t = tau_image + L_a. Density columns transform with U^dagger.
    std::vector<std::complex<double>> density_mode_phase;
    std::vector<int> harmonic_image;                  ///< source G -> G*kg+q_shift, or -1 outside the supplied list
    std::vector<std::complex<double>> harmonic_phase; ///< exp(-i*2pi*(q+G_image).t)
};

/// Filter a complete mode-action table on q*kg=q+integer and validate
/// the forward atom images, including their cell translations. Empty on
/// invalid input. No time-reversal reduction is implicit in this table.
std::vector<QModeOp> build_q_mode_images(
    const std::vector<ModeOpImage> &space_group, const std::vector<ModuleBase::Vector3<double>> &positions_fractional,
    const ModuleBase::Vector3<double> &q_fractional);

/// Build exact signed-Miller maps. Return false if the supplied harmonic
/// support is not a permutation under EVERY selected operation. No FFT
/// modulo aliasing, discarded coefficients or Gamma real-part completion.
bool build_q_harmonic_maps(
    std::vector<QModeOp> &ops, const ModuleBase::Vector3<double> &q_fractional,
    const std::vector<ModuleBase::Vector3<int>> &millers);

/// Joint response projection: F -> average T_g F U_g^dagger. The mode
/// and harmonic tables must be complete and describe the same group.
void project_q_drho_modes(
    const std::vector<std::vector<std::complex<double>>> &drho_g, const std::vector<QModeOp> &ops,
    std::vector<std::vector<std::complex<double>>> &sym_drho_g);

/// Complete the bilinear as average U_g M U_g^dagger, retaining its
/// complex entries. The displacement action is the CONJUGATE of the
/// density-column mode phase stored above. Applies to both matrix indices.
void reconstruct_q_matrix(const std::vector<QModeOp> &ops, ModuleBase::ComplexMatrix &matrix);

} // namespace ModuleDFPT
#endif // DFPT_SYMM_Q_H
