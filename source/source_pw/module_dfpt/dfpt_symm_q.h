#ifndef DFPT_SYMM_Q_H
#define DFPT_SYMM_Q_H

#include "dfpt_symm.h"

#include <complex>
#include <vector>

namespace ModuleDFPT
{

/// One explicitly unitary or antiunitary little-group operation for a cell-periodic q response.
/// Atomic displacements have cell phase exp(i*2pi*q.L), as in build_dv.
struct QModeOp
{
    ModeOpImage spatial;
    bool conjugate = false;              ///< time reversal acts on the coefficient, not on displacement directions
    ModuleBase::Vector3<double> q_shift; ///< sign*q*kg-q, with sign=-1 for an antiunitary operation
    /// Conjugate displacement action: exp(+i*2pi*q.L_a), where
    /// tau_a*S+t = tau_image + L_a. Density columns transform with U^dagger.
    std::vector<std::complex<double>> density_mode_phase;
    std::vector<int> harmonic_image; ///< source G -> sign*G*kg+q_shift, or -1 outside the supplied list
    std::vector<std::complex<double>> harmonic_phase; ///< exp(-i*2pi*(q+G_image).t)
};

/// Build a single source-q -> target-q action. The integer shift is
/// sign*source_q*kg-target_q; atom cell phases use target_q. Return false
/// on an invalid reciprocal or atom mapping, leaving op unchanged.
bool build_q_mode_image(
    const ModeOpImage &spatial,
    const std::vector<ModuleBase::Vector3<double>> &positions_fractional,
    const ModuleBase::Vector3<double> &source_q,
    const ModuleBase::Vector3<double> &target_q,
    bool conjugate,
    QModeOp &op);

/// Filter a complete mode-action table on sign*q*kg=q+integer and validate
/// the forward atom images, including their cell translations. Empty on
/// invalid input. Time-reversal members are included only when explicitly enabled.
std::vector<QModeOp> build_q_mode_images(
    const std::vector<ModeOpImage> &space_group,
    const std::vector<ModuleBase::Vector3<double>> &positions_fractional,
    const ModuleBase::Vector3<double> &q_fractional,
    bool include_time_reversal);

/// Build exact signed-Miller maps. Return false if the supplied harmonic
/// support is not a permutation under EVERY selected operation. No FFT
/// modulo aliasing, discarded coefficients or Gamma real-part completion.
bool build_q_harmonic_maps(
    std::vector<QModeOp> &ops, const ModuleBase::Vector3<double> &q_fractional,
    const std::vector<ModuleBase::Vector3<int>> &millers);

/// Joint response projection: F -> average T_g C_g(F) U_g^dagger. The mode
/// and harmonic tables must be complete and describe the same group.
/// C_g conjugates antiunitary inputs; the projector is real-linear.
void project_q_drho_modes(
    const std::vector<std::vector<std::complex<double>>> &input, const std::vector<QModeOp> &ops,
    std::vector<std::vector<std::complex<double>>> &output);

/// Complete the bilinear as average U_g C_g(M) U_g^dagger, retaining its
/// complex entries. The displacement action is the CONJUGATE of the
/// density-column mode phase stored above. Applies to both matrix indices.
void reconstruct_q_matrix(const std::vector<QModeOp> &ops, ModuleBase::ComplexMatrix &matrix);

} // namespace ModuleDFPT
#endif // DFPT_SYMM_Q_H
