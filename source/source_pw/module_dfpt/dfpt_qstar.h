#ifndef DFPT_QSTAR_H
#define DFPT_QSTAR_H

#include "dfpt_symm_q.h"

#include <string>
#include <vector>

namespace ModuleDFPT
{
struct QStarGeometry
{
    ModuleBase::Matrix3 lattice;
    std::vector<ModuleBase::Vector3<double>> qpoints;
    std::vector<ModuleBase::Vector3<double>> kpoints;
    std::vector<ModuleBase::Vector3<double>> positions;
    std::vector<ModeOpImage> space_group;
    int fft_grid[3];
    double valence_response_cutoff;
};

/// A target either is its own solved representative, or points to an
/// earlier representative and a source-q -> target-q matrix action.
struct QStarImage
{
    int source = -1;
    QModeOp operation;
};

struct QStarPlan
{
    std::vector<QStarImage> images;
    std::vector<int> representatives;
    std::string fallback_reason;
};

/// Preserve all output slots. Require the bounding boxes of the physical
/// q+G response spheres to fit the signed FFT grid (a conservative check).
/// If the q/k/FFT/support/atom action is invalid,
/// return the actual full list with every point its own representative.
QStarPlan make_q_star_plan(const QStarGeometry &geometry, bool include_time_reversal);

/// Rotate one raw force-constant matrix, before ASR or LO-TO changes it.
void reconstruct_q_star_matrix(const QStarImage &image, ModuleBase::ComplexMatrix &matrix);
} // namespace ModuleDFPT
#endif // DFPT_QSTAR_H
