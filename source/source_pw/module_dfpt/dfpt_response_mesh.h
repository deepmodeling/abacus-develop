#ifndef DFPT_RESPONSE_MESH_H
#define DFPT_RESPONSE_MESH_H

#include "dfpt_symm_q.h"

#include <string>
#include <vector>

namespace ModuleDFPT
{
/// Geometry needed before choosing a response list. All reciprocal vectors
/// use the lattice's dimensionless reciprocal units (without 2pi/lat0).
struct QResponseGeometry
{
    ModuleBase::Matrix3 lattice;
    ModuleBase::Vector3<double> q;
    std::vector<ModeOpImage> space_group;
    std::vector<ModuleBase::Vector3<double>> positions;
    std::vector<ModuleBase::Vector3<double>> full_mesh;
    std::vector<ModuleBase::Vector3<int>> rho_millers;
    int fft_grid[3];
    double valence_response_cutoff; ///< 4*ecutwfc/tpiba^2
};

/// A per-q choice of list AND projector, made before any response NSCF.
/// If support/grid/mesh closure fails, pairs contains the complete mesh
/// with unit orbit weights, ops is empty, and fallback_reason explains why.
struct QResponsePlan
{
    std::vector<KQPair> pairs;
    std::vector<QModeOp> ops;
    std::vector<int> active_rho_indices;
    std::string fallback_reason;
    int full_mesh_size;
};

/// Check the actual k mesh and FFT grid under the selected signed operations.
/// Shared by per-q reduction and reconstruction between different q points.
bool response_mesh_closed(
    const std::vector<QModeOp> &ops, const std::vector<ModuleBase::Vector3<double>> &full_mesh,
    const int (&fft_grid)[3]);

QResponsePlan make_q_response_plan(const QResponseGeometry &geometry, bool include_time_reversal);

/// Embed/project the closed active support without discarding a physical
/// coefficient outside it. Empty/trivial operation sets return the input.
void project_q_response(
    const std::vector<std::vector<std::complex<double>>> &input, const QResponsePlan &plan,
    std::vector<std::vector<std::complex<double>>> &output);
} // namespace ModuleDFPT
#endif // DFPT_RESPONSE_MESH_H
