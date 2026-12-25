#ifndef EXX_FFT_GRID_POLICY_H
#define EXX_FFT_GRID_POLICY_H

#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <cstddef>
#include <string>
#include <vector>

namespace ModuleSymmetry
{
class Symmetry;
}

namespace hamilt
{
constexpr std::size_t EXX_FFT_GRID_MAX_CANDIDATE_TRIALS = 4096u;
constexpr std::size_t EXX_AUTO_BATCH_GPU_TARGET_BYTES = 32u * 1024u * 1024u;
constexpr std::size_t EXX_AUTO_BATCH_CPU_TARGET_BYTES = 64u * 1024u * 1024u;

//! Choose a cache- and memory-aware band chunk width when exx_batch_size == 0.
int choose_auto_exx_batch_size(
    int nbands,
    int grid_size,
    std::size_t complex_bytes,
    bool is_gpu);

struct ExxFftGrid
{
    int nx = 0;
    int ny = 0;
    int nz = 0;

    ExxFftGrid() = default;
    ExxFftGrid(int nx_in, int ny_in, int nz_in) : nx(nx_in), ny(ny_in), nz(nz_in) {}

    bool operator==(const ExxFftGrid& other) const
    {
        return this->nx == other.nx && this->ny == other.ny && this->nz == other.nz;
    }

    bool operator!=(const ExxFftGrid& other) const
    {
        return this->nx != other.nx || this->ny != other.ny || this->nz != other.nz;
    }
};

struct ExxSymmetryGridOperation
{
    int symop = 0;
    ModuleBase::Matrix3 rotation;
    ModuleBase::Vector3<double> translation;
};

enum class ExxFftGridCondition
{
    invalid_dimensions,
    rotation_ratio,
    translation
};

struct ExxFftGridFailure
{
    ExxFftGridCondition condition = ExxFftGridCondition::invalid_dimensions;
    int operation_index = -1;
    int symop = -1;
    int target_axis = -1;
    int source_axis = -1;
    double coefficient = 0.0;
    double value = 0.0;
};

struct ExxFftGridCompatibility
{
    bool compatible = false;
    std::vector<ExxFftGridFailure> failures;
};

enum class ExxFftGridStopReason
{
    none,
    invalid_initial_grid,
    memory_limit,
    trial_limit,
    candidates_exhausted
};

struct ExxFftGridPolicyInput
{
    ExxFftGrid initial_grid;
    std::vector<ExxSymmetryGridOperation> operations;
    std::size_t max_grid_points = 0;
    std::size_t max_candidate_trials = EXX_FFT_GRID_MAX_CANDIDATE_TRIALS;
};

struct ExxFftGridPolicyResult
{
    bool found = false;
    bool adjusted = false;
    bool requires_full_k_fallback = false;
    ExxFftGrid grid;
    ExxFftGrid last_attempted_grid;
    std::size_t grid_points = 0;
    std::size_t max_grid_points = 0;
    std::size_t candidates_tested = 0;
    ExxFftGridStopReason stop_reason = ExxFftGridStopReason::none;
    ExxFftGridCompatibility initial_compatibility;
    ExxFftGridCompatibility last_compatibility;
};

bool checked_exx_fft_grid_points(const ExxFftGrid& grid, std::size_t& points);

bool is_exx_fft_friendly_dimension(int dimension);

ExxFftGridCompatibility check_exx_fft_grid_compatibility(
    const ExxFftGrid& grid,
    const std::vector<ExxSymmetryGridOperation>& operations);

ExxFftGridPolicyResult choose_exx_fft_grid(const ExxFftGridPolicyInput& input);

std::size_t default_exx_fft_grid_max_points(
    const ExxFftGrid& initial_grid,
    std::size_t complex_bytes);

std::vector<ExxSymmetryGridOperation> extract_symmetry_grid_operations(
    const ModuleSymmetry::Symmetry& symm);

bool can_use_reduced_k_exx_fft_grid(
    int nx,
    int ny,
    int nz,
    const ModuleSymmetry::Symmetry& symm,
    std::size_t complex_bytes,
    std::string* reason);

std::string describe_exx_fft_grid_incompatibility(
    const ExxFftGrid& grid,
    const std::vector<ExxSymmetryGridOperation>& operations,
    const ExxFftGridCompatibility& compatibility);

std::string describe_exx_fft_grid_fallback(
    const ExxFftGridPolicyInput& input,
    const ExxFftGridPolicyResult& result);

} // namespace hamilt

#endif // EXX_FFT_GRID_POLICY_H
