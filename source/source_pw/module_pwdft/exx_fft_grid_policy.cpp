#include "source_pw/module_pwdft/exx_fft_grid_policy.h"

#include "source_cell/module_symmetry/symmetry.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <set>
#include <sstream>
#include <tuple>

namespace hamilt
{
namespace
{
const double INTEGRAL_TOLERANCE = 1.0e-8;
const std::size_t BYTES_PER_MIB = 1024u * 1024u;
const std::size_t DEFAULT_GRID_ENLARGEMENT_BUDGET_BYTES = 256u * BYTES_PER_MIB;
const std::size_t DEFAULT_GRID_ENLARGEMENT_FACTOR = 4u;

bool is_integral(const double value)
{
    return std::isfinite(value) && std::abs(value - std::round(value)) < INTEGRAL_TOLERANCE;
}

int grid_dimension(const ExxFftGrid& grid, const int axis)
{
    return axis == 0 ? grid.nx : (axis == 1 ? grid.ny : grid.nz);
}

double rotation_coefficient(const ModuleBase::Matrix3& rot, const int src, const int dst)
{
    const double coeff[3][3] = {{rot.e11, rot.e12, rot.e13}, {rot.e21, rot.e22, rot.e23}, {rot.e31, rot.e32, rot.e33}};
    return coeff[src][dst];
}

double translation_component(const ModuleBase::Vector3<double>& trans, const int axis)
{
    return axis == 0 ? trans.x : (axis == 1 ? trans.y : trans.z);
}

void append_failure(
    std::vector<ExxFftGridFailure>& failures,
    const ExxFftGridCondition condition,
    const int op_idx,
    const int symop,
    const int dst_axis,
    const int src_axis,
    const double coeff,
    const double val)
{
    ExxFftGridFailure failure;
    failure.condition = condition;
    failure.operation_index = op_idx;
    failure.symop = symop;
    failure.target_axis = dst_axis;
    failure.source_axis = src_axis;
    failure.coefficient = coeff;
    failure.value = val;
    failures.push_back(failure);
}

std::vector<int> fft_friendly_dimensions(const int minimum, const int maximum)
{
    std::vector<int> dims;
    if (minimum <= 0 || maximum < minimum)
    {
        return dims;
    }
    for (long long f2 = 1; f2 <= maximum; f2 *= 2)
    {
        for (long long f3 = f2; f3 <= maximum; f3 *= 3)
        {
            for (long long v = f3; v <= maximum; v *= 5)
            {
                if (v >= minimum)
                {
                    dims.push_back(static_cast<int>(v));
                }
                if (v > maximum / 5)
                {
                    break;
                }
            }
            if (f3 > maximum / 3)
            {
                break;
            }
        }
        if (f2 > maximum / 2)
        {
            break;
        }
    }
    std::sort(dims.begin(), dims.end());
    dims.erase(std::unique(dims.begin(), dims.end()), dims.end());
    return dims;
}

struct GridCandidate
{
    std::size_t x_index = 0;
    std::size_t y_index = 0;
    std::size_t z_index = 0;
    ExxFftGrid grid;
    std::size_t points = 0;
};

struct GridCandidateLater
{
    bool operator()(const GridCandidate& lhs, const GridCandidate& rhs) const
    {
        if (rhs.points != lhs.points) { return rhs.points < lhs.points; }
        if (rhs.grid.nx != lhs.grid.nx) { return rhs.grid.nx < lhs.grid.nx; }
        if (rhs.grid.ny != lhs.grid.ny) { return rhs.grid.ny < lhs.grid.ny; }
        return rhs.grid.nz < lhs.grid.nz;
    }
};

using CandidateQueue = std::priority_queue<GridCandidate, std::vector<GridCandidate>, GridCandidateLater>;
using IndexTriple = std::tuple<std::size_t, std::size_t, std::size_t>;

void enqueue_candidate(
    const std::vector<int>& xs,
    const std::vector<int>& ys,
    const std::vector<int>& zs,
    const std::size_t xi,
    const std::size_t yi,
    const std::size_t zi,
    std::set<IndexTriple>& queued,
    CandidateQueue& candidates)
{
    if (xi >= xs.size() || yi >= ys.size() || zi >= zs.size())
    {
        return;
    }
    const IndexTriple key(xi, yi, zi);
    if (!queued.insert(key).second)
    {
        return;
    }
    GridCandidate cand;
    cand.x_index = xi;
    cand.y_index = yi;
    cand.z_index = zi;
    cand.grid = ExxFftGrid(xs[xi], ys[yi], zs[zi]);
    if (checked_exx_fft_grid_points(cand.grid, cand.points))
    {
        candidates.push(cand);
    }
}

const char* axis_name(const int axis)
{
    const char* names[3] = {"x", "y", "z"};
    return (axis >= 0 && axis < 3) ? names[axis] : "?";
}

const char* stop_reason_description(const ExxFftGridStopReason reason)
{
    if (reason == ExxFftGridStopReason::invalid_initial_grid) { return "the initial FFT dimensions are invalid or overflow the grid size"; }
    if (reason == ExxFftGridStopReason::memory_limit) { return "the next enlarged FFT grid exceeds the defensive memory search limit"; }
    if (reason == ExxFftGridStopReason::trial_limit) { return "the candidate-trial limit was reached"; }
    if (reason == ExxFftGridStopReason::candidates_exhausted) { return "no further FFT-friendly candidate exists within the search limits"; }
    return "the search ended without a compatible grid";
}
} // namespace

int choose_auto_exx_batch_size(
    const int nbands,
    const int grid_size,
    const std::size_t complex_bytes,
    const bool is_gpu)
{
    if (nbands <= 1)
    {
        return 1;
    }
    if (grid_size <= 0 || complex_bytes == 0)
    {
        return nbands;
    }
    const std::size_t target_bytes = is_gpu ? EXX_AUTO_BATCH_GPU_TARGET_BYTES : EXX_AUTO_BATCH_CPU_TARGET_BYTES;
    const std::size_t grid_points = static_cast<std::size_t>(grid_size);
    if (grid_points > std::numeric_limits<std::size_t>::max() / complex_bytes)
    {
        return 1;
    }
    const std::size_t bytes_per_band = grid_points * complex_bytes;
    const std::size_t max_bands = target_bytes / bytes_per_band;
    if (max_bands >= static_cast<std::size_t>(nbands))
    {
        return nbands;
    }
    if (max_bands <= 1u)
    {
        return 1;
    }
    // Round down to a power of two so same-k triangular splits reuse the same FFT plan widths.
    int chunk = 1;
    while (static_cast<std::size_t>(chunk) <= max_bands / 2u)
    {
        chunk *= 2;
    }
    return chunk;
}

bool checked_exx_fft_grid_points(const ExxFftGrid& grid, std::size_t& points)
{
    points = 0;
    if (grid.nx <= 0 || grid.ny <= 0 || grid.nz <= 0)
    {
        return false;
    }
    const std::size_t nx = static_cast<std::size_t>(grid.nx);
    const std::size_t ny = static_cast<std::size_t>(grid.ny);
    const std::size_t nz = static_cast<std::size_t>(grid.nz);
    const std::size_t max_int = static_cast<std::size_t>(std::numeric_limits<int>::max());
    if (nx > max_int / ny)
    {
        return false;
    }
    const std::size_t nxy = nx * ny;
    if (nxy > max_int / nz)
    {
        return false;
    }
    points = nxy * nz;
    return true;
}

bool is_exx_fft_friendly_dimension(int dimension)
{
    if (dimension <= 0)
    {
        return false;
    }
    const int factors[3] = {2, 3, 5};
    for (int i = 0; i < 3; ++i)
    {
        while (dimension % factors[i] == 0)
        {
            dimension /= factors[i];
        }
    }
    return dimension == 1;
}

ExxFftGridCompatibility check_exx_fft_grid_compatibility(
    const ExxFftGrid& grid,
    const std::vector<ExxSymmetryGridOperation>& operations)
{
    ExxFftGridCompatibility result;
    std::size_t ignored_points = 0;
    if (!checked_exx_fft_grid_points(grid, ignored_points))
    {
        append_failure(result.failures, ExxFftGridCondition::invalid_dimensions, -1, -1, -1, -1, 0.0, 0.0);
        return result;
    }
    for (std::size_t op_idx = 0; op_idx < operations.size(); ++op_idx)
    {
        const ExxSymmetryGridOperation& op = operations[op_idx];
        for (int dst = 0; dst < 3; ++dst)
        {
            for (int src = 0; src < 3; ++src)
            {
                const double coeff = rotation_coefficient(op.rotation, src, dst);
                if (std::abs(coeff) < INTEGRAL_TOLERANCE)
                {
                    continue;
                }
                const double val = coeff * grid_dimension(grid, dst) / grid_dimension(grid, src);
                if (!is_integral(val))
                {
                    append_failure(result.failures, ExxFftGridCondition::rotation_ratio,
                                   static_cast<int>(op_idx), op.symop, dst, src, coeff, val);
                }
            }
            const double t_coeff = translation_component(op.translation, dst);
            const double t_val = t_coeff * grid_dimension(grid, dst);
            if (!is_integral(t_val))
            {
                append_failure(result.failures, ExxFftGridCondition::translation,
                               static_cast<int>(op_idx), op.symop, dst, -1, t_coeff, t_val);
            }
        }
    }
    result.compatible = result.failures.empty();
    return result;
}

ExxFftGridPolicyResult choose_exx_fft_grid(const ExxFftGridPolicyInput& input)
{
    ExxFftGridPolicyResult result;
    result.grid = input.initial_grid;
    result.max_grid_points = input.max_grid_points;
    result.initial_compatibility = check_exx_fft_grid_compatibility(input.initial_grid, input.operations);
    result.last_attempted_grid = input.initial_grid;
    result.last_compatibility = result.initial_compatibility;
    const std::size_t trial_limit = std::min(input.max_candidate_trials, EXX_FFT_GRID_MAX_CANDIDATE_TRIALS);

    std::size_t initial_points = 0;
    if (!checked_exx_fft_grid_points(input.initial_grid, initial_points))
    {
        result.requires_full_k_fallback = true;
        result.stop_reason = ExxFftGridStopReason::invalid_initial_grid;
        return result;
    }
    if (result.initial_compatibility.compatible)
    {
        result.found = true;
        result.grid_points = initial_points;
        return result;
    }
    if (input.max_grid_points < initial_points || trial_limit == 0)
    {
        result.requires_full_k_fallback = true;
        result.stop_reason = (input.max_grid_points < initial_points) ? ExxFftGridStopReason::memory_limit
                                                                      : ExxFftGridStopReason::trial_limit;
        return result;
    }

    const std::size_t int_max = static_cast<std::size_t>(std::numeric_limits<int>::max());
    const std::size_t max_x = input.max_grid_points / static_cast<std::size_t>(input.initial_grid.ny)
                              / static_cast<std::size_t>(input.initial_grid.nz);
    const std::size_t max_y = input.max_grid_points / static_cast<std::size_t>(input.initial_grid.nx)
                              / static_cast<std::size_t>(input.initial_grid.nz);
    const std::size_t max_z = input.max_grid_points / static_cast<std::size_t>(input.initial_grid.nx)
                              / static_cast<std::size_t>(input.initial_grid.ny);
    const bool memory_bounded = max_x < int_max || max_y < int_max || max_z < int_max;
    const std::vector<int> xs = fft_friendly_dimensions(input.initial_grid.nx, static_cast<int>(std::min(max_x, int_max)));
    const std::vector<int> ys = fft_friendly_dimensions(input.initial_grid.ny, static_cast<int>(std::min(max_y, int_max)));
    const std::vector<int> zs = fft_friendly_dimensions(input.initial_grid.nz, static_cast<int>(std::min(max_z, int_max)));
    if (xs.empty() || ys.empty() || zs.empty())
    {
        result.requires_full_k_fallback = true;
        result.stop_reason = ExxFftGridStopReason::memory_limit;
        return result;
    }

    CandidateQueue candidates;
    std::set<IndexTriple> queued;
    enqueue_candidate(xs, ys, zs, 0u, 0u, 0u, queued, candidates);
    while (!candidates.empty())
    {
        const GridCandidate cand = candidates.top();
        candidates.pop();
        if (cand.points > input.max_grid_points)
        {
            result.requires_full_k_fallback = true;
            result.stop_reason = ExxFftGridStopReason::memory_limit;
            return result;
        }
        if (result.candidates_tested >= trial_limit)
        {
            result.requires_full_k_fallback = true;
            result.stop_reason = ExxFftGridStopReason::trial_limit;
            return result;
        }
        ++result.candidates_tested;
        const ExxFftGridCompatibility compat = check_exx_fft_grid_compatibility(cand.grid, input.operations);
        result.last_attempted_grid = cand.grid;
        result.last_compatibility = compat;
        if (compat.compatible)
        {
            result.found = true;
            result.adjusted = (cand.grid != input.initial_grid);
            result.grid = cand.grid;
            result.grid_points = cand.points;
            return result;
        }
        const std::size_t next_x = cand.x_index + 1u;
        const std::size_t next_y = cand.y_index + 1u;
        const std::size_t next_z = cand.z_index + 1u;
        enqueue_candidate(xs, ys, zs, next_x, cand.y_index, cand.z_index, queued, candidates);
        enqueue_candidate(xs, ys, zs, cand.x_index, next_y, cand.z_index, queued, candidates);
        enqueue_candidate(xs, ys, zs, cand.x_index, cand.y_index, next_z, queued, candidates);
    }
    result.requires_full_k_fallback = true;
    result.stop_reason = memory_bounded ? ExxFftGridStopReason::memory_limit
                                        : ExxFftGridStopReason::candidates_exhausted;
    return result;
}

std::size_t default_exx_fft_grid_max_points(const ExxFftGrid& initial_grid, const std::size_t complex_bytes)
{
    std::size_t initial_points = 0;
    if (!checked_exx_fft_grid_points(initial_grid, initial_points))
    {
        return 0;
    }
    const std::size_t max_int = static_cast<std::size_t>(std::numeric_limits<int>::max());
    const std::size_t factor_cap = (initial_points <= max_int / DEFAULT_GRID_ENLARGEMENT_FACTOR)
                                       ? (initial_points * DEFAULT_GRID_ENLARGEMENT_FACTOR)
                                       : max_int;
    if (complex_bytes == 0)
    {
        return factor_cap;
    }
    const std::size_t budget_points = std::min(DEFAULT_GRID_ENLARGEMENT_BUDGET_BYTES / complex_bytes, max_int);
    return std::max(initial_points, std::min(factor_cap, budget_points));
}

std::vector<ExxSymmetryGridOperation> extract_symmetry_grid_operations(const ModuleSymmetry::Symmetry& symm)
{
    std::vector<ExxSymmetryGridOperation> ops;
    if (symm.nrotk <= 0)
    {
        return ops;
    }
    ops.reserve(static_cast<std::size_t>(symm.nrotk));
    for (int isym = 0; isym < symm.nrotk; ++isym)
    {
        ExxSymmetryGridOperation op;
        op.symop = isym;
        op.rotation = symm.gmatrix[isym];
        op.translation = symm.gtrans[isym];
        ops.push_back(op);
    }
    return ops;
}

bool can_use_reduced_k_exx_fft_grid(
    const int nx,
    const int ny,
    const int nz,
    const ModuleSymmetry::Symmetry& symm,
    const std::size_t complex_bytes,
    std::string* reason)
{
    ExxFftGridPolicyInput input;
    input.initial_grid = ExxFftGrid(nx, ny, nz);
    input.operations = extract_symmetry_grid_operations(symm);
    input.max_grid_points = default_exx_fft_grid_max_points(input.initial_grid, complex_bytes);
    const ExxFftGridPolicyResult result = choose_exx_fft_grid(input);
    if (!result.found && reason != nullptr)
    {
        *reason = describe_exx_fft_grid_fallback(input, result);
    }
    return result.found;
}

std::string describe_exx_fft_grid_incompatibility(
    const ExxFftGrid& grid,
    const std::vector<ExxSymmetryGridOperation>& operations,
    const ExxFftGridCompatibility& compatibility)
{
    std::ostringstream oss;
    oss << "EXX FFT grid (" << grid.nx << ", " << grid.ny << ", " << grid.nz
        << ") is incompatible with " << operations.size() << " symmetry operation(s)";
    if (!compatibility.failures.empty())
    {
        const ExxFftGridFailure& first = compatibility.failures.front();
        oss << ": first failure symop=" << first.symop;
        if (first.condition == ExxFftGridCondition::rotation_ratio)
        {
            oss << " rotation ratio R[" << axis_name(first.source_axis) << "," << axis_name(first.target_axis)
                << "]*N_" << axis_name(first.target_axis) << "/N_" << axis_name(first.source_axis)
                << "=" << first.value;
        }
        else if (first.condition == ExxFftGridCondition::translation)
        {
            oss << " fractional translation tau_" << axis_name(first.target_axis)
                << "*N_" << axis_name(first.target_axis) << "=" << first.value;
        }
        else
        {
            oss << " invalid grid dimensions";
        }
    }
    return oss.str();
}

std::string describe_exx_fft_grid_fallback(
    const ExxFftGridPolicyInput& input,
    const ExxFftGridPolicyResult& result)
{
    std::ostringstream oss;
    oss << describe_exx_fft_grid_incompatibility(input.initial_grid, input.operations, result.initial_compatibility)
        << "; falling back to full-k (symmetry=-1) because " << stop_reason_description(result.stop_reason)
        << " (tested " << result.candidates_tested << " candidate(s), max_grid_points=" << result.max_grid_points
        << ")";
    return oss.str();
}

} // namespace hamilt
