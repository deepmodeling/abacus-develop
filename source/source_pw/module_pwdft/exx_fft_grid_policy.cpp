#include "source_pw/module_pwdft/exx_fft_grid_policy.h"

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
const double INT_TOL = 1.0e-8;
const std::size_t BYTES_PER_MIB = 1024u * 1024u;
const std::size_t GRID_BUDGET_B = 256u * BYTES_PER_MIB;
const std::size_t GRID_FACTOR = 4u;

bool is_integral(const double scaled_val)
{
    if (!std::isfinite(scaled_val))
    {
        return false;
    }
    const double diff = std::abs(scaled_val - std::round(scaled_val));
    return diff < INT_TOL;
}

int grid_dim(const ExxFftGrid& grid, const int axis)
{
    if (axis == 0)
    {
        return grid.nx;
    }
    if (axis == 1)
    {
        return grid.ny;
    }
    return grid.nz;
}

double rot_coeff(const ModuleBase::Matrix3& rot, const int src, const int dst)
{
    const double mat[3][3] = {
        {rot.e11, rot.e12, rot.e13},
        {rot.e21, rot.e22, rot.e23},
        {rot.e31, rot.e32, rot.e33}};
    return mat[src][dst];
}

double trans_comp(const ModuleBase::Vector3<double>& trans, const int axis)
{
    if (axis == 0)
    {
        return trans.x;
    }
    if (axis == 1)
    {
        return trans.y;
    }
    return trans.z;
}

void push_fail(
    std::vector<ExxGridFail>& fails,
    const ExxGridRule rule,
    const int iop,
    const int symop,
    const int dst_axis,
    const int src_axis,
    const double coeff,
    const double scaled_val)
{
    ExxGridFail fail;
    fail.rule = rule;
    fail.op_index = iop;
    fail.symop = symop;
    fail.dst_axis = dst_axis;
    fail.src_axis = src_axis;
    fail.coeff = coeff;
    fail.scaled_val = scaled_val;
    fails.push_back(fail);
}

std::vector<int> fft_smooth_dims(const int min_dim, const int max_dim)
{
    std::vector<int> dims;
    if (min_dim <= 0 || max_dim < min_dim)
    {
        return dims;
    }
    for (long long f2 = 1; f2 <= max_dim; f2 *= 2)
    {
        for (long long f3 = f2; f3 <= max_dim; f3 *= 3)
        {
            for (long long f5 = f3; f5 <= max_dim; f5 *= 5)
            {
                if (f5 >= min_dim)
                {
                    dims.push_back(static_cast<int>(f5));
                }
                if (f5 > max_dim / 5)
                {
                    break;
                }
            }
            if (f3 > max_dim / 3)
            {
                break;
            }
        }
        if (f2 > max_dim / 2)
        {
            break;
        }
    }
    std::sort(dims.begin(), dims.end());
    dims.erase(std::unique(dims.begin(), dims.end()), dims.end());
    return dims;
}

struct GridCand
{
    std::size_t ix = 0;
    std::size_t iy = 0;
    std::size_t iz = 0;
    ExxFftGrid grid;
    std::size_t npts = 0;
};

struct GridCandLater
{
    bool operator()(const GridCand& lhs, const GridCand& rhs) const
    {
        if (rhs.npts != lhs.npts)
        {
            return rhs.npts < lhs.npts;
        }
        if (rhs.grid.nx != lhs.grid.nx)
        {
            return rhs.grid.nx < lhs.grid.nx;
        }
        if (rhs.grid.ny != lhs.grid.ny)
        {
            return rhs.grid.ny < lhs.grid.ny;
        }
        return rhs.grid.nz < lhs.grid.nz;
    }
};

using CandQueue = std::priority_queue<GridCand, std::vector<GridCand>, GridCandLater>;
using GridTriple = std::tuple<std::size_t, std::size_t, std::size_t>;

void push_cand(
    const std::vector<int>& xs,
    const std::vector<int>& ys,
    const std::vector<int>& zs,
    const std::size_t xi,
    const std::size_t yi,
    const std::size_t zi,
    std::set<GridTriple>& visited,
    CandQueue& cands)
{
    if (xi >= xs.size() || yi >= ys.size() || zi >= zs.size())
    {
        return;
    }
    const GridTriple grid_idx(xi, yi, zi);
    if (!visited.insert(grid_idx).second)
    {
        return;
    }
    GridCand cand;
    cand.ix = xi;
    cand.iy = yi;
    cand.iz = zi;
    cand.grid = ExxFftGrid(xs[xi], ys[yi], zs[zi]);
    if (exx_grid_npts(cand.grid, cand.npts))
    {
        cands.push(cand);
    }
}

const char* axis_label(const int axis)
{
    const char* names[3] = {"x", "y", "z"};
    const bool valid = axis >= 0 && axis < 3;
    return valid ? names[axis] : "?";
}

const char* stop_msg(const ExxGridStop reason)
{
    if (reason == ExxGridStop::invalid_init)
    {
        return "the initial FFT dimensions are invalid or overflow the grid size";
    }
    if (reason == ExxGridStop::memory_limit)
    {
        return "the next enlarged FFT grid exceeds the defensive memory search limit";
    }
    if (reason == ExxGridStop::trial_limit)
    {
        return "the candidate-trial limit was reached";
    }
    if (reason == ExxGridStop::exhausted)
    {
        return "no further FFT-friendly candidate exists within the search limits";
    }
    return "the search ended without a compatible grid";
}
} // namespace

int exx_auto_batch(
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
    const std::size_t target_b = is_gpu ? EXX_GPU_BATCH_B : EXX_CPU_BATCH_B;
    const std::size_t npts = static_cast<std::size_t>(grid_size);
    if (npts > std::numeric_limits<std::size_t>::max() / complex_bytes)
    {
        return 1;
    }
    const std::size_t band_bytes = npts * complex_bytes;
    const std::size_t max_bands = target_b / band_bytes;
    if (max_bands >= static_cast<std::size_t>(nbands))
    {
        return nbands;
    }
    if (max_bands <= 1u)
    {
        return 1;
    }
    // Round down to a power of two so same-k triangular splits reuse FFT plan widths.
    int chunk = 1;
    while (static_cast<std::size_t>(chunk) <= max_bands / 2u)
    {
        chunk *= 2;
    }
    return chunk;
}

bool exx_grid_npts(const ExxFftGrid& grid, std::size_t& npts)
{
    npts = 0;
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
    npts = nxy * nz;
    return true;
}

bool is_fft_smooth(int dim)
{
    if (dim <= 0)
    {
        return false;
    }
    const int primes[3] = {2, 3, 5};
    for (int i = 0; i < 3; ++i)
    {
        while (dim % primes[i] == 0)
        {
            dim /= primes[i];
        }
    }
    return dim == 1;
}

ExxGridCompat check_exx_grid(
    const ExxFftGrid& grid,
    const std::vector<ExxSymmGridOp>& ops)
{
    ExxGridCompat compat;
    std::size_t npts = 0;
    const int no_idx = -1;
    const double zero = 0.0;
    if (!exx_grid_npts(grid, npts))
    {
        push_fail(compat.failures, ExxGridRule::invalid_dims, no_idx, no_idx, no_idx, no_idx, zero, zero);
        return compat;
    }
    for (std::size_t iop = 0; iop < ops.size(); ++iop)
    {
        const ExxSymmGridOp& op = ops[iop];
        const int op_i = static_cast<int>(iop);
        for (int dst = 0; dst < 3; ++dst)
        {
            const int n_dst = grid_dim(grid, dst);
            for (int src = 0; src < 3; ++src)
            {
                const double coeff = rot_coeff(op.rotation, src, dst);
                if (std::abs(coeff) < INT_TOL)
                {
                    continue;
                }
                const int n_src = grid_dim(grid, src);
                const double ratio = coeff * n_dst / n_src;
                if (!is_integral(ratio))
                {
                    push_fail(compat.failures, ExxGridRule::rot_ratio, op_i, op.symop, dst, src, coeff, ratio);
                }
            }
            const double t_comp = trans_comp(op.translation, dst);
            const double t_grid = t_comp * n_dst;
            if (!is_integral(t_grid))
            {
                push_fail(compat.failures, ExxGridRule::translation, op_i, op.symop, dst, no_idx, t_comp, t_grid);
            }
        }
    }
    compat.compatible = compat.failures.empty();
    return compat;
}

ExxGridChoice choose_exx_grid(const ExxGridQuery& query)
{
    ExxGridChoice choice;
    choice.grid = query.init_grid;
    choice.max_npts = query.max_npts;
    choice.init_compat = check_exx_grid(query.init_grid, query.ops);
    choice.last_grid = query.init_grid;
    choice.last_compat = choice.init_compat;
    const std::size_t trial_cap = std::min(query.max_trials, EXX_GRID_TRIALS);

    std::size_t init_npts = 0;
    if (!exx_grid_npts(query.init_grid, init_npts))
    {
        choice.need_full_k = true;
        choice.stop_reason = ExxGridStop::invalid_init;
        return choice;
    }
    if (choice.init_compat.compatible)
    {
        choice.found = true;
        choice.grid_npts = init_npts;
        return choice;
    }
    if (query.max_npts < init_npts || trial_cap == 0)
    {
        choice.need_full_k = true;
        choice.stop_reason = (query.max_npts < init_npts) ? ExxGridStop::memory_limit : ExxGridStop::trial_limit;
        return choice;
    }

    const std::size_t int_max = static_cast<std::size_t>(std::numeric_limits<int>::max());
    const std::size_t nx0 = static_cast<std::size_t>(query.init_grid.nx);
    const std::size_t ny0 = static_cast<std::size_t>(query.init_grid.ny);
    const std::size_t nz0 = static_cast<std::size_t>(query.init_grid.nz);
    const std::size_t max_x = query.max_npts / ny0 / nz0;
    const std::size_t max_y = query.max_npts / nx0 / nz0;
    const std::size_t max_z = query.max_npts / nx0 / ny0;
    const bool mem_capped = max_x < int_max || max_y < int_max || max_z < int_max;
    const int lim_x = static_cast<int>(std::min(max_x, int_max));
    const int lim_y = static_cast<int>(std::min(max_y, int_max));
    const int lim_z = static_cast<int>(std::min(max_z, int_max));
    const std::vector<int> xs = fft_smooth_dims(query.init_grid.nx, lim_x);
    const std::vector<int> ys = fft_smooth_dims(query.init_grid.ny, lim_y);
    const std::vector<int> zs = fft_smooth_dims(query.init_grid.nz, lim_z);
    if (xs.empty() || ys.empty() || zs.empty())
    {
        choice.need_full_k = true;
        choice.stop_reason = ExxGridStop::memory_limit;
        return choice;
    }

    CandQueue cands;
    std::set<GridTriple> visited;
    const std::size_t zero_idx = 0u;
    push_cand(xs, ys, zs, zero_idx, zero_idx, zero_idx, visited, cands);
    while (!cands.empty())
    {
        const GridCand cand = cands.top();
        cands.pop();
        if (cand.npts > query.max_npts)
        {
            choice.need_full_k = true;
            choice.stop_reason = ExxGridStop::memory_limit;
            return choice;
        }
        if (choice.n_tested >= trial_cap)
        {
            choice.need_full_k = true;
            choice.stop_reason = ExxGridStop::trial_limit;
            return choice;
        }
        ++choice.n_tested;
        const ExxGridCompat compat = check_exx_grid(cand.grid, query.ops);
        choice.last_grid = cand.grid;
        choice.last_compat = compat;
        if (compat.compatible)
        {
            choice.found = true;
            choice.adjusted = (cand.grid != query.init_grid);
            choice.grid = cand.grid;
            choice.grid_npts = cand.npts;
            return choice;
        }
        const std::size_t next_x = cand.ix + 1u;
        const std::size_t next_y = cand.iy + 1u;
        const std::size_t next_z = cand.iz + 1u;
        push_cand(xs, ys, zs, next_x, cand.iy, cand.iz, visited, cands);
        push_cand(xs, ys, zs, cand.ix, next_y, cand.iz, visited, cands);
        push_cand(xs, ys, zs, cand.ix, cand.iy, next_z, visited, cands);
    }
    choice.need_full_k = true;
    choice.stop_reason = mem_capped ? ExxGridStop::memory_limit : ExxGridStop::exhausted;
    return choice;
}

std::size_t exx_grid_cap(const ExxFftGrid& init_grid, const std::size_t complex_bytes)
{
    std::size_t init_npts = 0;
    if (!exx_grid_npts(init_grid, init_npts))
    {
        return 0;
    }
    const std::size_t max_int = static_cast<std::size_t>(std::numeric_limits<int>::max());
    const std::size_t fac_cap = (init_npts <= max_int / GRID_FACTOR) ? (init_npts * GRID_FACTOR) : max_int;
    if (complex_bytes == 0)
    {
        return fac_cap;
    }
    const std::size_t raw_budget = GRID_BUDGET_B / complex_bytes;
    const std::size_t mem_cap = std::min(raw_budget, max_int);
    const std::size_t capped = std::min(fac_cap, mem_cap);
    return std::max(init_npts, capped);
}

std::string exx_compat_msg(
    const ExxFftGrid& grid,
    const std::vector<ExxSymmGridOp>& ops,
    const ExxGridCompat& compat)
{
    std::ostringstream oss;
    oss << "EXX FFT grid (" << grid.nx << ", " << grid.ny << ", " << grid.nz
        << ") is incompatible with " << ops.size() << " symmetry operation(s)";
    if (!compat.failures.empty())
    {
        const ExxGridFail& first = compat.failures.front();
        oss << ": first failure symop=" << first.symop;
        if (first.rule == ExxGridRule::rot_ratio)
        {
            oss << " rotation ratio R[" << axis_label(first.src_axis) << "," << axis_label(first.dst_axis)
                << "]*N_" << axis_label(first.dst_axis) << "/N_" << axis_label(first.src_axis)
                << "=" << first.scaled_val;
        }
        else if (first.rule == ExxGridRule::translation)
        {
            oss << " fractional translation tau_" << axis_label(first.dst_axis)
                << "*N_" << axis_label(first.dst_axis) << "=" << first.scaled_val;
        }
        else
        {
            oss << " invalid grid dimensions";
        }
    }
    return oss.str();
}

std::string exx_grid_msg(const ExxGridQuery& query, const ExxGridChoice& choice)
{
    std::ostringstream oss;
    oss << exx_compat_msg(query.init_grid, query.ops, choice.init_compat)
        << "; set symmetry=-1 (full-k) because " << stop_msg(choice.stop_reason)
        << " (tested " << choice.n_tested << " candidate(s), max_npts=" << choice.max_npts << ")";
    return oss.str();
}

} // namespace hamilt
