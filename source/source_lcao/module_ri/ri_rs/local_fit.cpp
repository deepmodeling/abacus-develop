#include "local_fit.h"
#include "linear_coefficients.h"
#include "distributed_matrix.h"
#include "distribution.h"
#include "kernels.h"
#include "gpu.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

namespace rirs
{
namespace linear
{
namespace
{
size_t append_block(size_t& count, int rows, int cols)
{
    const size_t offset = count;
    const size_t area = size_t(rows) * cols;
    if (area > std::numeric_limits<size_t>::max() - offset)
        throw std::overflow_error("RI-RS local matrix pool overflow");
    count += area;
    return offset;
}

// Keep 1536 MiB free for cuSOLVER workspaces and temporary AO and adjoint tiles.
// Compare element counts so neither byte conversion nor pool addition can wrap.
size_t available_elements()
{
    size_t free_bytes = 0;
    size_t total_bytes = 0;
    if (cudaMemGetInfo(&free_bytes, &total_bytes) != cudaSuccess)
        throw std::runtime_error("RI-RS local fit cannot query available device memory");
    constexpr size_t reserve_bytes = size_t(1536) << 20;
    return free_bytes > reserve_bytes ? (free_bytes - reserve_bytes) / sizeof(double) : 0;
}

double dot(const Row& a, const Row& b, MPI_Comm comm)
{
    double sum = 0.0;
    #pragma omp parallel for reduction(+:sum)
    for (size_t i = 0; i < a.size(); ++i) sum += a[i] * b[i];
    sum_matrix(&sum, 1, comm);
    return sum;
}
} // namespace

void BlockPool::index(const LinearLayout& layout, bool auxiliary)
{
    count = 0;
    device.clear();
    offsets.clear();
    for (int block : layout.local_blocks)
    {
        const BlockInfo& g = layout.blocks[block];
        const int rows = auxiliary ? g.ncols : g.nrows;
        offsets.emplace_back();
        for (int neighbor : layout.q_nbrs[block])
        {
            const BlockInfo& h = layout.blocks[neighbor];
            const int cols = auxiliary ? h.ncols : h.nrows;
            const size_t offset = append_block(count, rows, cols);
            offsets.back().push_back(offset);
        }
    }
}

const double* BlockPool::read(size_t row, size_t neighbor, const SparseBlocks& host, Buffer& scratch) const
{
    if (device.data) return device.data + offsets[row][neighbor];
    scratch.load(host[row][neighbor]);
    return scratch.data;
}

void BlockPCGSolver::factor_v_diagonals(const LinearLayout& layout) try
{
    ModuleBase::timer::Scope timer("BlockPCGSolver", "factor_v_diagonals");
    v_pool.index(layout, true);
    gram_pool.index(layout, false);
    lv_count = 0;
    lq_count = 0;
    const size_t nlocal = layout.local_blocks.size();
    lv_host.resize(nlocal);
    lv_offsets.resize(nlocal);
    lq_offsets.resize(nlocal);
    LocalSolver solver;
    Buffer work;
    for (size_t i = 0; i < nlocal; ++i)
    {
        const int block = layout.local_blocks[i];
        const BlockInfo& info = layout.blocks[block];
        const int p = info.ncols;
        lv_offsets[i] = append_block(lv_count, p, p);
        lq_offsets[i] = append_block(lq_count, info.nrows, info.nrows);
        const std::vector<int>& neighbors = layout.q_nbrs[block];
        const size_t k = std::lower_bound(neighbors.begin(), neighbors.end(), block) - neighbors.begin();
        work.load(v_blocks[i][k]);
        solver.factor(CUBLAS_FILL_MODE_LOWER, p, work.data, "RI-RS local V diagonal Cholesky");
        lv_host[i].resize(v_blocks[i][k].size());
        distributed::download(lv_host[i].data(), work.data, lv_host[i].size());
    }
    work.clear();
    const size_t budget = available_elements();
    if (!v_pool.count || v_pool.count > budget / 3) return;
    v_pool.upload(v_blocks);
    SparseBlocks().swap(v_blocks);
}
catch (const std::exception& error)
{
    if (layout.ranks > 1) distributed::check(EXIT_FAILURE, error.what());
    throw;
}

void FitStatus::require_convergence(double tolerance) const
{
    if (reason == converged) return;
    const char* cause = "nonfinite scalar or norm";
    if (reason == iteration_limit) cause = "iteration limit";
    if (reason == nonpositive_curvature) cause = "nonpositive curvature";
    if (reason == invalid_preconditioner) cause = "nonpositive preconditioned residual";
    std::ostringstream diagnostic;
    diagnostic << "RI-RS local PCG " << cause << ", iterations=" << iterations
               << ", relative residual=" << relative_residual << ", tolerance=" << tolerance;
    if (reason == nonpositive_curvature)
    {
        diagnostic << ", p^T A p <= 0";
        throw NonpositiveCurvature(diagnostic.str());
    }
    throw std::runtime_error(diagnostic.str());
}

namespace
{
// Krylov vectors are distributed on the host. The block action and diagonal solves run on the GPU.
struct FitOperator
{
    BlockPCGSolver& factors;
    const LinearLayout& layout;
    const LinearConfig& cfg;
    cublasHandle_t blas;
    LocalSolver solver;
    SparseBlocks gram;
    Buffer q;
    Buffer lq;
    Buffer lv;
    Buffer search;
    Buffer product;
    Buffer tmp;
    Buffer g_tile;
    Buffer q_tile;
    Buffer v_tile;

    FitOperator(BlockPCGSolver& factors, const LinearLayout& layout, const LinearConfig& cfg,
                cublasHandle_t blas) : factors(factors), layout(layout), cfg(cfg), blas(blas) {}

    // Only the diagonal of the squared Gram matrix receives the ridge correction.
    void build(const Geometry& geometry, const SparseX& sx, const DensityBlocks& density)
    {
        BlockPool& pool = factors.gram_pool;
        lq.reserve(factors.lq_count);
        lv.reserve(factors.lv_count);
        if (!layout.local_blocks.empty()) search.reserve(layout.c_total);
        const size_t budget = available_elements();
        if (pool.count <= budget) pool.device.reserve(pool.count);
        else gram.resize(layout.local_blocks.size());
        if (pool.count <= budget / 2)
        {
            q.reserve(pool.count);
            BlockPool& v = factors.v_pool;
            if (!v.device.data && v.count <= budget - 2 * pool.count) v.upload(factors.v_blocks);
        }

        const double one = 1.0;
        const double zero = 0.0;
        Buffer d;
        Buffer x;
        Buffer xd;
        Row host;
        for (size_t i = 0; i < layout.local_blocks.size(); ++i)
        {
            double* lv_ptr = lv.data + factors.lv_offsets[i];
            distributed::upload(lv_ptr, factors.lv_host[i].data(), factors.lv_host[i].size());
            const int block = layout.local_blocks[i];
            const BlockInfo& g = layout.blocks[block];
            const std::vector<int>& neighbors = layout.q_nbrs[block];
            const LocalAOs left = ao_union(geometry, sx, layout, {block});
            const LocalAOs right = ao_union(geometry, sx, layout, neighbors);
            pack_block_x(sx, g, left, host);
            x.load(host);
            const int m = left.width();
            const int n = right.width();
            const size_t elements = size_t(g.nrows) * n;
            xd.reserve(elements);
            ao_panels(right.offsets, [&](size_t first, size_t last, int width) {
                density.pack(left.atoms, left.offsets, right.atoms, right.offsets, first, last, host);
                d.load(host);
                double* dst = xd.data + size_t(g.nrows) * right.offsets[first];
                if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, g.nrows, width, m, &one,
                                x.data, g.nrows, d.data, m, &zero, dst, g.nrows) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS local XD GEMM");
            });

            if (!pool.device.data) gram[i].resize(neighbors.size());
            for (size_t k = 0; k < neighbors.size(); ++k)
            {
                const BlockInfo& h = layout.blocks[neighbors[k]];
                const size_t count = size_t(g.nrows) * h.nrows;
                const size_t offset = pool.offsets[i][k];
                if (!pool.device.data) g_tile.reserve(count);
                if (!q.data) q_tile.reserve(count);
                double* gp = pool.device.data ? pool.device.data + offset : g_tile.data;
                double* qp = q.data ? q.data + offset : q_tile.data;
                pack_block_x(sx, h, right, host);
                x.load(host);
                if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_T, g.nrows, h.nrows, n, &one,
                                xd.data, g.nrows, x.data, h.nrows, &zero, gp, g.nrows) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS local Gram GEMM");
                const bool diagonal = neighbors[k] == block;
                if (q.data || diagonal) linear_square_gram(g.nrows, h.nrows, diagonal, cfg.ridge, gp, qp);
                if (!pool.device.data)
                {
                    gram[i][k].resize(count);
                    distributed::download(gram[i][k].data(), gp, count);
                }
                if (diagonal)
                {
                    double* factor = lq.data + factors.lq_offsets[i];
                    const size_t bytes = checked_product(count, sizeof(double));
                    if (cudaMemcpy(factor, qp, bytes, cudaMemcpyDeviceToDevice) != cudaSuccess)
                        throw std::runtime_error("RI-RS local Q diagonal copy");
                    solver.factor(CUBLAS_FILL_MODE_LOWER, g.nrows, factor, "RI-RS local Q diagonal Cholesky");
                }
            }
        }
    }

    ~FitOperator()
    {
        factors.gram_pool.device.clear();
        if (!factors.v_blocks.empty()) factors.v_pool.device.clear();
    }

    void action(Row& owned, Row& output, MPI_Comm comm)
    {
        CoefficientPanels::gather(layout, comm, owned, [&](size_t first, size_t length, const double* panel) {
            if (!layout.local_blocks.empty())
            {
                double* dst = search.data + first;
                distributed::upload(dst, panel, length);
            }
        });
        const double one = 1.0;
        const double zero = 0.0;
        size_t pos = 0;
        for (size_t i = 0; i < layout.local_blocks.size(); ++i)
        {
            const int block = layout.local_blocks[i];
            const int ng = layout.blocks[block].nrows;
            const int pg = layout.blocks[block].ncols;
            const size_t area = size_t(ng) * pg;
            product.reserve(area);
            const std::vector<int>& neighbors = layout.q_nbrs[block];
            for (size_t k = 0; k < neighbors.size(); ++k)
            {
                const int h = neighbors[k];
                const int nh = layout.blocks[h].nrows;
                const int ph = layout.blocks[h].ncols;
                const double* p = search.data + layout.c_offsets[h];
                const double* v = factors.v_pool.read(i, k, factors.v_blocks, v_tile);
                const double* squared = nullptr;
                if (q.data) squared = q.data + factors.gram_pool.offsets[i][k];
                else
                {
                    const bool diagonal = h == block;
                    const double* gp = factors.gram_pool.read(i, k, gram, g_tile);
                    linear_square_gram(ng, nh, diagonal, cfg.ridge, gp, q_tile.data);
                    squared = q_tile.data;
                }
                const size_t count = size_t(nh) * pg;
                tmp.reserve(count);
                const double beta = k ? one : zero;
                if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_T, nh, pg, ph, &one,
                                p, nh, v, pg, &zero, tmp.data, nh) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS local PV GEMM");
                if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, ng, pg, nh, &one,
                                squared, ng, tmp.data, nh, &beta, product.data, ng) != CUBLAS_STATUS_SUCCESS)
                    throw std::runtime_error("RI-RS local QPV GEMM");
            }
            double* dst = output.data() + pos;
            distributed::download(dst, product.data, area);
            pos += area;
        }
    }

    // Solve Q_gg Z_g V_gg = R_g using the two lower triangular Cholesky factors.
    void precondition(const Row& r, Row& z)
    {
        const double one = 1.0;
        size_t pos = 0;
        for (size_t i = 0; i < layout.local_blocks.size(); ++i)
        {
            const BlockInfo& g = layout.blocks[layout.local_blocks[i]];
            const int n = g.nrows;
            const int p = g.ncols;
            const size_t area = size_t(n) * p;
            product.reserve(area);
            const double* src = r.data() + pos;
            distributed::upload(product.data, src, area);
            double* left = lq.data + factors.lq_offsets[i];
            double* right = lv.data + factors.lv_offsets[i];
            solver.solve(CUBLAS_FILL_MODE_LOWER, n, p, left, product.data);
            // Keep the same Cholesky solve order on both axes. A right-side
            // TRSM changes PCG directions for nearly singular overlap blocks.
            const double zero = 0.0;
            tmp.reserve(area);
            if (cublasDgeam(blas, CUBLAS_OP_T, CUBLAS_OP_N, p, n, &one, product.data, n,
                            &zero, tmp.data, p, tmp.data, p) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS local right-hand side transpose");
            solver.solve(CUBLAS_FILL_MODE_LOWER, p, n, right, tmp.data);
            if (cublasDgeam(blas, CUBLAS_OP_T, CUBLAS_OP_N, n, p, &one, tmp.data, p,
                            &zero, product.data, n, product.data, n) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS local solution transpose");
            double* dst = z.data() + pos;
            distributed::download(dst, product.data, area);
            pos += area;
        }
    }

    FitStatus solve(const Row& y, const NodeValues& previous, bool warm, double tolerance, MPI_Comm comm, Row& c)
    {
        for (int block : layout.local_blocks)
        {
            const size_t begin = layout.c_offsets[block];
            const size_t end = layout.c_offsets[block + 1];
            if (warm) c.insert(c.end(), previous.data() + begin, previous.data() + end);
        }
        const size_t count = y.size();
        if (!warm) c.resize(count);
        FitStatus fit;
        const double norm = std::sqrt(dot(y, y, comm));
        if (!(norm > 0.0) || !std::isfinite(norm)) return fit;

        Row r(count);
        Row z(count);
        Row p(count);
        Row ap(count);
        double rz = 0.0;
        CoupledPreconditioner coupled;
        bool verify = true;
        while (true)
        {
            if (verify)
            {
                // Recompute the true residual from the assembled candidate before acceptance.
                if (warm || fit.iterations) action(c, ap, comm);
                for (size_t i = 0; i < count; ++i) r[i] = y[i] - ap[i];
                fit.relative_residual = std::sqrt(dot(r, r, comm)) / norm;
                if (!std::isfinite(fit.relative_residual)) return fit;
                if (fit.relative_residual <= tolerance)
                {
                    const double yc = dot(y, c, comm);
                    const double cac = dot(c, ap, comm);
                    fit.energy = 2.0 * yc - cac;
                    if (std::isfinite(fit.energy)) fit.reason = FitStatus::converged;
                    return fit;
                }
                if (fit.iterations >= cfg.max_iter)
                {
                    fit.reason = FitStatus::iteration_limit;
                    return fit;
                }
            }

            precondition(r, z);
            if (fit.iterations >= coupled.sweep) coupled.refine(*this, r, z, ap, comm);
            const double next = dot(r, z, comm);
            if (!std::isfinite(next)) return fit;
            if (next <= 0.0)
            {
                fit.reason = FitStatus::invalid_preconditioner;
                return fit;
            }
            // Restart after residual replacement to restore conjugacy.
            const double beta = verify ? 0.0 : next / rz;
            if (!std::isfinite(beta)) return fit;
            rz = next;
            #pragma omp parallel for
            for (size_t i = 0; i < count; ++i) p[i] = z[i] + beta * p[i];
            action(p, ap, comm);
            const double curvature = dot(p, ap, comm);
            if (!std::isfinite(curvature)) return fit;
            if (curvature <= 0.0)
            {
                fit.reason = FitStatus::nonpositive_curvature;
                return fit;
            }
            const double alpha = rz / curvature;
            if (!std::isfinite(alpha)) return fit;
            if (fit.iterations < coupled.sweep) coupled.observe(alpha, beta);
            #pragma omp parallel for
            for (size_t i = 0; i < count; ++i)
            {
                c[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            ++fit.iterations;
            fit.relative_residual = std::sqrt(dot(r, r, comm)) / norm;
            if (!std::isfinite(fit.relative_residual)) return fit;
            verify = fit.relative_residual <= tolerance || fit.iterations >= cfg.max_iter
                     || fit.iterations == coupled.sweep;
        }
    }
};
} // namespace

double BlockPCGSolver::solve_and_differentiate(const Geometry& g, const LocalBasis& basis, const Points& points,
                                               double cutoff, const LinearLayout& layout, const LinearConfig& cfg,
                                               const SparseX& sx, const DensityBlocks& d, const Row& y,
                                               NodeValues& c, bool warm_start, double tolerance,
                                               MPI_Comm comm, FockBlocks* h, SparseBlocks* metric, Row* forces)
{
    // Decide on one path for all owners, including ranks without any blocks.
    const size_t owned = CoefficientPanels::owned_count(layout);
    const bool invalid = y.size() != owned || !(tolerance > 0.0) || !std::isfinite(tolerance);
    const bool nonzero = std::any_of(y.begin(), y.end(), [](double v) { return v != 0.0; });
    const bool cold = !warm_start || c.size() != layout.c_total;
    double flags[] = {double(invalid), double(nonzero), double(cold)};
    sum_matrix(flags, 3, comm);
    if (flags[0]) throw std::invalid_argument("RI-RS local PCG right-hand side or tolerance");

    // An exactly zero RHS needs no factorization, even for a singular D.
    if (!flags[1])
    {
        if (metric)
        {
            metric->resize(layout.local_blocks.size());
            for (size_t i = 0; i < layout.local_blocks.size(); ++i)
            {
                const int block = layout.local_blocks[i];
                (*metric)[i].clear();
                for (int neighbor : layout.q_nbrs[block])
                {
                    const size_t count = size_t(layout.blocks[block].ncols) * layout.blocks[neighbor].ncols;
                    (*metric)[i].emplace_back(count, 0.0);
                }
            }
        }
        Row zeros(owned);
        CoefficientPanels::publish(layout, comm, zeros, c);
        return 0.0;
    }

    Row local;
    NodeValues candidate;
    FitStatus fit;
    try
    {
        BlasHandle work;
        FitOperator op(*this, layout, cfg, work.handle);
        op.build(g, sx, d);
        const bool warm = !flags[2];
        fit = op.solve(y, c, warm, tolerance, comm, local);
        if (fit.reason == FitStatus::converged) CoefficientPanels::publish(layout, comm, local, candidate);
        if (fit.reason == FitStatus::converged && (h || metric || forces))
        {
            op.q.clear();
            op.lq.clear();
            op.lv.clear();
            op.search.clear();
            op.product.clear();
            op.tmp.clear();
            op.g_tile.clear();
            op.q_tile.clear();
            op.v_tile.clear();
            compute_sparse_adjoints(work.handle, g, basis, points, cutoff, layout, cfg, sx, d, candidate,
                                    *this, op.gram, h, metric, forces);
        }
    }
    catch (const std::exception& error)
    {
        // A rank-local device failure can strand peers inside the next collective.
        if (layout.ranks > 1) distributed::check(EXIT_FAILURE, error.what());
        throw;
    }
    fit.require_convergence(tolerance);
    c = std::move(candidate);
    return fit.energy;
}
} // namespace linear
} // namespace rirs
