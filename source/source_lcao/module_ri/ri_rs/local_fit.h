#ifndef ABACUS_RIRS_LOCAL_FIT_H
#define ABACUS_RIRS_LOCAL_FIT_H

#include "gpu.h"
#include "local_metric.h"
#include <memory>
#include "local_domains.h"
#include "linear_grid.h"
#include "linear_mixing.h"
#include "distribution.h"
#include "distributed_matrix.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>
#include "quadrature.h"
#include <stdexcept>

namespace rirs
{
namespace linear
{
// Local rows of a block matrix, indexed by the neighbor order of LinearLayout.
// A matrix outside the device budget is uploaded one block at a time.
struct BlockPool
{
    std::vector<std::vector<size_t>> offsets;
    size_t count = 0;
    Buffer device;

    void index(const LinearLayout& layout, bool auxiliary);
    void upload(const SparseBlocks& blocks)
    {
        device.reserve(count);
        for (size_t i = 0; i < blocks.size(); ++i)
            for (size_t k = 0; k < blocks[i].size(); ++k)
            {
                double* dst = device.data + offsets[i][k];
                const Row& values = blocks[i][k];
                distributed::upload(dst, values.data(), values.size());
            }
    }
    const double* read(size_t row, size_t neighbor, const SparseBlocks& host, Buffer& scratch) const;
};

/// Only loss of positive curvature permits a cold retry of the energy fit.
struct NonpositiveCurvature : std::runtime_error
{
    using std::runtime_error::runtime_error;
};

struct FitStatus
{
    enum Reason
    {
        converged,
        iteration_limit,
        nonpositive_curvature,
        invalid_preconditioner,
        nonfinite
    };
    Reason reason = nonfinite;
    int iterations = 0;
    double relative_residual = std::numeric_limits<double>::infinity();
    double energy = std::numeric_limits<double>::quiet_NaN();

    void require_convergence(double tolerance) const;
};

// Use a short block-Jacobi PCG sweep to estimate the spectral scale of
// M^-1/2 A M^-1/2. Freeze a Chebyshev polynomial after the restart, so
// subsequent PCG directions see a single symmetric preconditioner.
class CoupledPreconditioner
{
    double previous_inverse = 0.;
    double previous_radius = 0.;
    double upper = 0.;
    Row direction;
    Row correction;

  public:
    static constexpr int sweep = 32;
    static constexpr int degree = 17;

    void observe(double alpha, double beta)
    {
        // Row sums of the Lanczos tridiagonal from the PCG recurrence.
        const double coupling = std::sqrt(beta) * previous_inverse;
        const double inverse = 1. / alpha;
        const double diagonal = inverse + beta * previous_inverse;
        const double bound = previous_radius + coupling;
        previous_radius = diagonal + coupling;
        upper = std::max({upper, bound, previous_radius});
        previous_inverse = inverse;
    }

    template<class Operator>
    void refine(Operator& op, const Row& r, Row& z, Row& residual, MPI_Comm comm)
    {
        // The residual polynomial is T_d((center-x)/half)/T_d(center/half).
        // Odd degree keeps the inverse polynomial positive even above the
        // estimated interval. The inner recurrence needs no dot products.
        const double high = 1.2 * upper;
        const double low = high / (degree * degree);
        const double center = .5 * (high + low);
        const double half = .5 * (high - low);
        double rho = half / center;
        for (double& value : z) value /= center;
        direction = z;
        correction.resize(z.size());
        for (int k = 1; k < degree; ++k)
        {
            op.action(z, residual, comm);
            for (size_t i = 0; i < r.size(); ++i) residual[i] = r[i] - residual[i];
            op.precondition(residual, correction);
            const double next = 1. / (2. * center / half - rho);
            const double weight = 2. * next / half;
            const double momentum = next * rho;
            for (size_t i = 0; i < z.size(); ++i)
            {
                direction[i] = weight * correction[i] + momentum * direction[i];
                z[i] += direction[i];
            }
            rho = next;
        }
    }
};

struct BlockPCGSolver
{
    SparseBlocks v_blocks;
    std::vector<Row> lv_host;
    BlockPool v_pool;
    BlockPool gram_pool;
    std::vector<size_t> lq_offsets;
    std::vector<size_t> lv_offsets;
    size_t lq_count = 0;
    size_t lv_count = 0;

    // Geometry fixes V, its Cholesky factors and all sparse pool offsets.
    void factor_v_diagonals(const LinearLayout& layout);

    // Only a converged fit may replace the previous spin coefficients or feed an adjoint.
    double solve_and_differentiate(const Geometry& g, const LocalBasis& basis, const Points& points,
                                   double cutoff, const LinearLayout& layout, const LinearConfig& cfg,
                                   const SparseX& sx, const DensityBlocks& d, const Row& y,
                                   NodeValues& c, bool warm_start, double tolerance,
                                   MPI_Comm comm, FockBlocks* h, SparseBlocks* metric, Row* forces);
};

// The Gram and quadrature adjoints use the same AO image and sample records.
struct PointResponse
{
    std::vector<size_t> offsets;
    std::vector<int> counts;
    Buffer tables;
    Buffer gradient;
    Buffer xyz;
    Buffer images;
    DeviceBuffer<int> ao_map;
    int strain_offset = 0;

    void prepare(const Geometry& g, const LocalBasis& basis, const GridPlan& plan, size_t force_count);
    void accumulate(const Geometry& g, const LocalBasis& basis, const Points& samples, int alpha,
                    const Points& centers, const ImageCells& cells, double cutoff,
                    const BlockInfo& active, const SamplePanel& panel, const LocalAOs& orbitals,
                    const double* bars);
    void add_to(Row& forces) const;
};

void compute_sparse_adjoints(cublasHandle_t blas, const Geometry& g, const LocalBasis& basis,
                             const Points& sample_points, double ao_cutoff,
                             const LinearLayout& layout, const LinearConfig& cfg,
                             const SparseX& sx, const DensityBlocks& d, const NodeValues& c_global,
                             const BlockPCGSolver& factors, const SparseBlocks& gram,
                             FockBlocks* h_out, SparseBlocks* m_blocks, Row* forces);

// Pack the active samples once per panel, preserving the leading dimension of XD or back.
inline void contract_samples(cublasHandle_t handle, const SparseX& sx, const BlockInfo& active,
                      const LocalAOs& orbitals, int ao_count, const double* input, Buffer& scratch,
                      double* output, bool transpose)
{
    const double scale = transpose ? 2.0 : 1.0;
    const int width = orbitals.width();
    const cublasOperation_t op = transpose ? CUBLAS_OP_T : CUBLAS_OP_N;
    Row packed;
    SamplePanel panel;
    while (panel.next(sx, active))
    {
        panel.pack(sx, active, orbitals, packed);
        scratch.load(packed);
        // XD writes disjoint row panels. The adjoint sums 2 X^T back into one AO tile.
        const int rows = transpose ? width : panel.rows;
        const int inner = transpose ? panel.rows : width;
        const int ld_input = transpose ? active.nrows : width;
        const int ld_output = transpose ? width : active.nrows;
        const double* src = transpose ? input + panel.first : input;
        double* dst = transpose ? output : output + panel.first;
        const double beta = transpose && panel.begin ? 1.0 : 0.0;
        if (cublasDgemm(handle, op, CUBLAS_OP_N, rows, ao_count, inner, &scale,
                        scratch.data, panel.rows, src, ld_input, &beta, dst, ld_output) != CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("RI-RS local sample contraction");
    }
}

void linear_quadrature_pass(const Geometry& g, const ImageCells& aux_cells,
                            const LocalBasis& basis, const LocalBasis& aux_screened, const Points& sample_points,
                            double ao_cutoff, const LinearLayout& layout, const SparseX& sx,
                            const DensityBlocks& d, const NodeValues* c_packed, Row* y_packed, FockBlocks* h_out,
                            Row* forces, const std::vector<GridSupport>& quad_cache, MPI_Comm comm);

// The packed length alone cannot identify a spin's previous fit. Ownership
// is rank-local, so the solver combines the reuse decision across ranks.
class SpinCoefficients
{
    NodeValues coefficients;
    std::vector<int> membership;
    std::vector<int> owned;
    std::vector<size_t> offsets;
    std::vector<int> rows;
    int rank = -1;
    int ranks = 0;

    bool matches(const LinearLayout& layout) const
    {
        if (rank != layout.rank || ranks != layout.ranks || coefficients.size() != layout.c_total
            || membership != layout.atom_block || owned != layout.local_blocks
            || offsets != layout.c_offsets || rows.size() != layout.blocks.size()) return false;
        for (size_t b = 0; b < rows.size(); ++b)
            if (rows[b] != layout.blocks[b].nrows) return false;
        return true;
    }

  public:
    const NodeValues& values() const { return coefficients; }

    template<class Solve>
    double update(const LinearLayout& layout, Solve solve)
    {
        const bool warm = matches(layout);
        // Leave no reusable guess if the solve throws. A local mismatch must
        // not release a shared MPI window before the collective cold start.
        NodeValues candidate;
        std::swap(candidate, coefficients);
        const double energy = solve(candidate, warm);
        if (!warm)
        {
            rank = layout.rank;
            ranks = layout.ranks;
            membership = layout.atom_block;
            owned = layout.local_blocks;
            offsets = layout.c_offsets;
            rows.clear();
            for (const BlockInfo& block : layout.blocks) rows.push_back(block.nrows);
        }
        coefficients = std::move(candidate);
        return energy;
    }
};

/// Relative Frobenius norm of D outside the rejected Gram neighbourhood.
double omitted_density(const LinearLayout& layout, const std::vector<SpinBlocks>& spins, MPI_Comm comm);

struct LinearState
{
    typedef std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> Basis;
    LinearConfig cfg;
    LinearLayout layout;
    const GridPlan& plan;
    const Basis* aux_screened = nullptr;
    const Basis* ao_basis = nullptr;
    double ao_cutoff = 0.0;
    std::unique_ptr<Geometry> base_geom;
    std::unique_ptr<ImageCells> aux_cells;
    SparseX sx;
    LocalMetric metric;
    BlockPCGSolver solver;
    OperatorMixing mixing;
    std::vector<GridSupport> quad_cache;
    std::vector<SpinCoefficients> c_prev;
    std::vector<Row> y_prev;
    std::vector<std::unique_ptr<DensityBlocks>> densities;
    AtomPairs local_products{0};
    AtomPairs global_products{0};
    AtomPairs density_support{0};

    void prepare_pairs(bool derivatives, MPI_Comm comm)
    {
        if (!local_products.rows.empty())
        {
            return;
        }
        local_products.rows.resize(layout.nat);
        AtomPairs transpose(layout.nat);
        for (int blk : layout.local_blocks)
        {
            const LocalAOs left = ao_union(*base_geom, sx, layout, {blk});
            const LocalAOs right = ao_union(*base_geom, sx, layout, layout.q_nbrs[blk]);
            local_products.include(left.atoms, right.atoms);
            if (derivatives)
            {
                transpose.include(right.atoms, left.atoms);
            }
        }
        prepare_grid(*base_geom, ao_cutoff, layout, sx, quad_cache, local_products);
        global_products = local_products.collective(comm);
        if (derivatives)
        {
            for (int b = 0; b < layout.nat; ++b)
            {
                transpose.include(local_products.rows[b], {b});
            }
            density_support = transpose.collective(comm);
        }
    }

    LinearState(const LinearConfig& config, const GridPlan& grid) : cfg(config), plan(grid) {}

    void reset_history()
    {
        c_prev.clear();
        y_prev.clear();
    }

    void begin_exchange(size_t spins)
    {
        densities.clear();
        if (c_prev.size() != spins)
        {
            reset_history();
            c_prev.resize(spins);
            y_prev.resize(spins);
        }
    }

    template<class CV, class Cell>
    void initialize(CV& cv, const Cell& cell, const Basis& basis, const Points& points,
                    int alpha, double cutoff, double omega, double base_tail_width,
                    const Basis& base_aux, double qmax, int rank, int size)
    {
        if (!(omega > 0.0))
            throw std::invalid_argument("RI-RS local fitting requires screened exchange (omega > 0)");
        reset_history();
        ao_basis = &basis;
        ao_cutoff = cutoff;
        aux_screened = &base_aux;
        base_geom.reset(new Geometry(cell, cv, basis, base_aux, base_tail_width));
        const double reach = std::max(cutoff, 8.0);
        aux_cells.reset(new ImageCells(base_geom->centers, reach));
        const Basis& bare = cv.raw_basis(false);
        metric.tabulate(bare, omega, qmax);
        build_operator(points, alpha, rank, size);
    }

    /// Reuse the radial tables, geometry and grid when expanding the Gram support.
    void build_operator(const Points& points, int alpha, int rank, int size)
    {
        const double cutoff = ao_cutoff;
        layout = LinearLayout::build(*base_geom, alpha, cutoff, cfg, rank, size);
        layout.grid = plan;

        std::vector<bool> needed(layout.nat, false);
        for (int blk_g : layout.local_blocks)
        {
            for (int a : layout.blocks[blk_g].atoms) needed[a] = true;
            for (int blk_h : layout.q_nbrs[blk_g])
            {
                for (int b : layout.blocks[blk_h].atoms) needed[b] = true;
            }
        }
        for (int c : layout.local_atoms)
        {
            for (int blk_g : layout.quad_nbrs[c])
            {
                for (int a : layout.blocks[blk_g].atoms) needed[a] = true;
            }
        }
        sx.build(*base_geom, points, cutoff, *ao_basis, layout, needed);
        metric.local_v_metric(*base_geom, layout, solver.v_blocks);
        solver.factor_v_diagonals(layout);
    }

    double exchange_spin(
        size_t spin,
        const Points &points,
        const SpinBlocks &source,
        SpinBlocks &output,
        bool keep_y,
        MPI_Comm comm,
        OperatorSlice *slice)
    {
        prepare_pairs(keep_y, comm);
        const AtomPairs present = density_pairs(source, layout.nat, comm);
        const AtomPairs &needed = keep_y ? density_support : global_products;
        std::unique_ptr<DensityBlocks> density(new DensityBlocks(base_geom->ao, source, present, needed, comm));
        const DensityBlocks &d = *density;
        const AtomPairs requested = fock_pairs(present, global_products);
        FockBlocks h(base_geom->ao, requested, local_products);

        Row y_packed;
        y_packed.swap(y_prev[spin]);
        linear_quadrature_pass(
            *base_geom, *aux_cells, *ao_basis, *aux_screened, points, ao_cutoff, layout, sx, d, nullptr,
            &y_packed, nullptr, nullptr, quad_cache, comm);
        const double energy = c_prev[spin].update(layout, [&](NodeValues& c, bool warm) {
            return solver.solve_and_differentiate(
                *base_geom, *ao_basis, points, ao_cutoff, layout, cfg, sx, d, y_packed, c, warm, cfg.tol, comm,
                &h, nullptr, nullptr);
        });

        if (keep_y)
        {
            y_prev[spin].swap(y_packed);
        }
        else
        {
            Row().swap(y_packed);
        }
        const NodeValues& c = c_prev[spin].values();
        if (spin + 1 == c_prev.size())
        {
            std::array<const double*, 2> coefficients = {};
            coefficients[0] = c_prev[0].values().data();
            if (spin == 1) coefficients[1] = c.data();
            layout.check_shell(coefficients, comm);
        }
        linear_quadrature_pass(
            *base_geom, *aux_cells, *ao_basis, *aux_screened, points, ao_cutoff, layout, sx, d, &c,
            nullptr, &h, nullptr, quad_cache, comm);
        if (keep_y)
        {
            densities.push_back(std::move(density));
        }
        else
        {
            density.reset();
        }
        if (slice)
        {
            slice->spins.push_back(h.support());
            h.finish(
                source, comm, output,
                [&](const AtomBlock &ab, size_t k, const double *block) { slice->record(ab, k, block); });
        }
        else
        {
            h.finish(source, comm, output);
        }
        return energy;
    }

    void differentiate_spin(
        size_t spin,
        const Points &points,
        const DensityBlocks &d,
        bool strain,
        MPI_Comm comm,
        double spin_factor,
        Row &sum_forces)
    {
        Row y_packed;
        y_packed.swap(y_prev[spin]);

        Row forces(sum_forces.size(), 0.0);
        SparseBlocks m_blocks;
        c_prev[spin].update(layout, [&](NodeValues& c, bool warm) {
            return solver.solve_and_differentiate(
                *base_geom, *ao_basis, points, ao_cutoff, layout, cfg, sx, d, y_packed, c, warm, cfg.force_tol,
                comm, nullptr, &m_blocks, &forces);
        });

        const NodeValues& c = c_prev[spin].values();
        linear_quadrature_pass(
            *base_geom, *aux_cells, *ao_basis, *aux_screened, points, ao_cutoff, layout, sx, d, &c,
            nullptr, nullptr, &forces, quad_cache, comm);

        const Row dv = metric.derivative(*base_geom, layout, m_blocks, strain);
        for (size_t i = 0; i < sum_forces.size(); ++i)
        {
            sum_forces[i] += spin_factor * (forces[i] - dv[i]);
        }
    }
};
} // namespace linear
} // namespace rirs
#endif
