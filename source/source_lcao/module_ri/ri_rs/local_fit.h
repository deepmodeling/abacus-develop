#ifndef ABACUS_RIRS_LOCAL_FIT_H
#define ABACUS_RIRS_LOCAL_FIT_H

#include "gpu.h"
#include "coulomb_projection.h"
#include <memory>
#include "local_domains.h"
#include "distribution.h"
#include "source_basis/module_ao/orb_atomic_lm.h"
#include <limits>
#include <vector>
#include "quadrature.h"
#include <stdexcept>

namespace rirs
{
namespace linear
{
typedef std::vector<std::vector<Row>> SparseBlocks;
typedef std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> LocalBasis;

// Local rows of a block matrix, indexed by the neighbor order of LinearLayout.
// A matrix outside the device budget is uploaded one block at a time.
struct BlockPool
{
    std::vector<std::vector<size_t>> offsets;
    size_t count = 0;
    Buffer device;

    void index(const LinearLayout& layout, bool auxiliary);
    const double* read(size_t row, size_t neighbor, const SparseBlocks& host, Buffer& scratch) const;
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
                                   const SparseX& sx, const Row& d, const Row& y,
                                   Row& c, bool warm_start, double tolerance,
                                   MPI_Comm comm, Row* h, SparseBlocks* metric, Row* forces);
};
} // namespace linear

namespace linear
{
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
                             const SparseX& sx, const Row& d, const Row& c_global,
                             const BlockPCGSolver& factors, const SparseBlocks& gram,
                             Row* h_out, SparseBlocks* m_blocks, Row* forces);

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
                            const Row& d, const Row* c_packed, Row* y_packed, Row* h_out,
                            Row* forces, std::vector<Row>& quad_cache);
} // namespace linear
namespace linear
{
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
    BlockPCGSolver solver;
    std::vector<Row> quad_cache;
    std::vector<Row> c_prev;
    std::vector<Row> y_prev;

    LinearState(const LinearConfig& config, const GridPlan& grid) : cfg(config), plan(grid) {}

    template<class CV, class Cell>
    void initialize(CV& cv, const Cell& cell, const Basis& basis, const Points& points,
                    int alpha, double cutoff, double omega, double base_tail_width,
                    const Basis& base_aux, RadialTable& radial, int rank, int size)
    {
        if (!(omega > 0.0))
            throw std::invalid_argument("RI-RS local fitting requires screened exchange (omega > 0)");
        ao_basis = &basis;
        ao_cutoff = cutoff;
        aux_screened = &base_aux;
        base_geom.reset(new Geometry(cell, cv, basis, base_aux, base_tail_width));
        const double reach = std::max(cutoff, 8.0);
        aux_cells.reset(new ImageCells(base_geom->centers, reach));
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
        sx.build(*base_geom, points, cutoff, basis, layout, needed);

        sparse_fourier(cv, cell, layout, &solver.v_blocks, nullptr, false, radial);
        solver.factor_v_diagonals(layout);

    }

    double exchange_spin(size_t spin, const Points& points, const Row& d, Row& h,
                         bool keep_y, MPI_Comm comm)
    {
        if (c_prev.size() <= spin) c_prev.resize(spin + 1);
        if (y_prev.size() <= spin) y_prev.resize(spin + 1);

        Row y_packed;
        linear_quadrature_pass(*base_geom, *aux_cells, *ao_basis, *aux_screened, points,
                               ao_cutoff, layout, sx, d, nullptr, &y_packed, nullptr, nullptr, quad_cache);
        sum_matrix(y_packed.data(), y_packed.size(), comm);
        if (keep_y) y_prev[spin] = y_packed;
        else Row().swap(y_prev[spin]);

        h.assign(size_t(layout.m) * layout.m, 0.0);
        const bool warm = (c_prev[spin].size() == layout.c_total);
        const double energy = solver.solve_and_differentiate(
            *base_geom, *ao_basis, points, ao_cutoff, layout, cfg, sx, d, y_packed,
            c_prev[spin], warm, cfg.tol, comm, &h, nullptr, nullptr);

        linear_quadrature_pass(*base_geom, *aux_cells, *ao_basis, *aux_screened, points,
                               ao_cutoff, layout, sx, d, &c_prev[spin], nullptr, &h, nullptr, quad_cache);
        sum_matrix(h.data(), h.size(), comm);
        return energy;
    }

    template<class CV, class Cell>
    void differentiate_spin(size_t spin, CV& cv, const Cell& cell, const Points& points,
                            const Row& d, bool strain, RadialTable& radial, MPI_Comm comm,
                            double spin_factor, Row& sum_forces)
    {
        if (c_prev.size() <= spin) c_prev.resize(spin + 1);
        if (y_prev.size() <= spin) y_prev.resize(spin + 1);

        Row y_packed;
        if (y_prev[spin].size() == layout.c_total) y_packed = y_prev[spin];
        else
        {
            linear_quadrature_pass(*base_geom, *aux_cells, *ao_basis, *aux_screened, points,
                                   ao_cutoff, layout, sx, d, nullptr, &y_packed, nullptr, nullptr, quad_cache);
            sum_matrix(y_packed.data(), y_packed.size(), comm);
        }

        Row forces(sum_forces.size(), 0.0);
        SparseBlocks m_blocks;
        const bool warm = (c_prev[spin].size() == layout.c_total);
        solver.solve_and_differentiate(
            *base_geom, *ao_basis, points, ao_cutoff, layout, cfg, sx, d, y_packed,
            c_prev[spin], warm, cfg.force_tol, comm, nullptr, &m_blocks, &forces);

        linear_quadrature_pass(*base_geom, *aux_cells, *ao_basis, *aux_screened, points,
                               ao_cutoff, layout, sx, d, &c_prev[spin], nullptr, nullptr, &forces, quad_cache);

        const Row dv = sparse_fourier(cv, cell, layout, nullptr, &m_blocks, strain, radial);
        for (size_t i = 0; i < sum_forces.size(); ++i)
            sum_forces[i] += spin_factor * (forces[i] - dv[i]);
    }
};
} // namespace linear

} // namespace rirs
#endif
