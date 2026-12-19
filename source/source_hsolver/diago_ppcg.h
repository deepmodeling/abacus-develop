#ifndef DIAGO_PPCG_H
#define DIAGO_PPCG_H

#include "ppcg_workspace.h"
#include "source_base/macros.h"
#include "source_base/module_device/types.h"

#include <complex>
#include <vector>

namespace hsolver
{

template <typename T, typename Device>
class HSOperator;

// -----------------------------------------------------------------------------
// DiagoPPCG: Projection Preconditioned solver
// -----------------------------------------------------------------------------
//
// Implements the block-subspace diagonalization strategy used by
// ks_solver=ppcg. The solver updates groups of active Ritz pairs in a bounded
// local subspace with configurable global Rayleigh-Ritz steps. Operator images
// are cached, with independent periodic and cancellation-triggered refreshes.
// -----------------------------------------------------------------------------

namespace base_device = ::base_device;

// Check workspace sizes before allocating. Dense kernels and pool
// reductions use int element counts.
bool ppcg_workspace_dimensions_valid(
    int ld_psi,
    int nband,
    int dim,
    int sbsize);

template <typename T, typename Device>
class DiagoPPCG
{
  public:
    // -------------------------------------------------------------------------
    // Type aliases
    // -------------------------------------------------------------------------
    using Real = typename GetTypeReal<T>::type;

    using Workspace = typename PPCGWorkspaceType<T, Device>::type;

    // -------------------------------------------------------------------------
    // Constructor
    // rr_step is the explicit Ritz interval; PW INPUT defaults are supplied by
    // the caller. The internal H/S cache-refresh interval is independent of it.
    // -------------------------------------------------------------------------
    DiagoPPCG(
        const Real &diag_thr,
        const int &diag_iter_max,
        const int &sbsize,
        const int &rr_step);

    // -------------------------------------------------------------------------
    // Main entry point
    //
    // Returns average number of subspace iterations per band.
    // -------------------------------------------------------------------------
    double diag(
        const HSOperator<T, Device> &op,
        int ld_psi,
        int nband,
        int dim,
        T *psi_in,
        Real *eigenvalue_in,
        const std::vector<double> &ethr_band,
        const Real *prec);

    bool converged() const { return converged_; }

    int active_band_count() const { return active_band_count_; }

    bool iteration_limit_reached() const { return iteration_limit_reached_; }

    Real max_residual() const { return max_residual_; }

    int first_active_band() const { return first_active_band_; }

    Real first_active_threshold() const { return first_active_threshold_; }

    int rayleigh_ritz_count() const { return rayleigh_ritz_count_; }

    int root_recovery_count() const { return root_recovery_count_; }

  private:
    friend class DiagoPPCGProjectionTest;
    friend class DiagoPPCGRefinementTest;
    // -------------------------------------------------------------------------
    // Data members
    // -------------------------------------------------------------------------
    int maxiter_;
    int sbsize_;
    int rr_step_;
    Real diag_thr_;

    // Problem dimensions (set in diag())
    int ld_psi_ = 0;
    int n_band_ = 0;
    int n_dim_ = 0;
    bool converged_ = false;
    int active_band_count_ = 0;
    bool iteration_limit_reached_ = false;
    Real max_residual_ = Real(0);
    int first_active_band_ = -1;
    Real first_active_threshold_ = Real(0);
    int rayleigh_ritz_count_ = 0;
    int root_recovery_count_ = 0;

    // Working storage (column-major: ld_psi_ rows, n_band_ columns).
    Workspace hpsi_;
    Workspace spsi_;
    Workspace w_;  // residual / preconditioned residual
    Workspace sw_; // S * w
    Workspace hw_; // H * w
    Workspace p_;  // previous search direction (LOBPCG)
    Workspace sp_; // S * p
    Workspace hp_; // H * p
    std::vector<T> rr_hsub_;
    std::vector<T> rr_ssub_;
    std::vector<Real> rr_eval_;
    typename PPCGWorkspaceType<Real, Device>::type device_prec_;
    typename PPCGWorkspaceType<int, Device>::type column_indices_;

    // -------------------------------------------------------------------------
    // Internal helpers
    // -------------------------------------------------------------------------
    void validate_input(
        const T *psi_in,
        const Real *eigenvalue_in,
        const std::vector<double> &ethr_band,
        const Real *prec) const;

    // Apply the shared H/S operator to a block.
    void apply_h(
        const HSOperator<T, Device> &op,
        T *psi_in,
        T *hpsi_out,
        int ncol) const;
    void apply_s(
        const HSOperator<T, Device> &op,
        T *psi_in,
        T *spsi_out,
        int ncol) const;

    // Gram matrix: out[i, j] = <a_i | b_j>.
    void gram(
        const T *mat_a,
        const T *mat_b,
        int ncol_a,
        int ncol_b,
        std::vector<T> &out,
        int ld_out) const;

    // Project a contiguous block against all retained states.
    void project_against(
        const T *psi,
        T *x,
        T *sx,
        T *hx,
        int count) const;

    void project_search_directions(const HSOperator<T, Device> &op, const T *psi, int first_active);

    // -------------------------------------------------------------------------
    // Block-subspace helpers
    // -------------------------------------------------------------------------
    struct SmallSubspace
    {
        std::vector<T> k;       // K matrix (projected H)
        std::vector<T> m;       // M matrix (projected S)
        std::vector<Real> eval; // eigenvalues
        Workspace basis;        // Packed [X, W] or [X, W, P] for both projection and update
        Workspace hbasis;
        Workspace sbasis;
    };

    struct OperatorBlock
    {
        Workspace vectors;
        Workspace hvectors;
        Workspace svectors;
    };

    const int *column_map(const int *columns, int count);

    void refresh_images(
        const HSOperator<T, Device> &op,
        Workspace &vectors,
        Workspace &hvectors,
        Workspace &svectors,
        const std::vector<int> &columns);

    void retain_columns(OperatorBlock &block, const std::vector<int> &columns);

    void scale_to_unit_snorm(
        T *x,
        T *sx,
        T *hx,
        int ncols) const;

    void hermitize_projected(std::vector<T> &matrix, int dim) const;

    void insert_startup_gram_block(
        const T *left,
        const T *right,
        int row_count,
        int column_count,
        int row_offset,
        int column_offset,
        int matrix_dim,
        std::vector<T> &matrix,
        std::vector<T> &workspace) const;

    void build_startup_global_subspace(
        const T *psi,
        T *w_active,
        T *sw_active,
        T *hw_active,
        int active_count,
        SmallSubspace &subspace);

    void update_startup_global_subspace(
        T *psi,
        const T *w_active,
        const T *sw_active,
        const T *hw_active,
        int active_count,
        const SmallSubspace &subspace);

    // Measure the maximum norm of w_ and count consecutive converged bands from the start.
    int converged_prefix(const std::vector<double> &ethr_band);

    void build_small_subspace(
        const T *psi,
        int first,
        int count,
        int nblk,
        SmallSubspace &subspace) const;

    // Returns the number of valid Ritz vectors, including discarded states.
    // An identity fallback reports zero rather than pretending it is a solve.
    int solve_small_generalized(const int dim, const int nstates, SmallSubspace &subspace) const;

    void collect_discarded_ritz(
        const SmallSubspace &subspace,
        int kept_count,
        int valid_count,
        OperatorBlock &candidates) const;

    void project_candidate_complement(const HSOperator<T, Device> &op, const T *psi, OperatorBlock &candidates);

    bool recover_competing_ritz(
        const HSOperator<T, Device> &op,
        T *psi,
        Real *eigenvalue,
        bool ordered_ritz,
        int &first_active,
        const std::vector<double> &ethr_band,
        OperatorBlock &candidates);

    void update_one_block(
        const HSOperator<T, Device> &op,
        T *psi,
        int first,
        int count,
        int nblk,
        const SmallSubspace &subspace);

    bool rayleigh_ritz(
        T *psi,
        Real *eigenvalue,
        int &first_active,
        const std::vector<double> &ethr_band);

    bool refine_stalled_residual(
        const HSOperator<T, Device> &op,
        T *psi,
        Real *eigenvalue,
        const std::vector<double> &ethr_band,
        int band_hint);

    void compute_eigenpair_residual(const Real *eigenvalue);

    void rotate_basis(T *psi, const std::vector<T> &coefficients);

    // Consume the current X^H SX to build the Cholesky rotation in place.
    bool orthonormalize(T *psi, std::vector<T> &overlap);

    // Between Ritz solves the columns need not be individual eigenvectors.
    // Use the block gradient, and request a Ritz solve before declaring them
    // converged or changing the locked prefix.
    bool update_block_gradient(const T *psi, Real *eigenvalue, const std::vector<double> &ethr_band);
};

} // namespace hsolver

#endif // DIAGO_PPCG_H
