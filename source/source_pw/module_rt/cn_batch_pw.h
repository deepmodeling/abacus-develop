#ifndef HSOLVER_CN_BATCH_PW_H
#define HSOLVER_CN_BATCH_PW_H
#include "source_hsolver/hs_operator.h"
#include "source_hsolver/module_linalg/hsolver_linear.h"
#include "source_hsolver/module_linalg/orb_buffer.h"

#include "source_pw/module_rt/pt_common.h"

#include <iosfwd>
#include <string>
#include <vector>

namespace hsolver
{
enum class PWPreconditioner
{
    none,
    kinetic,
    kinetic_recycle,
    kinetic_subspace
};

/** @brief Crank-Nicolson linear solve and preconditioner controls. */
struct CNControls
{
    LinearControls linear;
    PWPreconditioner preconditioner = PWPreconditioner::kinetic;
    bool cn_init = false;
    bool kinetic_enabled = true;
};

LinearMethod parse_linear_method(const std::string &name);
PWPreconditioner parse_pw_precond(const std::string &name);

//! Apply I + coefficient * (H - shift) to a packed block of orbitals.
template <typename T, typename Device>
class ShiftedHOperator final : public LinearOperator<T, Device>
{
  public:
    const OrbLayout layout;

    ShiftedHOperator(
        const HSOperator<T, Device> &op,
        const T coefficient,
        const OrbLayout &layout,
        const PTShifts<Device> *shifts);
    bool has_shifts() const { return shifts_ != nullptr; }
    void apply(
        const T *x,
        T *y,
        int ld,
        int nvec,
        const int *initial_col_idx) const override;

  private:
    const HSOperator<T, Device> &op_;
    const T coefficient_;
    const PTShifts<Device> *shifts_;
};

//! Convergence and preconditioning statistics for one k point.
struct CNSolveResult
{
    LinearSolveResult linear;
    int coarse_rank = 0;
    bool projected = false;
    bool cn_initial = false;
    bool retried = false;
};

//! Shared Krylov iteration, residual checks and failure handling for PW CN equations.
template <typename T, typename Device>
class CNBatchPW
{
  public:
    CNBatchPW(
        const CNControls &ctrl,
        const std::vector<int> &global_k,
        const diag_comm_info &comm,
        std::ostream &log);
    const CNControls &controls() const { return ctrl_; }
    double tolerance() const { return solver_.tolerance(); }
    void reset_audits();

    //! Solve all columns and spend only the remaining iteration budget on a kinetic retry.
    CNSolveResult solve_batch(
        const ShiftedHOperator<T, Device> &op,
        const LinearOperator<T, Device> &preconditioner,
        const LinearOperator<T, Device> &kinetic,
        const T *rhs,
        const T *initial_residual,
        T *current,
        int rank,
        bool projected,
        int ik,
        int step,
        int iteration,
        bool detailed_output);

  private:
    struct Audit
    {
        unsigned int solve_count = 0;
        int independent_step = -1;
    };
    CNControls ctrl_;
    const std::vector<int> global_k_;
    std::ostream &log_;
    HSolverLinear<T, Device> solver_;
    std::vector<Audit> audits_;

    bool require_audit(int step, Audit *state) const;
    void report_solve(
        const CNSolveResult &details,
        int ik,
        int step,
        int iteration) const;
};
} // namespace hsolver
#endif
