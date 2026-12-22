#include "source_pw/module_rt/cn_batch_pw.h"

#include "source_base/tool_quit.h"
#include "source_hsolver/module_linalg/kernels/linear_op.h"
#include "source_pw/module_rt/kernels/pt_op.h"

#include <iomanip>
#include <ostream>
#include <sstream>

namespace hsolver
{
namespace
{

struct LinearMethodName
{
    const char *name;
    LinearMethod method;
};

constexpr LinearMethodName linear_method_names[] = {
    {"bicgstab", LinearMethod::bicgstab}, {"cgs", LinearMethod::cgs}, {"gmres", LinearMethod::gmres}};

struct PWPrecondName
{
    const char *name;
    PWPreconditioner preconditioner;
};

constexpr PWPrecondName pw_precond_names[] = {{"none", PWPreconditioner::none}, {"kinetic", PWPreconditioner::kinetic},
    {"kinetic_recycle", PWPreconditioner::kinetic_recycle}, {"kinetic_subspace", PWPreconditioner::kinetic_subspace}};

} // namespace

LinearMethod parse_linear_method(const std::string &name)
{
    for (const LinearMethodName &entry : linear_method_names)
    {
        if (name == entry.name)
        {
            return entry.method;
        }
    }
    const std::string message = "Unsupported linear solver: " + name;
    ModuleBase::WARNING_QUIT("CNSolverPW", message);
}

PWPreconditioner parse_pw_precond(const std::string &name)
{
    for (const PWPrecondName &entry : pw_precond_names)
    {
        if (name == entry.name)
        {
            return entry.preconditioner;
        }
    }
    const std::string message = "Unsupported preconditioner: " + name;
    ModuleBase::WARNING_QUIT("CNSolverPW", message);
}

template <typename T, typename Device>
ShiftedHOperator<T, Device>::ShiftedHOperator(
    const HSOperator<T, Device> &op,
    const T coefficient,
    const OrbLayout &layout,
    const PTShifts<Device> *shifts)
    : layout(layout), op_(op), coefficient_(coefficient), shifts_(shifts)
{
}

template <typename T, typename Device>
void ShiftedHOperator<T, Device>::apply(
    const T *x,
    T *y,
    int ld,
    int nvec,
    const int *initial_col_idx) const
{
    op_.hpsi(x, y, ld, nvec);
    // Keep H zero on padding so the shifted operator retains only its identity term there.
    if (layout.npol == 2)
    {
        const OrbLayout active{ld, layout.npw, layout.npol, nvec};
        zero_pad<T, Device>(y, active);
    }
    const int dim = layout.npol == 2 ? ld : layout.npw;
    if (shifts_)
    {
        const int *indices = shifts_->indices(initial_col_idx, nvec);
        const double *values = shifts_->device();
        pt_op<T, Device>().shifted(ld, dim, nvec, indices, values, coefficient_, x, nullptr, y);
    }
    else
    {
        linear_op<T, Device>().batch(ld, dim, nvec, y, x, y, T(1), coefficient_, nullptr, nullptr, nullptr);
    }
}

template <typename T, typename Device>
CNBatchPW<T, Device>::CNBatchPW(
    const CNControls &ctrl,
    const std::vector<int> &global_k,
    const diag_comm_info &comm,
    std::ostream &log)
    : ctrl_(ctrl), global_k_(global_k), log_(log), solver_(ctrl.linear, comm)
{
    const char *method = nullptr;
    for (const LinearMethodName &entry : linear_method_names)
    {
        if (ctrl_.linear.solver == entry.method)
        {
            method = entry.name;
            break;
        }
    }
    const char *preconditioner = nullptr;
    for (const PWPrecondName &entry : pw_precond_names)
    {
        if (ctrl_.preconditioner == entry.preconditioner)
        {
            preconditioner = entry.name;
            break;
        }
    }
    if (preconditioner == nullptr)
    {
        ModuleBase::WARNING_QUIT("CNSolverPW", "Unsupported preconditioner.");
    }
    if (ctrl_.linear.solver != LinearMethod::gmres)
    {
        // Ignore the GMRES-only option for other solvers.
        ctrl_.linear.reconstruct = false;
    }
    reset_audits();
    std::ostringstream info;
    info << " PW RT-TDDFT linear solver: " << method << "; tolerance: " << std::scientific << std::setprecision(6)
         << solver_.tolerance() << "; maximum iterations: " << ctrl_.linear.max_iterations
         << "; restart: " << ctrl_.linear.restart << '\n'
         << "   Preconditioner: " << preconditioner << "; CN initial guess: " << ctrl_.cn_init
         << "; residual reconstruction: " << ctrl_.linear.reconstruct << '\n';
    log_ << info.str();
}

template <typename T, typename Device>
void CNBatchPW<T, Device>::reset_audits()
{
    audits_.assign(global_k_.size(), Audit());
}

template <typename T, typename Device>
bool CNBatchPW<T, Device>::require_audit(int step, Audit *state) const
{
    if (!ctrl_.linear.reconstruct)
    {
        return true;
    }
    constexpr unsigned int audit_period = 16;
    const bool required = state->solve_count % audit_period == 0 || state->independent_step == step;
    ++state->solve_count;
    return required;
}

template <typename T, typename Device>
void CNBatchPW<T, Device>::report_solve(
    const CNSolveResult &details,
    int ik,
    int step,
    int iteration) const
{
    const LinearSolveResult &result = details.linear;
    const int evolution_step = step + 1;
    std::ostringstream record;
    record << std::scientific << std::setprecision(6) << " PW RT-TDDFT linear solve: evolution_step=" << evolution_step
           << " scf_iter=" << iteration << " global_k=" << global_k_.at(ik) + 1 << '\n'
           << "   iterations=" << result.iterations << " restarts=" << result.restarts
           << " operator_calls=" << result.operator_calls << " operator_columns=" << result.operator_columns
           << " pre_orth_residual=" << result.max_residual
           << " residual_kind=" << (result.reconstructed ? "reconstructed" : "independent")
           << " true_checks=" << result.true_checks << '\n'
           << "   reconstruction_fallbacks=" << result.reconstruction_fallbacks
           << " coarse_rank=" << details.coarse_rank << " kinetic_retry=" << details.retried
           << " cn_projected=" << details.projected << " cn_initial=" << details.cn_initial << '\n';
    log_ << record.str();
}

template <typename T, typename Device>
CNSolveResult CNBatchPW<T, Device>::solve_batch(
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
    bool detailed_output)
{
    CNSolveResult details;
    details.coarse_rank = rank;
    details.projected = projected;
    details.cn_initial = initial_residual != nullptr;
    Audit &audit = audits_.at(ik);
    const bool force_check = require_audit(step, &audit);
    const int ld = op.layout.ld;
    const int dim = op.layout.npol == 2 ? ld : op.layout.npw;
    const int bands = op.layout.bands;
    const int limit = ctrl_.linear.max_iterations;
    LinearSolveResult &first = details.linear;
    first = solver_.solve(
        op, preconditioner, ld, bands, dim, current, rhs, initial_residual, force_check, limit,
        ctrl_.linear.reconstruct);
    if (first.status != LinearSolveStatus::converged && rank > 0 && first.iterations < limit)
    {
        const int remaining = limit - first.iterations;
        LinearSolveResult retry =
            solver_.solve(op, kinetic, ld, bands, dim, current, rhs, nullptr, true, remaining, false);
        retry.iterations += first.iterations;
        retry.restarts += first.restarts;
        retry.operator_calls += first.operator_calls;
        retry.operator_columns += first.operator_columns;
        retry.true_checks += first.true_checks;
        retry.reconstruction_fallbacks += first.reconstruction_fallbacks;
        details.linear = retry;
        details.retried = true;
    }
    if (details.linear.reconstruction_fallbacks > 0)
    {
        audit.independent_step = step;
    }
    if (detailed_output && log_.good())
    {
        report_solve(details, ik, step, iteration);
    }
    if (details.linear.status != LinearSolveStatus::converged)
    {
        const LinearSolveResult &result = details.linear;
        std::ostringstream message;
        const int evolution_step = step + 1;
        const char *column = op.has_shifts() ? ", rotated column " : ", band ";
        std::string band_label = "unknown";
        if (result.failed_band >= 0)
        {
            band_label = std::to_string(result.failed_band + 1);
        }
        message << "PW RT-TDDFT linear solve failed at electronic evolution step " << evolution_step
                << ", SCF iteration " << iteration << ", global_k=" << global_k_.at(ik) + 1 << column << band_label
                << ", after " << result.iterations << " iterations: " << linear_status_name(result.status)
                << "; residual = " << result.max_residual;
        ModuleBase::WARNING_QUIT("CNSolverPW", message.str());
    }
    return details;
}

template class ShiftedHOperator<std::complex<float>, base_device::DEVICE_CPU>;
template class CNBatchPW<std::complex<float>, base_device::DEVICE_CPU>;
template class ShiftedHOperator<std::complex<double>, base_device::DEVICE_CPU>;
template class CNBatchPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class ShiftedHOperator<std::complex<float>, base_device::DEVICE_GPU>;
template class CNBatchPW<std::complex<float>, base_device::DEVICE_GPU>;
template class ShiftedHOperator<std::complex<double>, base_device::DEVICE_GPU>;
template class CNBatchPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace hsolver
