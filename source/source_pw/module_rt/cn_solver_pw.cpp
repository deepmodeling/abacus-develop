#include "source_pw/module_rt/cn_solver_pw.h"
#include "source_base/module_container/ATen/core/tensor_reserve.h"

#include "source_base/module_device/memory_op.h"
#include "source_base/timer.h"
#include "source_basis/module_pw/pw_momentum.h"

namespace hsolver
{
template <typename T, typename Device>
CNSolverPW<T, Device>::CNSolverPW(
    const ModulePW::PW_Basis_K &basis,
    const CNControls &cn_ctrl,
    int npol,
    const std::vector<int> &global_k,
    const diag_comm_info &comm,
    std::ostream &log)
    : basis_(basis), npol_(npol), batch_(cn_ctrl, global_k, comm, log), algebra_(comm)
{
}

template <typename T, typename Device>
void CNSolverPW<T, Device>::prepare_buffers(const int nbands, const int nbasis)
{
    ModuleBase::timer::start("CNSolverPW", "prepare_buffers");
    const int64_t elements = static_cast<int64_t>(nbands) * nbasis;
    ct::reserve_buffer<T, Device>(&rhs_, elements);
    ct::reserve_buffer<T, Device>(&clean_, elements);
    ModuleBase::timer::end("CNSolverPW", "prepare_buffers");
}

template <typename T, typename Device>
void CNSolverPW<T, Device>::update_precond(
    const int ik,
    const int dim,
    const T coefficient,
    const ModuleBase::Vector3<double> &momentum_shift)
{
    ModuleBase::timer::start("CNSolverPW", "update_precond");
    ct::reserve_buffer<T, Device>(&inverse_kinetic_, dim);
    std::vector<T> inverse(dim, T(1));
    for (int ig = 0; ig < dim; ++ig)
    {
        // The two spin components share the same kinetic diagonal; padding keeps an identity preconditioner.
        const int physical_g = npol_ == 2 ? ig % basis_.npwk_max : ig;
        if (physical_g >= basis_.npwk[ik])
        {
            continue;
        }
        const double kinetic =
            batch_.controls().kinetic_enabled ? ModulePW::shifted_kinetic(basis_, ik, physical_g, momentum_shift) : 0.0;
        inverse[ig] = T(1) / (T(1) + coefficient * static_cast<Real>(kinetic));
    }
    if (dim > 0)
    {
        base_device::memory::synchronize_memory_op<T, Device, base_device::DEVICE_CPU>()(
            inverse_kinetic_.template data<T>(), inverse.data(), dim);
    }
    ModuleBase::timer::end("CNSolverPW", "update_precond");
}

template <typename T, typename Device>
bool CNSolverPW<T, Device>::tracks_state() const
{
    return batch_.controls().preconditioner == PWPreconditioner::kinetic_recycle ||
           batch_.controls().linear.reconstruct;
}

template <typename T, typename Device>
void CNSolverPW<T, Device>::prepare_sequence(
    int nk,
    int ld,
    int bands,
    double dt,
    int step,
    int iteration)
{
    if (!tracks_state())
    {
        return;
    }

    // Electronic retries change dt or restart the iteration sequence; ordinary forward steps retain reusable history.
    const bool reset = responses_.size() != static_cast<size_t>(nk) || dt != sequence_.dt || ld != sequence_.ld ||
                       bands != sequence_.bands || step < sequence_.step ||
                       (step == sequence_.step && iteration <= sequence_.iteration);
    if (reset)
    {
        batch_.reset_audits();
        responses_.clear();
        responses_.resize(nk);
    }

    sequence_.dt = dt;
    sequence_.ld = ld;
    sequence_.bands = bands;
    sequence_.step = step;
    sequence_.iteration = iteration;
}

template <typename T, typename Device>
void CNSolverPW<T, Device>::invalidate_basis()
{
    batch_.reset_audits();
    responses_.clear();
}

template <typename T, typename Device>
void CNSolverPW<T, Device>::solve_kpoint(
    const ShiftedHOperator<T, Device> &op,
    const T *previous,
    T *current,
    int ik,
    int step,
    int iteration,
    bool detailed_output)
{
    const CNControls &ctrl = batch_.controls();
    const OrbLayout &layout = op.layout;
    const int dim = npol_ == 2 ? layout.ld : layout.npw;
    const T *rhs = rhs_.template data<T>();
    const bool need_projection = (ctrl.cn_init && iteration == 1) ||
                                 ctrl.preconditioner == PWPreconditioner::kinetic_recycle ||
                                 ctrl.preconditioner == PWPreconditioner::kinetic_subspace;
    const bool projected =
        need_projection && projection_.prepare(algebra_, layout.ld, dim, layout.bands, previous, rhs);
    const T *initial_residual = nullptr;
    if (ctrl.cn_init && iteration == 1 && projected)
    {
        const T *seed = projection_.seed();
        if (dim > 0)
        {
            base_device::memory::synchronize_memory_2d_op<T, Device, Device>()(
                current, layout.ld, seed, layout.ld, dim, layout.bands);
        }
        initial_residual = projection_.residual();
    }
    const T *inverse = ctrl.preconditioner == PWPreconditioner::none ? nullptr : inverse_kinetic_.template data<T>();
    LinearLowRank<T, Device> preconditioner(algebra_, inverse, dim);
    if (ctrl.preconditioner == PWPreconditioner::kinetic_subspace && projected)
    {
        const T *image = projection_.image();
        const LinearSmallLU &factor = projection_.factor();
        preconditioner.prepare_subspace(layout.ld, layout.bands, previous, image, factor, &correction_workspace_);
    }
    else if (ctrl.preconditioner == PWPreconditioner::kinetic_recycle && responses_[ik].rank() > 0)
    {
        const int rank = responses_[ik].rank();
        const T *directions = responses_[ik].directions();
        const T *images = responses_[ik].images();
        preconditioner.prepare_response(layout.ld, rank, directions, images, &correction_workspace_);
    }
    const int rank = preconditioner.rank();
    const LinearLowRank<T, Device> kinetic(algebra_, inverse, dim);
    const CNSolveResult details = batch_.solve_batch(
        op, preconditioner, kinetic, rhs, initial_residual, current, rank, projected, ik, step, iteration,
        detailed_output);
    if (ctrl.preconditioner == PWPreconditioner::kinetic_recycle)
    {
        if (details.retried || details.linear.reconstruction_fallbacks > 0)
        {
            responses_[ik].clear();
        }
        else if (projected)
        {
            const T *seed = projection_.seed();
            const T *residual = projection_.residual();
            const double tolerance = batch_.tolerance();
            responses_[ik].update(
                algebra_, layout.ld, dim, layout.bands, current, seed, residual, tolerance, &response_workspace_);
        }
    }
}

template <typename T, typename Device>
void CNSolverPW<T, Device>::solve(
    HSOperator<T, Device> &op,
    const psi::Psi<T, Device> &previous,
    psi::Psi<T, Device> *current,
    const double dt,
    const ModuleBase::Vector3<double> &momentum_shift,
    const int istep,
    const int iter,
    const bool detailed_output)
{
    ModuleBase::timer::start("CNSolverPW", "solve");
    const int bands = current->get_nbands();
    const int ld = current->get_nbasis();
    const int nk = current->get_nk();
    prepare_buffers(bands, ld);
    prepare_sequence(nk, ld, bands, dt, istep, iter);
    T *rhs = rhs_.template data<T>();
    // H is stored in Rydberg; CN includes the conversion to Hartree.
    const T coefficient(0.0, dt / 4.0);
    const T rhs_coefficient = -coefficient;
    for (int ik = 0; ik < nk; ++ik)
    {
        op.update_k(ik);
        current->fix_k(ik);
        previous.fix_k(ik);
        const int npw = current->get_ngk(ik);
        // A spinor spans both npwx-strided blocks, including their explicitly zeroed padding.
        const int dim = npol_ == 2 ? ld : npw;
        const OrbLayout layout{ld, npw, npol_, bands};
        const ShiftedHOperator<T, Device> rhs_op(op, rhs_coefficient, layout, nullptr);
        const ShiftedHOperator<T, Device> lhs_op(op, coefficient, layout, nullptr);
        const T *previous_data = clean_orbs<T, Device>(previous.get_pointer(), layout, &clean_);
        T *current_data = current->get_pointer();
        if (npol_ == 2)
        {
            zero_pad<T, Device>(current_data, layout);
        }
        rhs_op.apply(previous_data, rhs, ld, bands, nullptr);
        if (batch_.controls().preconditioner != PWPreconditioner::none)
        {
            update_precond(ik, dim, coefficient, momentum_shift);
        }
        solve_kpoint(lhs_op, previous_data, current_data, ik, istep, iter, detailed_output);
    }
    ModuleBase::timer::end("CNSolverPW", "solve");
}

template class CNSolverPW<std::complex<float>, base_device::DEVICE_CPU>;
template class CNSolverPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class CNSolverPW<std::complex<float>, base_device::DEVICE_GPU>;
template class CNSolverPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace hsolver
