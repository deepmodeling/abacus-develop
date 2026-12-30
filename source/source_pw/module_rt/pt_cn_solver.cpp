#include "source_pw/module_rt/pt_cn_solver.h"

#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_container/ATen/core/tensor_reserve.h"
#include "source_base/timer.h"
#include "source_basis/module_pw/pw_momentum.h"
#include "source_hsolver/module_linalg/kernels/linear_op.h"
#include "source_pw/module_rt/td_orbital_ops.h"

#include <algorithm>
#include <type_traits>

namespace hsolver
{
template <typename T, typename Device>
PTCNSolverPW<T, Device>::PTCNSolverPW(
    const ModulePW::PW_Basis_K &basis,
    const CNControls &ctrl,
    int npol,
    const ModuleBase::matrix &wg,
    const std::vector<int> &global_k,
    const diag_comm_info &comm,
    std::ostream &log)
    : basis_(basis), npol_(npol), comm_(comm), batch_(ctrl, global_k, comm, log), algebra_(comm), groups_(wg.nr),
      known_(wg.nr), history_(wg.nr), space_(comm)
{
    for (int ik = 0; ik < wg.nr; ++ik)
    {
        groups_[ik] = pt::group_bands(wg, ik);
    }
}

template <typename T, typename Device>
void PTCNSolverPW<T, Device>::predict(
    HSOperator<T, Device> &left,
    const psi::Psi<T, Device> &previous,
    double dt,
    psi::Psi<T, Device> *current)
{
    ModuleBase::timer::Scope timer("PTCNSolverPW", "predict");
    // Convert the Hamiltonian in Ry to Hartree for the half step.
    const std::complex<double> coeff(0.0, dt / 4.0);
    if (coeff != coeff_)
    {
        batch_.reset_audits();
        coeff_ = coeff;
    }
    const T minus_coeff = static_cast<T>(-coeff_);
    const int bands = previous.get_nbands();
    const int ld = previous.get_nbasis();
    const int64_t size = static_cast<int64_t>(ld) * bands;
    ct::reserve_buffer<T, Device>(&hpsi_, size);
    // Reuse the right-hand side buffer to clean the immutable left spinors before the first correction.
    ct::reserve_buffer<T, Device>(&rhs_, size);
    T *image = hpsi_.data<T>();
    for (int ik = 0; ik < previous.get_nk(); ++ik)
    {
        history_[ik].ranks.clear();
        left.update_k(ik);
        previous.fix_k(ik);
        current->fix_k(ik);
        const OrbLayout layout{ld, previous.get_ngk(ik), npol_, bands};
        const int dim = orb_dim(layout);
        const T *psi = clean_orbs<T, Device>(previous.get_pointer(), layout, &rhs_);
        T *prediction = current->get_pointer();
        const ct::Tensor energy = orbital_hmat(left, layout, algebra_, psi, image);
        pt_project(algebra_, layout, groups_[ik], energy, psi, image);
        ct::reserve_buffer<T, Device>(&known_[ik], size);
        T *b = known_[ik].data<T>();
        linear_op<T, Device>().batch(ld, dim, bands, b, psi, image, T(1), minus_coeff, nullptr, nullptr, nullptr);
        linear_op<T, Device>().batch(ld, dim, bands, prediction, b, psi, T(2), T(-1), nullptr, nullptr, nullptr);
        zero_pad<T, Device>(prediction, layout);
    }
}

template <typename T, typename Device>
void PTCNSolverPW<T, Device>::prepare_rhs(
    const ct::Tensor &energy,
    const OrbLayout &layout,
    int ik,
    const T *psi)
{
    const int bands = layout.bands;
    const int ld = layout.ld;
    const int64_t size = static_cast<int64_t>(ld) * bands;
    const int64_t elements = static_cast<int64_t>(bands) * bands;
    ct::reserve_buffer<T, Device>(&rotated_, size);
    ct::reserve_buffer<T, base_device::DEVICE_CPU>(&host_rotation_, elements);
    T *host = host_rotation_.data<T>();
    std::fill_n(host, elements, T(0));
    double *shifts = shifts_.resize(bands);
    int first = 0;
    for (const std::vector<int> &group : groups_[ik])
    {
        const int n = group.size();
        ct::Tensor block = pt::group_block(energy, bands, group);
        double *values = shifts + first;
        pt::eigensystem(n, comm_, &block, values);
        const std::complex<double> *vectors = block.data<std::complex<double>>();
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                host[group[i] + (first + j) * bands] = static_cast<T>(vectors[i + j * n]);
            }
        }
        first += n;
    }
    shifts_.upload();
    // Keep C alive across Krylov iterations, which reuse the algebra coefficient buffer.
    ct::reserve_buffer<T, Device>(&rotation_, elements);
    T *c = rotation_.data<T>();
    base_device::memory::synchronize_memory_op<T, Device, base_device::DEVICE_CPU>()(c, host, elements);
    const T *known = known_[ik].data<T>();
    T *rhs = rhs_.data<T>();
    T *guess = rotated_.data<T>();
    const int dim = orb_dim(layout);
    algebra_.expand_prepared(ld, dim, bands, bands, known, c, rhs, T(0));
    algebra_.expand_prepared(ld, dim, bands, bands, psi, c, guess, T(0));
}

template <typename T, typename Device>
const double *PTCNSolverPW<T, Device>::prep_kinetic(
    int ik, const OrbLayout &layout, const ModuleBase::Vector3<double> &vecpot)
{
    if (batch_.controls().preconditioner == PWPreconditioner::none)
    {
        return nullptr;
    }
    const int dim = orb_dim(layout);
    ct::reserve_buffer<double, base_device::DEVICE_CPU>(&host_kinetic_, dim);
    double *energy = host_kinetic_.data<double>();
    const bool enabled = batch_.controls().kinetic_enabled;
    for (int ig = 0; ig < layout.npw; ++ig)
    {
        energy[ig] = enabled ? ModulePW::shifted_kinetic(basis_, ik, ig, vecpot) : 0.0;
    }
    if (layout.npol == 2)
    {
        // Both spin components share the same kinetic diagonal and padding.
        const int stride = layout.ld / 2;
        std::fill(energy + layout.npw, energy + stride, 0.0);
        std::copy_n(energy, stride, energy + stride);
    }
    if (std::is_same<Device, base_device::DEVICE_CPU>::value)
    {
        return energy;
    }
    ct::reserve_buffer<double, Device>(&device_kinetic_, dim);
    double *diagonal = device_kinetic_.data<double>();
    if (dim > 0)
    {
        base_device::memory::synchronize_memory_op<double, Device, base_device::DEVICE_CPU>()(diagonal, energy, dim);
    }
    return diagonal;
}

template <typename T, typename Device>
void PTCNSolverPW<T, Device>::solve_shifted(
    const HSOperator<T, Device> &op,
    const OrbLayout &layout,
    const T *psi,
    const ct::Tensor &energy,
    const double *diagonal,
    int ik,
    int step,
    int scf_iter,
    bool detailed_output)
{
    const CNControls &ctrl = batch_.controls();
    const pt::Groups &groups = groups_[ik];
    const bool initialize = ctrl.cn_init && scf_iter == 2;
    const bool subspace = ctrl.preconditioner == PWPreconditioner::kinetic_subspace;
    const bool recycle = ctrl.preconditioner == PWPreconditioner::kinetic_recycle;
    const int64_t size = static_cast<int64_t>(layout.ld) * layout.bands;
    const T *rhs = rhs_.data<T>();
    T *x = rotated_.data<T>();
    const T *initial = nullptr;
    if (initialize || subspace)
    {
        const T *image = hpsi_.data<T>();
        space_.prepare_subspace(algebra_, layout, groups, psi, image, energy, coeff_);
    }
    else if (recycle)
    {
        space_.prepare_recycle(algebra_, layout, groups, op, history_[ik], shifts_, coeff_);
    }
    if (initialize)
    {
        ct::reserve_buffer<T, Device>(&residual_, size);
        T *residual = residual_.data<T>();
        space_.project(algebra_, shifts_, rhs, layout.bands, nullptr, x, residual);
        initial = residual;
    }
    if (recycle)
    {
        ct::reserve_buffer<T, Device>(&seed_, size);
        base_device::memory::synchronize_memory_op<T, Device, Device>()(seed_.data<T>(), x, size);
    }
    const bool use_coarse = subspace || (recycle && !initialize);
    const int rank = use_coarse ? space_.rank() : 0;
    const PTSpace<T, Device> *space = rank > 0 ? &space_ : nullptr;
    const T coeff = static_cast<T>(coeff_);
    const ShiftedHOperator<T, Device> lhs(op, coeff, layout, &shifts_);
    const int dim = orb_dim(layout);
    const PTPrecond<T, Device> kinetic(algebra_, diagonal, dim, shifts_, coeff, nullptr, nullptr);
    // The initial residual remains valid for the entire solve, including restarts.
    T *scratch = rank > 0 ? hpsi_.data<T>() : nullptr;
    const PTPrecond<T, Device> precond(algebra_, diagonal, dim, shifts_, coeff, space, scratch);
    const bool projected = initialize || rank > 0;
    const CNSolveResult result = batch_.solve_batch(
        lhs, precond, kinetic, rhs, initial, x, rank, projected, ik, step, scf_iter, detailed_output);
    if (recycle)
    {
        if (result.retried || result.linear.reconstruction_fallbacks > 0)
        {
            history_[ik].ranks.clear();
        }
        else
        {
            const T *seed = seed_.data<T>();
            space_.save_changes(algebra_, groups, x, seed, &history_[ik]);
        }
    }
}

template <typename T, typename Device>
void PTCNSolverPW<T, Device>::correct(
    HSOperator<T, Device> &right,
    const ModuleBase::Vector3<double> &vecpot,
    int step,
    int scf_iter,
    bool detailed_output,
    psi::Psi<T, Device> *current)
{
    ModuleBase::timer::Scope timer("PTCNSolverPW", "correct");
    const int ld = current->get_nbasis();
    const int bands = current->get_nbands();
    const T one(1);
    const T zero(0);
    for (int ik = 0; ik < current->get_nk(); ++ik)
    {
        right.update_k(ik);
        current->fix_k(ik);
        const OrbLayout layout{ld, current->get_ngk(ik), npol_, bands};
        const int dim = orb_dim(layout);
        T *psi = current->get_pointer();
        T *image = hpsi_.data<T>();
        const ct::Tensor energy = orbital_hmat(right, layout, algebra_, psi, image);
        prepare_rhs(energy, layout, ik, psi);
        const double *diagonal = prep_kinetic(ik, layout, vecpot);
        solve_shifted(right, layout, psi, energy, diagonal, ik, step, scf_iter, detailed_output);
        if (dim > 0)
        {
            const T *solution = rotated_.data<T>();
            const T *c = rotation_.data<T>();
            ModuleBase::gemm_op<T, Device>()('N', 'C', dim, bands, bands, &one, solution, ld, c, bands, &zero, psi, ld);
        }
        zero_pad<T, Device>(psi, layout);
    }
}

template class PTCNSolverPW<std::complex<float>, base_device::DEVICE_CPU>;
template class PTCNSolverPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class PTCNSolverPW<std::complex<float>, base_device::DEVICE_GPU>;
template class PTCNSolverPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace hsolver
