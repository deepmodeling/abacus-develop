#include "source_pw/module_rt/prop_etrs_pw.h"
#include "source_base/module_container/ATen/core/tensor_reserve.h"

#include "source_base/parallel_device.h"
#include "source_base/tool_quit.h"
#include "source_pw/module_rt/td_ion_pw.h"

#include <iostream>
#include <sstream>

namespace pw
{
template <typename T, typename Device>
ETRSPropPW<T, Device>::ETRSPropPW(
    const hsolver::ExpControls &exp_ctrl,
    int npol,
    const std::vector<int> &global_k,
    const hsolver::diag_comm_info &comm,
    std::ostream &log)
    : pool_comm_(comm), npol_(npol), global_k_(global_k), log_(log)
{
    exponential_ = hsolver::make_exp_action<T, Device>(exp_ctrl, comm);
    log_ << " PW RT-TDDFT propagator: ETRS; exponential: ";
    if (exp_ctrl.expansion == hsolver::ExpMethod::taylor)
    {
        log_ << "taylor; order=" << exp_ctrl.taylor_order << "; predictor=shared powers\n";
    }
    else
    {
        const double rel_tol = exponential_->rel_tol();
        log_ << "lanczos; tolerance=" << rel_tol << "; maximum dimension=" << exp_ctrl.krylov_max << '\n';
    }
}

template <typename T, typename Device>
void ETRSPropPW<T, Device>::begin_trial()
{
    // Recompute the left half-step when a retry changes the interval duration or accepted starting state.
    half_ready_ = false;
}

template <typename T, typename Device>
void ETRSPropPW<T, Device>::report(
    const hsolver::ExpResult &result,
    int ik,
    int elec_step,
    int scf_iter,
    bool log_detail) const
{
    std::ostringstream text;
    text << " PW ETRS exponential: step=" << elec_step << " scf_iter=" << scf_iter
         << " global_k=" << global_k_.at(ik) + 1 << " order_or_dimension=" << result.order_or_dim
         << " operator_calls=" << result.hpsi_calls << " operator_columns=" << result.hpsi_cols
         << " subdivisions=" << result.bisect_count << " reorthogonalizations=" << result.reorth_count;
    if (result.has_err_est)
    {
        text << " estimated_error=" << result.rel_err_est;
    }
    if (log_detail)
    {
        log_ << text.str() << '\n';
    }
    if (result.state != hsolver::ExpState::success)
    {
        text << " failed_band=" << result.failed_band + 1 << "; reduce td_dt or adjust exponential controls.";
        const std::string message = text.str();
        // stdout is disabled on non-world-root ranks; report from the failing pool.
        if (pool_comm_.rank == 0)
        {
            std::cerr << message << std::endl;
        }
#ifdef __MPI
        // Flush the pool root's diagnostic before any peer can terminate the MPI job.
        double diag_sent = 1.0;
        Parallel_Common::bcast_data(&diag_sent, 1, pool_comm_.comm, 0);
#endif
        ModuleBase::WARNING_QUIT("ETRSPropPW", message);
    }
}

template <typename T, typename Device>
void ETRSPropPW<T, Device>::evolve(
    TDHamiltPW<T, Device> *hamilt,
    const TDHistoryPW<T, Device> &history,
    const typename GetTypeReal<T>::type *veff,
    int nveff,
    const elecstate::TDFieldManager &field,
    const unitcell::IonicState &sample,
    const unitcell::IonicState &right,
    psi::Psi<T, Device> *current,
    int elec_step,
    int scf_iter,
    bool log_detail)
{
    using Real = typename T::value_type;
    const bool predictor = scf_iter == 1;
    const psi::Psi<T, Device> &previous = history.previous();
    const int ld = current->get_nbasis();
    const int bands = current->get_nbands();
    const int64_t stride = static_cast<int64_t>(ld) * bands;
    if (predictor)
    {
        // Cache the left half-step once per trial; all correctors share the same accepted left Hamiltonian.
        const int64_t size = stride * current->get_nk();
        if (half_psi_.NumElements() < size)
        {
            // Release obsolete storage before allocating a larger half-step buffer.
            half_psi_ = ct::Tensor();
        }
        ct::reserve_buffer<T, Device>(&half_psi_, size);
        const Real *left_potential = history.left_potential();
        const ModuleBase::Vector3<double> &left_field = field.A_left_ha();
        hamilt->bind_sample(left_potential, left_field, sample);
    }
    else
    {
        if (!half_ready_)
        {
            ModuleBase::WARNING_QUIT("ETRSPropPW", "Missing left half-step for the current trial.");
        }
        const ModuleBase::Vector3<double> &right_field = field.A_right_ha();
        // Complete the cached left half-step using the current right-endpoint potential, field and ions.
        hamilt->bind_sample(veff, right_field, right);
    }

    // A half-step in Hartree atomic time contributes dt/4 to the exponential of a Hamiltonian stored in Ry.
    const double alpha = field.interval_dt_ha() / 4.0;
    for (int ik = 0; ik < current->get_nk(); ++ik)
    {
        hamilt->update_k(ik);
        current->fix_k(ik);
        previous.fix_k(ik);
        const hsolver::OrbLayout layout{ld, current->get_ngk(ik), npol_, bands};
        T *output = current->get_pointer();
        T *half = half_psi_.template data<T>() + ik * stride;
        hsolver::ExpResult result;
        if (predictor)
        {
            // Generate both the reusable half-step and a full-step density predictor from the left Hamiltonian.
            const T *input = previous.get_pointer();
            result = exponential_->apply_pair(*hamilt, layout, alpha, input, half, output);
        }
        else
        {
            result = exponential_->apply(*hamilt, layout, alpha, half, output);
        }
        report(result, ik, elec_step, scf_iter, log_detail);
    }
    half_ready_ = true;
}

template class ETRSPropPW<std::complex<float>, base_device::DEVICE_CPU>;
template class ETRSPropPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class ETRSPropPW<std::complex<float>, base_device::DEVICE_GPU>;
template class ETRSPropPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace pw
