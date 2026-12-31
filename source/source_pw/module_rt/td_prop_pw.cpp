#include "source_pw/module_rt/td_prop_pw.h"

#include "source_pw/module_rt/prop_cn_pw.h"
#include "source_pw/module_rt/prop_etrs_pw.h"
#include "source_pw/module_rt/td_pw.h"

#include "source_base/parallel_reduce.h"

namespace pw
{
namespace
{
hsolver::CNControls parse_cn_controls(const Input_para &input)
{
    hsolver::CNControls ctrl;
    ctrl.linear.solver = hsolver::parse_linear_method(input.lin_solver);
    ctrl.linear.tolerance = input.lin_thr;
    ctrl.linear.max_iterations = input.lin_maxiter;
    ctrl.linear.restart = input.lin_gmres_restart;
    ctrl.linear.reconstruct = input.lin_reconstruct;
    ctrl.preconditioner = hsolver::parse_pw_precond(input.lin_precond);
    ctrl.cn_init = input.td_cn_init;
    ctrl.kinetic_enabled = input.t_in_h;
    return ctrl;
}
} // namespace

template <typename T, typename Device>
TDPropPW<T, Device>::TDPropPW(
    const ModulePW::PW_Basis_K &basis,
    const Input_para &input,
    int npol,
    const std::vector<int> &global_k,
    const hsolver::diag_comm_info &comm,
    std::ostream &log)
    : basis_(basis), qmax_(td_momentum_bound(basis, basis.tpiba)), npol_(npol), kpar_(input.kpar), comm_(comm),
      orb_ops_(npol, hsolver::parse_orth_method(input.td_orthonormal), input.td_out_stat, global_k, comm, log)
{
}

template <typename T, typename Device>
void TDPropPW<T, Device>::make_td_prop(
    const Input_para &input,
    const ModuleBase::matrix &wg,
    const std::vector<int> &global_k,
    std::ostream &log)
{
    switch (input.propagator)
    {
    case 0:
        prop_.reset(new CNPropPW<T, Device>(basis_, parse_cn_controls(input), npol_, global_k, comm_, log));
        break;
    case 2:
    {
        hsolver::ExpControls exp_ctrl;
        if (input.td_exp_method == "taylor")
        {
            exp_ctrl.expansion = hsolver::ExpMethod::taylor;
        }
        exp_ctrl.taylor_order = input.td_exp_order;
        exp_ctrl.rel_tol = input.td_exp_thr;
        exp_ctrl.krylov_max = input.td_exp_krylov_dim;
        prop_.reset(new ETRSPropPW<T, Device>(exp_ctrl, npol_, global_k, comm_, log));
        break;
    }
    case 4:
        prop_.reset(new PTCNPropPW<T, Device>(basis_, parse_cn_controls(input), npol_, wg, global_k, comm_, log));
        break;
    }
}

template <typename T, typename Device>
double TDPropPW<T, Device>::sample_time(double left, double right) const
{
    return prop_->sample_time(left, right);
}

template <typename T, typename Device>
bool TDPropPW<T, Device>::accept_endpoint(
    psi::Psi<T, Device> *current,
    int totstep,
    int scf_iter,
    bool log_detail,
    bool converged)
{
    if (!prop_->orth_at_endpoint())
    {
        return converged;
    }

    int changed = orb_ops_.correct(current, totstep, scf_iter, log_detail);
    // Density construction is collective. An unconverged endpoint always needs a fresh density.
    if (converged && orb_ops_.orth_enabled() && kpar_ > 1)
    {
        Parallel_Reduce::reduce_all(changed);
    }
    return converged && changed == 0;
}

template <typename T, typename Device>
void TDPropPW<T, Device>::evolve(
    TDHamiltPW<T, Device> *hamilt,
    const typename GetTypeReal<T>::type *veff,
    const int &nveff,
    const TDHistoryPW<T, Device> &history,
    const elecstate::TDFieldManager &field,
    const unitcell::IonicState &sample,
    const unitcell::IonicState &right,
    psi::Psi<T, Device> *current,
    const int &totstep,
    const int &scf_iter,
    const bool &log_detail)
{
    prop_->evolve(hamilt, history, veff, nveff, field, sample, right, current, totstep, scf_iter, log_detail);
    if (!prop_->orth_at_endpoint())
    {
        orb_ops_.correct(current, totstep, scf_iter, log_detail);
    }
}

template class TDPropPW<std::complex<float>, base_device::DEVICE_CPU>;
template class TDPropPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class TDPropPW<std::complex<float>, base_device::DEVICE_GPU>;
template class TDPropPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace pw
