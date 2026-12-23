#ifndef PW_PROP_CN_PW_H
#define PW_PROP_CN_PW_H
#include "source_pw/module_rt/cn_solver_pw.h"
#include "source_pw/module_rt/pt_cn_solver.h"
#include "source_pw/module_rt/td_prop_pw.h"

namespace pw
{
template <typename T, typename Device>
class CNPropPW final : public PWProp<T, Device>
{
  public:
    CNPropPW(
        const ModulePW::PW_Basis_K &basis,
        const hsolver::CNControls &cn_ctrl,
        int npol,
        const std::vector<int> &global_k,
        const hsolver::diag_comm_info &comm,
        std::ostream &log);
    double sample_time(double left, double right) const override { return left + 0.5 * (right - left); }
    void evolve(
        TDHamiltPW<T, Device> *hamilt,
        const TDHistoryPW<T, Device> &history,
        const typename GetTypeReal<T>::type *veff,
        int nveff,
        const elecstate::TDFieldManager &field,
        const unitcell::IonicState &sample,
        const unitcell::IonicState &right,
        psi::Psi<T, Device> *current,
        int totstep,
        int scf_iter,
        bool log_detail) override;

  private:
    hsolver::CNSolverPW<T, Device> solver_;
    ct::Tensor veff_mid_;
};

//! Endpoint PT-CN with density self-consistency and orthonormalization at acceptance.
template <typename T, typename Device>
class PTCNPropPW final : public PWProp<T, Device>
{
  private:
    hsolver::PTCNSolverPW<T, Device> solver_;

  public:
    PTCNPropPW(
        const ModulePW::PW_Basis_K &basis,
        const hsolver::CNControls &cn_ctrl,
        int npol,
        const ModuleBase::matrix &wg,
        const std::vector<int> &global_k,
        const hsolver::diag_comm_info &comm,
        std::ostream &log);
    bool orth_at_endpoint() const override { return true; }
    double sample_time(double left, double) const override { return left; }
    void evolve(
        TDHamiltPW<T, Device> *hamilt,
        const TDHistoryPW<T, Device> &history,
        const typename GetTypeReal<T>::type *veff,
        int nveff,
        const elecstate::TDFieldManager &field,
        const unitcell::IonicState &sample,
        const unitcell::IonicState &right,
        psi::Psi<T, Device> *current,
        int totstep,
        int scf_iter,
        bool log_detail) override;
};
} // namespace pw
#endif
