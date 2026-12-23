#ifndef PW_TD_PROP_PW_H
#define PW_TD_PROP_PW_H
#include "source_base/matrix.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_pw/module_rt/td_hamilt_pw.h"
#include "source_pw/module_rt/td_history_pw.h"
#include "source_pw/module_rt/td_orbital_ops.h"

#include <iosfwd>
#include <memory>
#include <vector>

namespace pw
{
/** @brief Method-specific wavefunction map; density and acceptance stay above it. */
template <typename T, typename Device>
class PWProp
{
  public:
    virtual ~PWProp() = default;

    //! Defer orbital correction until the interval is accepted.
    virtual bool orth_at_endpoint() const { return false; }

    virtual double sample_time(double left, double right) const = 0;

    //! Leave the Hamiltonian bound to the right endpoint for band energies.
    virtual void evolve(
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
        bool log_detail) = 0;
};

/** @brief Sole PW propagation entry point, independent of the selected method. */
template <typename T, typename Device>
class TDPropPW
{
  private:
    const ModulePW::PW_Basis_K &basis_;
    const double qmax_;
    const int npol_;
    const int kpar_;
    const hsolver::diag_comm_info comm_;
    hsolver::TDOrbOps<T, Device> orb_ops_;
    std::unique_ptr<PWProp<T, Device>> prop_;

  public:
    //! Initialize orbital processing before the ground-state SCF.
    TDPropPW(
        const ModulePW::PW_Basis_K &basis,
        const Input_para &input,
        int npol,
        const std::vector<int> &global_k,
        const hsolver::diag_comm_info &comm,
        std::ostream &log);

    //! Construct the requested propagator once the initial occupations are known.
    void make_td_prop(
        const Input_para &input,
        const ModuleBase::matrix &wg,
        const std::vector<int> &global_k,
        std::ostream &log);

    //! Global bound on unshifted |G+k| for the initialized basis.
    double qmax() const { return qmax_; }

    double sample_time(double left, double right) const;

    hsolver::TDOrbOps<T, Device> &orbitals() { return orb_ops_; }

    //! Apply deferred orbital corrections and return whether the SCF density can be reused by all pools.
    bool accept_endpoint(
        psi::Psi<T, Device> *current,
        int totstep,
        int scf_iter,
        bool log_detail,
        bool converged);

    /** @brief Select endpoint operators before returning to density construction.
     * totstep is the global electronic-step index. scf_iter starts at 1 for the predictor of each trial.
     */
    void evolve(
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
        const bool &log_detail);
};
} // namespace pw
#endif
