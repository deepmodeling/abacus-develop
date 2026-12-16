#ifndef EXX_HELPER_H
#define EXX_HELPER_H

#include "source_base/matrix.h"
#include "source_psi/psi.h"
#include "source_pw/module_pwdft/op_pw_exx.h"

#include <string>

//! Control PW exchange updates independently of Hamiltonian ownership.
template <typename T, typename Device>
class Exx_Helper
{
  public:
    //! Enable semilocal preconvergence only for the first ionic configuration.
    void init(const bool separate_loop) { preconverging_ = separate_loop; }

    //! Whether the initial semilocal SCF is still running.
    bool is_preconverging() const { return preconverging_; }

    //! Reset the outer-loop count for this ionic step and install the source for hybrid SCF.
    void before_scf(
        const psi::Psi<T, Device> &psi, const ModuleBase::matrix &wg, hamilt::OperatorEXXPW<T, Device> *op_exx);

    //! Update the exchange source and return true if SCF must restart at iteration one.
    //! The old exchange energy is in Ry before scaling by the hybrid fraction.
    //! Strict frames need a fresh exchange update and must fail on outer-loop exhaustion.
    bool iter_finish(
        const psi::Psi<T, Device> &psi,
        const ModuleBase::matrix &wg,
        const double old_exx,
        const int iter,
        const bool scf_converged,
        const bool separate_loop,
        const std::string &thr_type,
        const double ene_thr,
        const int hybrid_step,
        const bool require_exx_convergence,
        hamilt::OperatorEXXPW<T, Device> *op_exx);

  private:
    bool preconverging_ = false;
    int exx_iter_ = 0;
};

#endif // EXX_HELPER_H
