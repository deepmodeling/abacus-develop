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
    //! Start a new calculation with optional semilocal preconvergence.
    void init(const bool separate_loop)
    {
        semilocal_stage_ = separate_loop;
        exx_iter_ = 0;
    }

    //! Whether the initial semilocal SCF is still running.
    bool is_semilocal() const { return semilocal_stage_; }

    //! Install a source after wavefunction initialization when starting a hybrid SCF.
    void before_scf(
        const psi::Psi<T, Device> &psi, const ModuleBase::matrix &wg, hamilt::OperatorEXXPW<T, Device> *op_exx) const;

    //! Update the exchange source and return true if SCF must restart at iteration one.
    //! The old exchange energy is in Ry before scaling by the hybrid fraction.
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
        hamilt::OperatorEXXPW<T, Device> *op_exx);

  private:
    bool semilocal_stage_ = false;
    int exx_iter_ = 0;
};

#endif // EXX_HELPER_H
