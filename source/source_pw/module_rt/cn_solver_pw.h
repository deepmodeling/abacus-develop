#ifndef HSOLVER_CN_SOLVER_PW_H
#define HSOLVER_CN_SOLVER_PW_H

#include "source_basis/module_pw/pw_basis_k.h"
#include "source_hsolver/hs_operator.h"
#include "source_hsolver/module_linalg/cn_subspace.h"
#include "source_hsolver/module_linalg/linear_low_rank.h"
#include "source_psi/psi.h"
#include "source_pw/module_rt/cn_batch_pw.h"

#include <iosfwd>
#include <vector>

namespace hsolver
{

/** @brief PW Crank-Nicolson numerical solves with fixed previous-step orbitals. */
template <typename T, typename Device>
class CNSolverPW
{
  public:
    /** @brief Configure propagation with explicit numerical controls and orbital layout. */
    CNSolverPW(
        const ModulePW::PW_Basis_K &basis,
        const CNControls &cn_ctrl,
        int npol,
        const std::vector<int> &global_k,
        const diag_comm_info &comm,
        std::ostream &log);

    /** @brief Invalidate basis-dependent history and restart independent residual checks without releasing buffers.
     *  Call on every rank in the pool after changing the basis or its distribution, including
     *  G-vector ordering or k-point changes that preserve array sizes. Ordinary Hamiltonian
     *  updates and ionic motion at fixed basis do not require this notification.
     */
    void invalidate_basis();
    /** @brief Propagate from the fixed previous step, retaining the current iterate as the initial guess.
     *  @param dt Electronic time step in Hartree atomic units.
     *  @param momentum_shift Propagation vector potential in Hartree atomic units (inverse Bohr).
     *  @param istep Electronic propagation step, increasing across electronic substeps within an MD step.
     *  @param iter SCF iteration within this electronic step.
     */
    void solve(
        HSOperator<T, Device> &op,
        const psi::Psi<T, Device> &previous,
        psi::Psi<T, Device> *current,
        const double dt,
        const ModuleBase::Vector3<double> &momentum_shift,
        const int istep,
        const int iter,
        const bool detailed_output);

  private:
    using Real = typename GetTypeReal<T>::type;
    struct SequenceState
    {
        double dt = -1.0;
        int step = -1;
        int iteration = -1;
        int ld = -1;
        int bands = -1;
    };
    const ModulePW::PW_Basis_K &basis_;
    const int npol_;
    CNBatchPW<T, Device> batch_;
    ct::Tensor clean_;
    LinearAlgebra<T, Device> algebra_;
    CNSubspace<T, Device> projection_;
    std::vector<LinearResponse<T, Device>> responses_;
    SequenceState sequence_;
    ct::Tensor rhs_;
    ct::Tensor inverse_kinetic_;
    ct::Tensor response_workspace_;
    ct::Tensor correction_workspace_;

    bool tracks_state() const;
    void prepare_sequence(
        int nk,
        int ld,
        int bands,
        double dt,
        int step,
        int iteration);
    void solve_kpoint(
        const ShiftedHOperator<T, Device> &op,
        const T *previous,
        T *current,
        int ik,
        int step,
        int iteration,
        bool detailed_output);
    void prepare_buffers(const int nbands, const int nbasis);
    void update_precond(
        const int ik,
        const int dim,
        const T coefficient,
        const ModuleBase::Vector3<double> &momentum_shift);
};

} // namespace hsolver
#endif
