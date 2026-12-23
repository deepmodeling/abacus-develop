#ifndef HSOLVER_PT_CN_SOLVER_H
#define HSOLVER_PT_CN_SOLVER_H

#include "source_base/matrix.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_psi/psi.h"
#include "source_pw/module_rt/cn_batch_pw.h"
#include "source_pw/module_rt/pt_common.h"
#include "source_pw/module_rt/pt_precond.h"

namespace hsolver
{
//! Parallel transport Crank-Nicolson equations for scalar orbitals or spinors with given endpoint Hamiltonians.
template <typename T, typename Device>
class PTCNSolverPW
{
  public:
    //! Fix the band groups from the initial weighted occupations of the local k points.
    PTCNSolverPW(
        const ModulePW::PW_Basis_K &basis,
        const CNControls &ctrl,
        int npol,
        const ModuleBase::matrix &wg,
        const std::vector<int> &global_k,
        const diag_comm_info &comm,
        std::ostream &log);

    //! Save the known term and predict all orbitals for a new interval of length dt in Hartree atomic units.
    void predict(
        HSOperator<T, Device> &left,
        const psi::Psi<T, Device> &previous,
        double dt,
        psi::Psi<T, Device> *current);

    /** @brief Perform one correction in the original band order without endpoint orthonormalization.
     *  @param right Hamiltonian at the current right sample.
     *  @param vecpot Right vector potential in Hartree atomic units.
     *  @param step Zero-based evolution step.
     *  @param scf_iter One-based iteration including the predictor (first correction is 2).
     */
    void correct(
        HSOperator<T, Device> &right,
        const ModuleBase::Vector3<double> &vecpot,
        int step,
        int scf_iter,
        bool detailed_output,
        psi::Psi<T, Device> *current);

  private:
    const ModulePW::PW_Basis_K &basis_;
    const int npol_;
    const diag_comm_info comm_;
    CNBatchPW<T, Device> batch_;
    LinearAlgebra<T, Device> algebra_;
    std::vector<pt::Groups> groups_;
    std::vector<ct::Tensor> known_;
    std::vector<PTDirections> history_;
    std::complex<double> coeff_{0.0, 0.0};
    ct::Tensor hpsi_;
    ct::Tensor rhs_;
    ct::Tensor rotated_;
    ct::Tensor residual_;
    ct::Tensor seed_;
    ct::Tensor device_kinetic_;
    ct::Tensor host_kinetic_;
    ct::Tensor host_rotation_;
    ct::Tensor rotation_;
    PTShifts<Device> shifts_;
    PTSpace<T, Device> space_;

    void prepare_rhs(
        const ct::Tensor &energy,
        const OrbLayout &layout,
        int ik,
        const T *psi);
    const double *prep_kinetic(int ik, const OrbLayout &layout, const ModuleBase::Vector3<double> &vecpot);
    void solve_shifted(
        const HSOperator<T, Device> &op,
        const OrbLayout &layout,
        const T *psi,
        const ct::Tensor &energy,
        const double *diagonal,
        int ik,
        int step,
        int scf_iter,
        bool detailed_output);
};
} // namespace hsolver
#endif
