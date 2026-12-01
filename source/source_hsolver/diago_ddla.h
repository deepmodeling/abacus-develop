#ifndef ABACUS_SOURCE_HSOLVER_DIAGO_DDLA_H
#define ABACUS_SOURCE_HSOLVER_DIAGO_DDLA_H

#ifdef __DDLA
#include "source_base/macros.h"
#include "source_base/matrix_block.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_psi/psi.h"

#include <cstddef>
#include <memory>
#include <vector>

namespace ModuleBase
{
class DdlaContext;
}

namespace hsolver
{

template <typename T>
class DiagoDdla;

//! Matrices of ks_solver ddla (kpar 1) that stay in the memory of the LibDDLA
//! handle (device memory for a GPU handle, host memory for a CPU handle)
//! between the solves of one ionic step, one set per k point: the upper
//! Cholesky factor U of S(k) = U^H U and the eigenvectors of the last solve,
//! from which the density matrix is formed. Per rank about
//! nks * (nlocal^2 + nlocal * nbands) / nproc elements.
//! The owner keeps it next to the handle. It must release it when S(k) may
//! change (a new Hamiltonian, i.e. every ionic step) and before the handle is
//! released or bound to another grid or backend.
template <typename T>
class DdlaResidency
{
  public:
    //! Free every matrix; the next solve factors each S(k) again.
    void release()
    {
        this->eigenvectors_.clear();
        this->factors_.clear();
    }

    //! Whether no matrix is kept.
    bool empty() const
    {
        return this->eigenvectors_.empty() && this->factors_.empty();
    }

    //! Eigenvectors of the k points 0, 1, ... solved since the last release,
    //! nlocal x nbands with the row and column blocks of H(k).
    const std::vector<ModuleBase::ddla_linalg::ResidentMatrix<T>>& eigenvectors() const
    {
        return this->eigenvectors_;
    }

  private:
    friend class DiagoDdla<T>;
    //! Upper Cholesky factor of S(k), null until k point ik is first solved.
    std::vector<std::unique_ptr<ModuleBase::ddla_linalg::ResidentMatrix<T>>> factors_;
    std::vector<ModuleBase::ddla_linalg::ResidentMatrix<T>> eigenvectors_;
};

//! Solves H(k) C = S(k) C diag(e) for the lowest nbands eigenpairs with the
//! distributed LibDDLA eigensolvers, on the CPU or the GPU of the bound handle.
//! H, S and the eigenvectors stay block-cyclic on the grid of the handle.
template <typename T>
class DiagoDdla
{
  private:
    using Real = typename GetTypeReal<T>::type;

  public:
    /// @param ddla_in LibDDLA handle bound to the process grid of H and S
    /// @param nlocal_in global dimension of the NAO Hamiltonian
    /// @param nbands_in number of lowest eigenpairs to compute
    DiagoDdla(const ModuleBase::DdlaContext& ddla_in, const int nlocal_in, const int nbands_in)
        : ddla(ddla_in), nlocal(nlocal_in), nbands(nbands_in)
    {
    }

    /// H and S keep their values. The lowest nbands S-orthonormal eigenvectors
    /// are written to psi in the row and column blocks of H, and the lowest
    /// nbands eigenvalues to eigenvalue_in. Runs phegvd, which factors S again.
    void diag(ModuleBase::MatrixBlock<T>& h_mat,
              ModuleBase::MatrixBlock<T>& s_mat,
              psi::Psi<T>& psi,
              Real* eigenvalue_in);

    /// diag() for k point ik with the matrices kept in resident: the first
    /// solve of ik after a release uploads S and factors it (ppotrf), every
    /// solve then reduces H with that factor (phegst), solves the standard
    /// problem (pheevd) and back-transforms the eigenvectors (ptrtrs). The
    /// eigenvectors stay in resident and are also copied to psi. s_mat is
    /// read only by the first solve of ik after a release.
    void diag(ModuleBase::MatrixBlock<T>& h_mat,
              ModuleBase::MatrixBlock<T>& s_mat,
              const int ik,
              DdlaResidency<T>& resident,
              psi::Psi<T>& psi,
              Real* eigenvalue_in);

  private:
    const ModuleBase::DdlaContext& ddla;
    const int nlocal;
    const int nbands;
};

} // namespace hsolver

#endif // __DDLA

#endif // ABACUS_SOURCE_HSOLVER_DIAGO_DDLA_H
