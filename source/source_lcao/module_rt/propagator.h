/**
 * @file propagator.h
 * @brief compute propagtor to evolve the wave function
 *  This file originally belonged to file LCAO_evolve.cpp
 */
#ifndef PROPAGATOR_H
#define PROPAGATOR_H

#include "source_base/constants.h"
#include "source_base/module_container/ATen/core/tensor.h" // ct::Tensor
#include "source_lcao/module_rt/kernels/cublasmp_context.h"

#include <complex>

class Parallel_Blkcyclic; // Defined in source/source_base/parallel_blkcyc.h

namespace ModuleBase
{
class DdlaContext;
#ifdef __MPI
namespace ddla_linalg
{
template <typename T>
class ResidentMatrix;
}
#endif
}

namespace module_rt
{
//--------------------------------- Utility function ---------------------------------//
#ifdef __MPI
inline int globalIndex(int localindex, int nblk, int nprocs, int myproc)
{
    int iblock, gIndex;
    iblock = localindex / nblk;
    gIndex = (iblock * nprocs + myproc) * nblk + localindex % nblk;
    return gIndex;
}
#endif // __MPI

//--------------------------------- Utility function ---------------------------------//

class Propagator
{
  public:
    Propagator(int ptype, const Parallel_Blkcyclic& layout, const double& dt)
        : ptype(ptype), dt(dt / ModuleBase::AU_to_FS), layout_(layout)
    {
    }
    ~Propagator();

#ifdef __MPI
    /**
     *  @brief compute propagator
     *
     * @param[in] nlocal number of orbitals
     * @param[in] Stmp overlap matrix
     * @param[in] Htmp H(t+dt/2) or H(t+dt)
     * @param[in] H_laststep H(t)
     * @param[in] print_matirx print internal matrix or not
     * @param[out] U_operator operator of propagator
     */
    void compute_propagator(const int nlocal,
                            const std::complex<double>* Stmp,
                            const std::complex<double>* Htmp,
                            const std::complex<double>* H_laststep,
                            std::complex<double>* U_operator,
                            std::ofstream& ofs_running,
                            const int print_matrix) const;

    /**
     *  @brief compute propagator with LibDDLA on the grid bound to ddla
     *
     * Supports Crank-Nicolson (ptype 0), 4th-order Taylor (1) and ETRS (2).
     *
     * @param[in] nlocal number of orbitals
     * @param[in] Stmp overlap matrix
     * @param[in] Htmp H(t+dt/2) or H(t+dt)
     * @param[in] H_laststep H(t), used by ETRS
     * @param[in] ddla LibDDLA handle bound to ParaV's process grid
     * @param[in] print_matirx print internal matrix or not
     * @param[out] U_operator operator of propagator
     */
    void compute_propagator_ddla(const int nlocal,
                                 const std::complex<double>* Stmp,
                                 const std::complex<double>* Htmp,
                                 const std::complex<double>* H_laststep,
                                 std::complex<double>* U_operator,
                                 const ModuleBase::DdlaContext& ddla,
                                 std::ofstream& ofs_running,
                                 const int print_matrix) const;

    /**
     *  @brief compute the propagator from matrices in the memory of a LibDDLA handle
     *
     * Same operations as compute_propagator_ddla without any host transfer:
     * Crank-Nicolson (ptype 0) solves (S + i*dt/4*H) U = (S - i*dt/4*H) with
     * one LU factorization, Taylor (1) and ETRS (2) solve S X = -i*dt*c*H with
     * one LU factorization of S and sum the series in place.
     *
     * @param[in] overlap S, layout ParaV->para_2d()
     * @param[in] hamiltonian H(t+dt/2) or H(t+dt)
     * @param[in] previous_hamiltonian H(t), read by ETRS only
     * @param[out] U_operator operator of propagator, same layout and context
     */
    void compute_propagator_resident(const ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>>& overlap,
                                     const ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>>& hamiltonian,
                                     const ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>>* previous_hamiltonian,
                                     ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>>& U_operator) const;
    template <typename Device>
    void compute_propagator_tensor(const int nlocal,
                                   const ct::Tensor& Stmp,
                                   const ct::Tensor& Htmp,
                                   const ct::Tensor& H_laststep,
                                   ct::Tensor& U_operator,
                                   std::ofstream& ofs_running,
                                   const int print_matrix,
                                   const bool use_lapack,
                                   CublasMpResources& cublas_res) const;
#endif // __MPI

  private:
    int ptype; // type of propagator
    double dt; // time step
    const Parallel_Blkcyclic& layout_; // non-owning block-cyclic layout

#ifdef __MPI

    /**
     *  @brief compute propagator of method Crank-Nicolson
     *
     * @param[in] nlocal number of orbitals
     * @param[in] Stmp overlap matrix
     * @param[in] Htmp H(t+dt/2) or H(t+dt)
     * @param[in] print_matirx print internal matrix or not
     * @param[out] U_operator operator of propagator
     */
    void compute_propagator_cn2(const int nlocal,
                                const std::complex<double>* Stmp,
                                const std::complex<double>* Htmp,
                                std::complex<double>* U_operator,
                                std::ofstream& ofs_running,
                                const int print_matrix) const;

    void compute_propagator_cn2_tensor(const int nlocal,
                                       const ct::Tensor& Stmp,
                                       const ct::Tensor& Htmp,
                                       ct::Tensor& U_operator,
                                       std::ofstream& ofs_running,
                                       const int print_matrix,
                                       CublasMpResources& cublas_res) const;

    template <typename Device>
    void compute_propagator_cn2_tensor_lapack(const int nlocal,
                                              const ct::Tensor& Stmp,
                                              const ct::Tensor& Htmp,
                                              ct::Tensor& U_operator,
                                              std::ofstream& ofs_running,
                                              const int print_matrix) const;

    /**
     *  @brief compute the Crank-Nicolson propagator with LibDDLA
     *
     * Same result as compute_propagator_cn2, but U is obtained from one
     * distributed LU solve (S + i*dt/4*H) U = (S - i*dt/4*H) instead of an
     * explicit inverse followed by a matrix product.
     */
    void compute_propagator_cn2_ddla(const int nlocal,
                                     const std::complex<double>* Stmp,
                                     const std::complex<double>* Htmp,
                                     std::complex<double>* U_operator,
                                     const ModuleBase::DdlaContext& ddla,
                                     std::ofstream& ofs_running,
                                     const int print_matrix) const;
    /**
     *  @brief compute propagator of method 4th Taylor
     *
     * @param[in] nlocal number of orbitals
     * @param[in] Stmp overlap matrix
     * @param[in] Htmp H(t+dt/2) or H(t+dt)
     * @param[in] print_matirx print internal matrix or not
     * @param[in] tag a parametre different for 4th Taylor and ETRS
     * @param[in] ddla LibDDLA context, or nullptr for ScaLAPACK
     * @param[out] U_operator operator of propagator
     */
    void compute_propagator_taylor(const int nlocal,
                                   const std::complex<double>* Stmp,
                                   const std::complex<double>* Htmp,
                                   std::complex<double>* U_operator,
                                   std::ofstream& ofs_running,
                                   const int print_matrix,
                                   const int tag,
                                   const ModuleBase::DdlaContext* ddla) const;

    /**
     *  @brief compute propagator of method ETRS
     *
     * @param[in] nlocal number of orbitals
     * @param[in] Stmp overlap matrix
     * @param[in] Htmp H(t+dt/2) or H(t+dt)
     * @param[in] H_laststep H(t)
     * @param[in] print_matirx print internal matrix or not
     * @param[in] ddla LibDDLA context, or nullptr for ScaLAPACK
     * @param[out] U_operator operator of propagator
     */
    void compute_propagator_etrs(const int nlocal,
                                 const std::complex<double>* Stmp,
                                 const std::complex<double>* Htmp,
                                 const std::complex<double>* H_laststep,
                                 std::complex<double>* U_operator,
                                 std::ofstream& ofs_running,
                                 const int print_matrix,
                                 const ModuleBase::DdlaContext* ddla) const;
#endif // __MPI
};
} // namespace module_rt

#endif
