#ifndef ABACUS_SOURCE_LCAO_MODULE_RT_EVOLVE_PSI_DDLA_H
#define ABACUS_SOURCE_LCAO_MODULE_RT_EVOLVE_PSI_DDLA_H

#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_lcao/module_rt/band_energy.h"

#include <complex>
#include <cstddef>
#include <fstream>
#include <memory>

namespace ModuleBase
{
class DdlaContext;
}

namespace module_rt
{
//! A matrix that the TDDFT solver saves for the next electronic step.
enum class LaststepMatrix
{
    hamiltonian, ///< H_laststep
    overlap,     ///< S_laststep
    wavefunction ///< psi_laststep
};

/**
 * @brief One propagation step with a LibDDLA handle, and the matrices it keeps between steps
 *
 * evolve() runs one step of any td_propagator (0 Crank-Nicolson, 1 Taylor,
 * 2 ETRS, 3 solve_propagation) with every intermediate in the memory of the
 * handle, with the operations of the host LibDDLA path. Only psi, which host
 * consumers read, and the nband x nband band-overlap and band-energy matrices,
 * whose normalization and output run on the host, come back to the host.
 *
 * With a GPU handle the object also keeps, for every k-point, the GPU copies
 * of the last-step H, S and psi and of the newest H(t+dt), S(t+dt) and
 * psi(t+dt). A last-step copy is valid only while it is bitwise equal to the
 * host last-step matrix, so a step uploads a last-step matrix only when it is
 * not valid, and H(t+dt) or S(t+dt) only when it differs from the copies
 * already there (compared on the host with memcmp). With a CPU handle the
 * step borrows the host matrices and nothing is kept.
 *
 * The owner keeps the copies consistent with the host arrays:
 * - commit() before each write of a host last-step matrix of a k-point;
 * - invalidate_laststep() after any other change of the host last-step arrays;
 * - release() before the LibDDLA context is released or bound to another grid.
 */
class ResidentPropagation
{
  public:
    ResidentPropagation();
    ~ResidentPropagation();
    ResidentPropagation(const ResidentPropagation&) = delete;
    ResidentPropagation& operator=(const ResidentPropagation&) = delete;

    /**
     *  @brief evolve psi of k-point ik by one step (see evolve_psi)
     *
     * @param[in] ik index of the k-point in this object
     * @param[in] propagator td_propagator: 0, 1, 2 or 3
     * @param[in] ddla LibDDLA context bound to pv's process grid
     * @param[in] td_dt time step in fs
     * @param[in] h_mat H(t+dt)
     * @param[in] s_mat S(t+dt)
     * @param[in] psi_k_laststep psi(t)
     * @param[in] H_laststep H(t)
     * @param[in] S_laststep S(t)
     * @param[in] P_k moving-gauge matrix added to H(t+dt/2) by propagator 3, or nullptr
     * @param[out] psi_k psi(t+dt)
     * @param[out] ekb band energies
     */
    void evolve(const int ik,
                const int propagator,
                const int nband,
                const int nlocal,
                const Parallel_Blkcyclic& matrix_layout,
                                 const Parallel_Blkcyclic& wfc_layout,
                                 const Parallel_Blkcyclic& mo_repr_layout,
                const ModuleBase::DdlaContext& ddla,
                const double td_dt,
                const std::complex<double>* h_mat,
                const std::complex<double>* s_mat,
                const std::complex<double>* psi_k_laststep,
                const std::complex<double>* H_laststep,
                const std::complex<double>* S_laststep,
                const std::complex<double>* P_k,
                std::complex<double>* psi_k,
                double* ekb,
                std::ofstream& ofs_running,
                const EijOutputInfo& output_info);

    /**
     *  @brief keep the copy of a host last-step matrix that is about to be overwritten
     *
     * Call before the host last-step matrix `which` of k-point ik is
     * overwritten with value. The copy stays valid when value equals
     * old_value, the current host content, or becomes the copy of the newest
     * matrix of this k-point when value equals it bitwise; otherwise the next
     * step uploads it.
     *
     * @param[in] value new content, local block of the matrix's layout
     * @param[in] old_value current content of the host last-step matrix
     */
    void commit(const int ik,
                const LaststepMatrix which,
                const std::complex<double>* value,
                const std::complex<double>* old_value);

    //! The host last-step arrays changed outside a step: upload them again when needed.
    void invalidate_laststep();

    //! Free every kept matrix while the context is still bound to its grid.
    void release();

    /**
     *  @brief the newest psi(t+dt) of k-point ik in the GPU handle's memory
     *
     * Returns the backend pointer of the psi that the last evolve() of ik
     * wrote, when it is still bitwise equal to host_psi (local block of
     * wfc_layout.desc()); nullptr otherwise (CPU handle, no step yet, or host psi
     * changed since). The pointer stays valid until the next evolve() of ik,
     * commit() of its wavefunction, or release().
     */
    const std::complex<double>* wavefunction(const int ik, const std::complex<double>* host_psi) const;

    //! Host-to-handle copies made by evolve() with a GPU handle.
    std::size_t uploads() const;

    //! Handle-to-host copies made by evolve() with a GPU handle.
    std::size_t downloads() const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace module_rt

#endif // ABACUS_SOURCE_LCAO_MODULE_RT_EVOLVE_PSI_DDLA_H
