#ifndef STOELECOND_H
#define STOELECOND_H

#include "source_hamilt/hamilt.h"
#include "source_pw/module_pwdft/elecond.h"
#include "source_pw/module_stodft/sto_hsolver_pw.h"
#include "source_pw/module_stodft/sto_wf.h"

template <typename FPTYPE, typename Device>
class Sto_EleCond : protected EleCond<FPTYPE, Device>
{
  public:
#ifdef __FLOAT_FFTW
    using lowTYPE = float; // Here we use float to accelerate the calculation, which is enough for the accuracy
#else
    using lowTYPE = double;
#endif
    using lcomplex = std::complex<lowTYPE>;
#ifdef __DSP
    using resmem_lcomplex_op = base_device::memory::resize_memory_op_mt<std::complex<lowTYPE>, Device>;
    using delmem_lcomplex_op = base_device::memory::delete_memory_op_mt<std::complex<lowTYPE>, Device>;
#else
    using resmem_lcomplex_op = base_device::memory::resize_memory_op<std::complex<lowTYPE>, Device>;
    using delmem_lcomplex_op = base_device::memory::delete_memory_op<std::complex<lowTYPE>, Device>;
#endif
    using cpymem_lcomplex_op = base_device::memory::synchronize_memory_op<std::complex<lowTYPE>, Device, Device>;
    using castmem_lcomplex_op = base_device::memory::cast_memory_op<std::complex<lowTYPE>, std::complex<FPTYPE>, Device, Device>;
    using cpymem_complex_op = base_device::memory::synchronize_memory_op<std::complex<FPTYPE>, Device, Device>;
  public:
    Sto_EleCond(UnitCell* p_ucell_in,
                K_Vectors* p_kv_in,
                elecstate::ElecState* p_elec_in,
                ModulePW::PW_Basis_K* p_wfcpw_in,
                psi::Psi<std::complex<FPTYPE>, Device>* p_psi_in,
                pseudopot_cell_vnl* p_ppcell_in,
                hamilt::Hamilt<std::complex<FPTYPE>, Device>* p_hamilt_in,
                StoChe<FPTYPE, Device>& stoche,
                Stochastic_WF<std::complex<FPTYPE>, Device>* p_stowf_in);
    ~Sto_EleCond(){
        delete hamilt_sto_;
    };
    /**
     * @brief Set the N order of Chebyshev expansion for conductivities
     *        It will change class member : fd_nche, cond_nche
     *
     * @param dt t step
     * @param nbatch number of t batch
     * @param cond_thr threshold of errors for conductivities
     * @param fd_nche  N order of Chebyshev for Fermi-Dirac function
     * @param try_emin trial Emin
     * @param try_emax trial Emax
     * @param out_dir output directory for the Chebycoef report
     * @param log running log for spectral-interval diagnostics
     * @param rank MPI rank; only rank 0 writes the Chebycoef report
     *
     */
    void decide_nche(const FPTYPE dt, const FPTYPE cond_thr, const int& fd_nche, FPTYPE try_emin, FPTYPE try_emax, const std::string& out_dir, const int rank, std::ostream& log);
    /**
     * @brief calculate Stochastic Kubo-Greenwood
     *
     * @param fwhmin FWHM
     * @param smear_type 1: Gaussian, 2: Lorentzian
     * @param wcut cutoff omega
     * @param dw_in omega step
     * @param dt_in t step
     * @param nonlocal whether to include the nonlocal potential corrections for velocity operator
     * @param nbatch t step batch
     * @param npart_sto number stochastic wavefunctions parts to evalution simultaneously
     */
    void sKG(const int& smear_type,
             const double& fwhmin,
             const double& wcut,
             const double& dw_in,
             const double& dt_in,
             const bool& nonlocal,
             const int& npart_sto);

  protected:
    int nbands_ks = 0;    ///< number of KS bands
    int nbands_sto = 0;   ///< number of stochastic bands
    int cond_nche = 0;    ///< number of Chebyshev orders for conductivities
    int fd_nche = 0;      ///< number of Chebyshev orders for Fermi-Dirac function
    int cond_dtbatch = 0; ///< number of time steps in a batch
    hamilt::Hamilt<std::complex<FPTYPE>, Device>* p_hamilt = nullptr; ///< pointer to the Hamiltonian
    Stochastic_WF<std::complex<FPTYPE>, Device>* p_stowf = nullptr;   ///< pointer to the stochastic wavefunctions
    double emax_analytic = 0.0; ///< analytic upper bound of H (ecutwfc + V_max)
    Sto_Func<FPTYPE> stofunc;                                         ///< functions

    StoHamiltPW<std::complex<FPTYPE>, Device>* p_hamilt_sto = nullptr; ///< pointer to the Hamiltonian for sDFT
    StoHamiltPW<std::complex<lowTYPE>, Device>* hamilt_sto_ = nullptr; ///< pointer to the Hamiltonian for sDFT
    lowTYPE low_emin_ = 0;                                                      ///< Emin of the Hamiltonian for sDFT
    lowTYPE low_emax_ = 0;                                                      ///< Emax of the Hamiltonian for sDFT
  protected:
    /**
     * @brief calculate Jmatrix  <leftv|J|rightv>
     *
     */
    void cal_jmatrix(StoHamiltPW<std::complex<lowTYPE>, Device>* hamilt,
                     const psi::Psi<std::complex<lowTYPE>, Device>& kspsi_all,
                     const psi::Psi<std::complex<lowTYPE>, Device>& vkspsi,
                     const double* en,
                     const double* en_all,
                     std::complex<FPTYPE>* leftfact,
                     std::complex<FPTYPE>* rightfact,
                     psi::Psi<std::complex<lowTYPE>, Device>& leftchi,
                     psi::Psi<std::complex<lowTYPE>, Device>& rightchi,
                     psi::Psi<std::complex<lowTYPE>, Device>& left_hchi,
                     psi::Psi<std::complex<lowTYPE>, Device>& right_hchi,
                     psi::Psi<std::complex<lowTYPE>, Device>& batch_vchi,
                     psi::Psi<std::complex<lowTYPE>, Device>& batch_vhchi,
#ifdef __MPI
                     psi::Psi<std::complex<lowTYPE>, Device>& chi_all,
                     psi::Psi<std::complex<lowTYPE>, Device>& hchi_all,
                     void* gatherinfo_ks,
                     void* gatherinfo_sto,
#endif
                     const int& bsize_psi,
                     std::complex<lowTYPE>* j1,
                     std::complex<lowTYPE>* j2,
                     std::complex<lowTYPE>* tmpj,
                     hamilt::Velocity<lowTYPE, Device>& velop,
                     const int& ik,
                     const std::complex<lowTYPE>& factor,
                     const int bandinfo[6]);
};
#endif // STOELECOND_H
