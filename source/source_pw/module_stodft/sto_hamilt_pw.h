#ifndef STO_HAMILT_PW_H
#define STO_HAMILT_PW_H

#include "source_pw/module_pwdft/hamilt_pw.h"

#include "sto_spectral_bounds.h"

template <typename T, typename Device = base_device::DEVICE_CPU>
class StoHamiltPW : public hamilt::HamiltPW<T, Device>
{
  public:
    using Real = typename GetTypeReal<T>::type;
    /**
     * @brief Construct a new StoHamiltPW object
     *
     * @param pot_in potential
     * @param wfc_basis pw basis for wave functions
     * @param p_kv k vectors
     * @param npol the length of wave function is npol * npwk_max
     * @param emin_in Emin of the Hamiltonian
     * @param emax_in Emax of the Hamiltonian
     */
    StoHamiltPW(elecstate::Potential* pot_in,
                ModulePW::PW_Basis_K* wfc_basis,
                K_Vectors* p_kv,
                pseudopot_cell_vnl* nlpp,
                const UnitCell* ucell,
                const int& npol,
                Real* emin_in,
                Real* emax_in);
    /**
     * @brief Destroy the StoHamiltPW object
     *
     */
    ~StoHamiltPW(){};

    /**
     * @brief Calculate \hat{H}|psi>
     *
     * @param psi_in input wave function
     * @param hpsi output wave function
     * @param nbands number of bands
     */
    void hPsi(const T* psi_in, T* hpsi, const int& nbands = 1);

    /**
     * @brief Calculate \hat{H}|psi> and normalize it
     *
     * @param psi_in input wave function
     * @param hpsi output wave function
     * @param nbands number of bands
     */
    void hPsi_norm(const T* psi_in, T* hpsi, const int& nbands = 1);

    /**
     * @brief Rigorous bounds of the nonlocal operator for k: |psi> -> V_NL|psi>.
     *
     * lambda_min(H) >= min V_eff + lo  and  lambda_max(H) <= ecutwfc + max V_eff + hi,
     * with [lo, hi] the extremes of V_NL inside the plane-wave space.  These are
     * exact extremes of a finite-rank operator, so the resulting interval contains
     * the spectrum whatever the SCF state, the start vectors or nche_sto are.
     */
    ModuleIO::NonlocalBounds nonlocal_bounds(const int ik) const;

    ModuleIO::NonlocalBounds spectral_bounds(const int ik) const;

    /// Rank in the pool distributing this Hamiltonian's plane-wave vectors.
    int pool_rank() const { return basis_context->poolrank; }
    int pool_size() const { return basis_context->poolnproc; }

    Real* emin = nullptr; ///< Emin of the Hamiltonian
    Real* emax = nullptr; ///< Emax of the Hamiltonian

  private:
    elecstate::Potential* potential_context = nullptr;
    ModulePW::PW_Basis_K* basis_context = nullptr;
    int npwk_max = 0;      ///< maximum number of plane waves
    int npol = 0;          ///< number of polarizations
    std::vector<int>& ngk; ///< number of G vectors
};

#endif
