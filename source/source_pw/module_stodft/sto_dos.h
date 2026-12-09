#ifndef STO_DOS
#define STO_DOS
#include "source_base/math_chebyshev.h"
#include "source_estate/elecstate.h"
#include "source_pw/module_stodft/sto_hamilt_pw.h"
#include "source_pw/module_stodft/sto_che.h"
#include "source_pw/module_stodft/sto_func.h"
#include "source_pw/module_stodft/sto_wf.h"
#include <fstream>
#include <vector>

template <typename FPTYPE, typename Device>
class Sto_DOS
{
  public:
    Sto_DOS(ModulePW::PW_Basis_K* p_wfcpw_in,
            K_Vectors* p_kv_in,
            elecstate::ElecState* p_elec_in,
            psi::Psi<std::complex<double>>* p_psi_in,
            hamilt::Hamilt<std::complex<double>>* p_hamilt_in,
            StoChe<FPTYPE, Device>& stoche,
            Stochastic_WF<std::complex<double>, base_device::DEVICE_CPU>* p_stowf_in);
    ~Sto_DOS();

    /**
     * @brief decide the parameters for the DOS calculation
     *
     * @param dos_nche Number of Chebyshev orders
     * @param emin_sto Emin input for sdft
     * @param emax_sto Emax input for sdft
     * @param dos_setemin whether to set the minimum energy
     * @param dos_setemax whether to set the maximum energy
     * @param dos_emin_ev Emin input for DOS
     * @param dos_emax_ev Emax input for DOS
     * @param dos_scale dos_scale input for DOS
     * @param dos_sigma Gaussian broadening in eV
     * @param running_log destination for interval and DOS diagnostics
     */
    void decide_param(const int& dos_nche,
                      const double& emin_sto,
                      const double& emax_sto,
                      const bool& dos_setemin,
                      const bool& dos_setemax,
                      const double& dos_emin_ev,
                      const double& dos_emax_ev,
                      const double& dos_scale,
                      const double& dos_sigma,
                      std::ofstream& running_log);
    /**
     * @brief Calculate DOS using stochastic wavefunctions
     *
     * @param sigmain  sigma for the gaussian broadening
     * @param de       energy step
     * @param npart    number of parts to reduce the memory usage
     * @param out_dir  output directory (DOS/ when out_app_flag == 2)
     * @param istep    zero-based ionic step used by the mode-2 suffix
     * @param out_app_flag output layout mode: 0/1 fixed name, 2 adds g{step}
     * @param rank application rank selecting the output writer
     * @param running_log destination for interval and DOS diagnostics
     */
    void caldos(const double sigmain, const double de, const int npart,
                const std::string& out_dir, const int istep, const int out_app_flag,
                const int rank, std::ofstream& running_log);

  protected:
    double trace_moments(ModuleBase::Chebyshev<double>& che, std::vector<double>& spolyv, const int npart);
    void refresh_bounds();
    void update_window(const double dos_sigma);

    bool fixed_emin = false;                         ///< user-specified DOS grid endpoint
    bool fixed_emax = false;
    double window_scale = 0.0;                       ///< padding for an automatic DOS grid
    int nbands_ks = 0;                               ///< number of KS bands
    int nbands_sto = 0;                              ///< number of stochastic bands
    int dos_nche = 0;                                ///< number of Chebyshev orders for DOS
    bool under_resolved = false;                      ///< dos_nche is too small for range/dos_sigma
    double nche_needed = 0.0;                         ///< estimated orders needed for range/dos_sigma
    int method_sto = 1;                              ///< method for sDFT
    double emax = 0.0;                               ///< maximum energy
    double emin = 0.0;                               ///< minimum energy
    ModulePW::PW_Basis_K* p_wfcpw = nullptr;         ///< pointer to the plane wave basis
    K_Vectors* p_kv = nullptr;                       ///< pointer to the k vectors
    elecstate::ElecState* p_elec = nullptr;          ///< pointer to the electronic state
    psi::Psi<std::complex<double>>* p_psi = nullptr; ///< pointer to the wavefunction
    hamilt::Hamilt<std::complex<double>>* p_hamilt;  ///< pointer to the Hamiltonian

    Stochastic_WF<std::complex<double>, base_device::DEVICE_CPU>* p_stowf
        = nullptr;            ///< pointer to the stochastic wavefunctions
    Sto_Func<double> stofunc; ///< functions

    StoHamiltPW<std::complex<double>>* p_hamilt_sto = nullptr; ///< pointer to the Hamiltonian for sDFT
};

#endif // STO_DOS
