#ifndef STO_ITER_H
#define STO_ITER_H
#include <ostream>
#include "source_base/math_chebyshev.h"
#include "source_estate/elecstate_pw.h"
#include "source_hamilt/hamilt.h"
#include "source_pw/module_stodft/sto_hamilt_pw.h"
#include "source_psi/psi.h"
#include "sto_che.h"
#include "sto_func.h"
#include "sto_wf.h"

//----------------------------------------------
// Solve for the new electron density and iterate
// until SCF loop converges (mu, epsilon, rho)
// mu: chemical potential
// epsilon: eigenvalues
// rho: charge density
//----------------------------------------------

template <typename T, typename Device = base_device::DEVICE_CPU>
class Stochastic_Iter
{
  private:
    using Real = typename GetTypeReal<T>::type;
  public:
    // constructor and deconstructor
    Stochastic_Iter();
    ~Stochastic_Iter();

    /**
     * @brief init for iteration process of SDFT
     *
     * @param method_in 1: slow   2: fast but cost much memories
     * @param pkv_in K_Vectors
     * @param wfc_basis wfc pw basis
     * @param stowf stochastic wave function
     * @param stoche Chebyshev expansion for sDFT
     * @param p_hamilt_sto hamiltonian for sDFT
     *
     */
    void init(K_Vectors* pkv_in,
              ModulePW::PW_Basis_K* wfc_basis,
              Stochastic_WF<T, Device>& stowf,
              StoChe<Real, Device>& stoche,
              StoHamiltPW<T, Device>* p_hamilt_sto);

    /**
     * @brief sum demet and eband energies for each k point and each band
     *
     * @param stowf stochastic wave function
     * @param pes elecstate
     * @param pHamilt hamiltonian
     * @param wfc_basis wfc pw basis
     */
    void sum_stoeband(Stochastic_WF<T, Device>& stowf,
                     elecstate::ElecStatePW<T, Device>* pes,
                     hamilt::Hamilt<T, Device>* pHamilt,
                     ModulePW::PW_Basis_K* wfc_basis);

    /**
     * @brief calculate the density
     *
     * @param ucell reference to unit cell
     * @param stowf stochastic wave function
     * @param pes elecstate
     * @param wfc_basis wfc pw basis
     */
    void cal_storho(const UnitCell& ucell,
                    Stochastic_WF<T, Device>& stowf,
                    elecstate::ElecStatePW<T, Device>* pes,
                    ModulePW::PW_Basis_K* wfc_basis);

    /**
     * @brief calculate total number of electrons
     *
     * @param pes elecstate
     * @return double
     */
    double calne(elecstate::ElecState* pes);

    /**
     * @brief solve ne(mu) = ne_target and get chemical potential mu
     *
     * @param iter scf iteration index
     * @param pes elecstate
     */
    void itermu(const int iter, elecstate::ElecState* pes);

    /**
     * @brief orthogonalize stochastic wave functions with KS wave functions
     *
     * @param ik k point index
     * @param psi KS wave functions
     * @param stowf stochastic wave functions
     */
    void orthog(const int& ik, psi::Psi<T, Device>& psi, Stochastic_WF<T, Device>& stowf);

    /**
     * @brief check emax and emin
     *
     * @param ik k point index
     * @param istep ion step index
     * @param iter scf iteration index
     * @param stowf stochastic wave functions
     */
    void checkemm(const int& ik, const int istep, const int iter, Stochastic_WF<T, Device>& stowf,
                  const double smearing_sigma, std::ostream& log);

    /**
     * @brief check precision of Chebyshev expansion
     *
     * @param ref reference value
     * @param thr threshold
     * @param info information
     */
    void check_precision(const double ref, const double thr, const std::string info);

    ModuleBase::Chebyshev<double, Device>* p_che = nullptr;

    double emin_analytic = 0.0; ///< analytic lower bound of H (min V_eff), set by the esolver
    double emax_analytic = 0.0; ///< analytic upper bound of H (ecutwfc + V_max), set by the esolver
    const elecstate::ElecState* p_elec_ctx = nullptr; ///< eigenvalues of the deterministic bands, set by the solver
    double ritz_min_prev = 0.0; ///< raw lower Ritz value of the previous range check
    double ritz_max_prev = 0.0; ///< raw upper Ritz value of the previous range check
    int range_checks = 0;       ///< number of completed range checks

    Sto_Func<double> stofunc;
    StoHamiltPW<T, Device>* p_hamilt_sto = nullptr;

    double ne_rel_error = 0.0; ///< last-term truncation indicator, not an electron-number residual
    double polynomial_growth() const;
    double mu0 = 0.0; // chemical potential; unit in Ry
    bool change = false;
    double targetne=0.0;
    Real* spolyv = nullptr;     //[Device] coefficients of Chebyshev expansion
    Real* spolyv_cpu = nullptr; //[CPU] coefficients of Chebyshev expansion

  public:
    int* nchip = nullptr;
    bool check = false;
    double th_ne=0.0;
    double KS_ne=0.0;

  public:
    int method; // different methods 1: slow, less memory  2: fast, more memory
    // cal shchi = \sqrt{f(\hat{H})}|\chi>
    void calHsqrtchi(Stochastic_WF<T, Device>& stowf);
    // cal Pn = \sum_\chi <\chi|Tn(\hat{h})|\chi>
    void calPn(const int& ik, Stochastic_WF<T, Device>& stowf);
    // cal Tnchi = \sum_n C_n*T_n(\hat{h})|\chi>
    void calTnchi_ik(const int& ik, Stochastic_WF<T, Device>& stowf);

  private:
    K_Vectors* pkv=nullptr;
    /**
     * @brief return cpu dot result
     * @param x [Device]
     * @param y [Device]
     * @param result [CPU] dot result
     */
    void dot(const int& n, const Real* x, const int& incx, const Real* y, const int& incy,  Real& result);
  private:
    const Device* ctx = {};
    const base_device::DEVICE_CPU* cpu_ctx = {};
    using ct_Device = typename container::PsiToContainer<Device>::type;
#ifdef __DSP
    using setmem_var_op = base_device::memory::set_memory_op_mt<Real, Device>;
    using resmem_var_op = base_device::memory::resize_memory_op_mt<Real, Device>;
    using delmem_var_op = base_device::memory::delete_memory_op_mt<Real, Device>;
    using resmem_complex_op = base_device::memory::resize_memory_op_mt<T, Device>;
    using delmem_complex_op = base_device::memory::delete_memory_op_mt<T, Device>;
#else
    using setmem_var_op = base_device::memory::set_memory_op<Real, Device>;
    using resmem_var_op = base_device::memory::resize_memory_op<Real, Device>;
    using delmem_var_op = base_device::memory::delete_memory_op<Real, Device>;
    using resmem_complex_op = base_device::memory::resize_memory_op<T, Device>;
    using delmem_complex_op = base_device::memory::delete_memory_op<T, Device>;
#endif
    using syncmem_var_h2d_op = base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>;
    using syncmem_var_d2h_op = base_device::memory::synchronize_memory_op<Real, base_device::DEVICE_CPU, Device>;
    using cpymem_complex_op = base_device::memory::synchronize_memory_op<T, Device, Device>;
    using castmem_d2z_op = base_device::memory::cast_memory_op<T, Real, Device, Device>;
    using castmem_var_d2h_op = base_device::memory::cast_memory_op<double, Real, base_device::DEVICE_CPU, Device>;
    using gemv_op = ModuleBase::gemv_op<T, Device>;
};

#endif // Eelectrons_Iter
