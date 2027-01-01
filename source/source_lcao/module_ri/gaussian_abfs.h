//=======================
// AUTHOR : jiyy
// DATE :   2024-02-27
//=======================

#ifndef GAUSSIAN_ABFS_H
#define GAUSSIAN_ABFS_H

#include "source_basis/module_ao/orb_atomic_lm.h"
//#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/klist.h"

#include <RI/global/Tensor.h>
#include <array>
#include <map>
#include <vector>

class Gaussian_Abfs
{
/**
     * @brief Calculating bare Coulomb integrals in reciprocal space, using Gaussians.
    */


/* Gaussian integral
 (f_{l_am_a}|f_{l_bm_b})=\sum_{LM}A_{LM}\sum_{\bfG}\largebra{k^{l_a+l_b-L}G_{LM}(\bfk)\tilde{v}(\bfk)e^{-\ci\bfk\cdot\tau}}\Bigg|_{\bfk=\bfq-\bfG}
  
  A_{LM}=\ci^{(l_a-l_b)}\tilde{N}_{l_a}^*\tilde{N}_{l_b}C^{LM}_{l_am_al_bm_b}
  
  G_{LM}(\bfk)=k^Le^{-\frac{k^2}{\gamma}}\tilde{Y}_{L}^{M}(\hat{\bfk})

  N_l=\frac{\gamma^{l+3/2}}{\sqrt{\pi/2}(2l-1)!!}

  \tilde{N}_l=\frac{N_l}{\gamma^{l+3/2}}=\frac{1}{\sqrt{\pi/2}(2l-1)!!}

  C^{LM}_{lm,l'm'}： Gaunt coefficient
*/
  public:
    void init(const UnitCell& ucell,
              const int& Lmax,
              const std::vector<ModuleBase::Vector3<double>>& kvec_c,
              const ModuleBase::Matrix3& G,
              const double& lambda);
    /// Only the in-plane reciprocal bounds are needed for a slab. Setting
    /// this avoids the three-dimensional qG, check_gamma and ylm tables.
    void set_slab_only(const bool value);

    RI::Tensor<std::complex<double>> get_Vq(const int& lp_max,
                                            const int& lq_max, // Maximum L for which to calculate interaction.
                                            const size_t& ik,
                                            const double& chi, // Singularity corrected value at q=0.
                                            const ModuleBase::Vector3<double>& tau,
                                            const ModuleBase::realArray& gaunt);

    /* The long-range part for a slab that is periodic in the x-y plane only.
       The Coulomb kernel is
           v(q_parallel, z) = 2 pi exp(-q_parallel |z|) / q_parallel,
       and the sum runs over the reciprocal vectors of the plane. chi2d is the
       correction of the singularity at q_parallel = 0. The non-periodic
       direction must be z. */
    RI::Tensor<std::complex<double>> get_vq_2d(const int& lp_max,
                                               const int& lq_max,
                                               const size_t& ik,
                                               const double& chi2d,
                                               const ModuleBase::Vector3<double>& tau,
                                               const ModuleBase::realArray& gaunt);

    std::array<RI::Tensor<std::complex<double>>, 3> get_dVq(
        const int& lp_max,
        const int& lq_max, // Maximum L for which to calculate interaction.
        const size_t& ik,
        const double& chi, // Singularity corrected value at q=0.
        const ModuleBase::Vector3<double>& tau,
        const ModuleBase::realArray& gaunt);

    /*
Calculate the lattice sum over a Gaussian:
  S(k) := \sum_G |k+G|^{power+L} \exp(-lambda*|k+G|^2) Y_{LM}(k+G) * \exp(i(k+G)\tau) 
 d_S(k) := S(k) * i * (k+G)
*/
    std::vector<std::complex<double>> get_lattice_sum(
        const double& tpiba,
        const size_t& ik,
        const double& power, // Will be 0. for straight GTOs and -2. for Coulomb
                             // interaction
        const double& exponent,
        const bool& exclude_Gamma, // The R==0. can be excluded by this flag.
        const int& lmax,           // Maximum angular momentum the sum is needed for.
        const ModuleBase::Vector3<double>& tau);

    std::vector<std::array<std::complex<double>, 3>> get_d_lattice_sum(
        const double& tpiba,
        const size_t& ik,
        const double& power, // Will be 0. for straight GTOs and -2. for Coulomb
                             // interaction
        const double& exponent,
        const bool& exclude_Gamma, // The R==0. can be excluded by this flag.
        const int& lmax,           // Maximum angular momentum the sum is needed for.
        const ModuleBase::Vector3<double>& tau);

    using Strain = std::array<std::array<double, 3>, 3>;
    /// Derivatives with respect to strain(a,b) at fixed fractional positions and k.
    std::array<RI::Tensor<std::complex<double>>, 3> strain_Vq(
        int lp, int lq, size_t ik, double chi, const Strain& dchi, size_t b,
        const ModuleBase::Vector3<double>& tau, const ModuleBase::realArray& gaunt);

    /// Derivative of the nonzero reciprocal sum used for the Massidda subtraction.
    Strain massidda_strain(int qdiv, double exponent) const;

    // construct gaussian basis based on original NAO
    Numerical_Orbital_Lm Gauss(const Numerical_Orbital_Lm& orb, const double& lambda);

  private:
    using ComplexGradient = std::array<std::complex<double>, 3>;
    std::vector<ComplexGradient> strain_sum(size_t ik, size_t b, double power, double exponent,
                                            bool exclude_gamma, int lmax, const ModuleBase::Vector3<double>& tau) const;
    double lambda;
    double tpiba;
    double lat0;
    double omega;
    double lz_bohr = 0.0; ///< length of the cell along z in bohr
    bool slab_only = false;
    std::vector<ModuleBase::Vector3<double>> kvec_c;
    std::vector<std::vector<ModuleBase::Vector3<double>>> qGvecs;
    std::vector<ModuleBase::Vector3<double>> gvecs_direct;
    std::vector<int> n_cells;
    std::vector<std::array<int, 2>> n_supercells_2d;
    std::vector<std::vector<bool>> check_gamma;
    std::vector<ModuleBase::matrix> ylm;
    template <typename Tresult>
    using T_func_DPcal_phase = std::function<Tresult(const ModuleBase::Vector3<double>& vec)>;
    template <typename Tresult>
    using T_func_DPcal_lattice_sum
        = std::function<std::vector<Tresult>(const double& power, // Will be 0. for straight GTOs and -2. for Coulomb
                                                                  // interaction
                                             const double& exponent,
                                             const bool& exclude_Gamma, // The R==0. can be excluded by this flag.
                                             const int& lmax)>;

    template <typename Tout, typename Tin>
    Tout DPcal_Vq_dVq(const double& omega,
                      const int& lp_max,
                      const int& lq_max, // Maximum L for which to calculate interaction.
                      const size_t& ik,
                      const double& chi, // Singularity corrected value at q=0.
                      const ModuleBase::Vector3<double>& tau,
                      const ModuleBase::realArray& gaunt,
                      const T_func_DPcal_lattice_sum<Tin>& func_DPcal_lattice_sum);

    /* Lattice sum of a slab over the reciprocal vectors (G1, G2) of the
       x-y plane. power is the exponent of |q_parallel + G| in the kernel. */
    std::vector<std::complex<double>> lattice_sum_2d(const double& tpiba,
                                                     const size_t& ik,
                                                     const double& power,
                                                     const double& exponent,
                                                     const bool& exclude_Gamma,
                                                     const int& lmax,
                                                     const ModuleBase::Vector3<double>& tau);

    RI::Tensor<std::complex<double>> cal_vq_2d(const int& lp_max,
                                               const int& lq_max,
                                               const size_t& ik,
                                               const double& chi2d,
                                               const ModuleBase::Vector3<double>& tau,
                                               const ModuleBase::realArray& gaunt);
    /// Kernel of the term l, m: the solid harmonic of the in-plane wave
    /// vector times |q_parallel|^power, integrated with the Gaussian along z.
    std::complex<double> kernel_lm_2d(const int l,
                                      const int m,
                                      const double& power,
                                      const ModuleBase::Vector3<double>& q_parallel_cart,
                                      const double& tau_z,
                                      const double& beta) const;
    /// Integral of exp(-beta kz^2) cos(kz tau_z) / (q^2 + kz^2) over kz,
    /// see GaussianAbfs2D::i2.
    double i2_2d(const double& q_parallel_abs, const double& tau_z, const double& beta) const;
    /// Value that replaces the divergent term L = 0 at the Gamma point.
    double c_reg_2d(const double& tau_z, const double& beta) const;

    template <typename Tresult>
    std::vector<Tresult> DPcal_lattice_sum(const double& tpiba,
                                           const size_t& ik,
                                           const double& power, // Will be 0. for straight GTOs and -2. for Coulomb
                                                                // interaction
                                           const double& exponent,
                                           const bool& exclude_Gamma, // The R==0. can be excluded by this flag.
                                           const int& lmax,           // Maximum angular momentum the sum is needed for.
                                           const T_func_DPcal_phase<Tresult>& func_DPcal_phase);

    // calculates the double factorial n!! of n
    static double double_factorial(const int& n);
    static std::vector<int> get_n_supercells(const double& lat0, const ModuleBase::Matrix3& G, const double& Gmax);
};

#endif
