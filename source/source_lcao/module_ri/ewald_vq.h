//=======================
// AUTHOR : jiyy
// DATE :   2024-03-08
//=======================

#ifndef EWALD_VQ_H
#define EWALD_VQ_H

#include "exx_distribution.h"
#include "lri_cv.h"
#include "gaussian_abfs.h"
#include "source_base/element_basis_index.h"
#include "source_cell/klist.h"
#include "source_hamilt/module_xc/exx_info.h"
#include "source_lcao/module_ri/conv_coulomb_pot_k.h"

#include <RI/global/Tensor.h>
#include <array>
#include <map>
#include <mpi.h>

template <typename Tdata>
class Ewald_Vq
{
    friend class EwaldVqTest;
  public:
    Ewald_Vq();
    ~Ewald_Vq();
    /**
     * @brief The Ewald summation decomposes the bare Coulomb interaction into two components: 
     *   the short-range contribution, evaluated in real space, and the long-range contribution, 
     *   computed in reciprocal space. A similar strategy can be employed for calculating four-center
     *   full-range Coulomb integrals Vq = (\psi\psi|1/r|\psi\psi) in reciprocal space. 
     * To use:
     *     1. Ewald_Vq<Tdata> evq
     *     2. evq.init
     *     3. evq.init_ions -> relate to latvec
     *     4. evq.cal_Vq -> return full-range Vq
     *     5. evq.cal_Vs -> return FT of Vq
    */
  private:
    using TA = int;
    using Tcell = int;
    static constexpr std::size_t Ndim = 3;
    using TC = std::array<Tcell, Ndim>;
    using TAC = std::pair<TA, TC>;

    using TK = std::array<int, 1>;
    using TAK = std::pair<TA, TK>;

  public:
    void init(const UnitCell& ucell,
              const LCAO_Orbitals& orb,
              const MPI_Comm& mpi_comm_in,
              const K_Vectors* kv_in,
              std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& lcaos_in,
              std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs_in,
              const std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string,std::string>>> &coulomb_param_in,
              std::shared_ptr<ORB_gaunt_table> MGT_in,
              const double &ccp_rmesh_times_in,
              const double &kmesh_times_in,
              const int abfs_Lmax_in);

    void init_ions(const UnitCell& ucell, const TC& period_Vs_NAO, const ExxDistribution::Lists& partition);

    /// Optionally differentiate the singularity correction at fixed fractional k.
    double get_singular_chi(const UnitCell& ucell, const std::vector<std::map<std::string,std::string>>& param_list,
                            const double& qdiv, Gaussian_Abfs::Strain* dchi);

    inline std::map<TA, std::map<TAK, RI::Tensor<std::complex<double>>>> cal_Vq(
        const UnitCell& ucell,
        const double& chi,
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_in); // return Vq [0, Nk)
    inline std::map<TA, std::map<TAK, std::array<RI::Tensor<std::complex<double>>, Ndim>>> cal_dVq(
        const UnitCell& ucell,
        const double& chi,
        std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>& dVs_in); // return Vq [0, Nk)

    inline std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> cal_Vs(const UnitCell& ucell,
                                                                 const double& chi,
                                                                 std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_in);
    inline std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>> cal_dVs(
        const UnitCell& ucell,
        const double& chi,
        std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>& dVs_in);

    using Gradients = std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>;
    using StrainColumns = std::array<Gradients, Ndim>;
    /// Compute force and optional strain derivatives from a single short-range subtraction.
    Gradients derivatives(const UnitCell& ucell, double chi, Gradients& bare,
                          const Gaussian_Abfs::Strain& dchi, StrainColumns* strain);

  private:
    using GradientWaves = std::map<TA, std::map<TAK, std::array<RI::Tensor<std::complex<double>>, Ndim>>>;
    GradientWaves gradient_waves(const UnitCell& ucell, double chi, Gradients& residual);
    Gradients strain_column(const UnitCell& ucell, double chi, const Gaussian_Abfs::Strain& dchi,
                            size_t b, const Gradients& residual);
    double ccp_rmesh_times;
    int abfs_Lmax = 0;
    LRI_CV<Tdata> cv;
    Gaussian_Abfs gaussian_abfs;
    const K_Vectors* p_kv = nullptr;
    std::vector<ModuleBase::Vector3<double>> kvec_c;
    // std::vector<double> wk;
    MPI_Comm mpi_comm;
    ModuleBase::realArray gaunt;
    std::array<Tcell, Ndim> nmp;
    const double ewald_lambda = 1.0;

    std::vector<std::vector<std::vector<double>>> multipole;
    /// Second radial moment of the s auxiliary functions,
    /// the integral of r^4 psi(r) dr, for each atom type and radial function.
    std::vector<std::vector<double>> s_second_moment;
    ModuleBase::Element_Basis_Index::IndexLNM index_abfs;

    std::vector<double> lcaos_rcut;
    std::vector<double> g_lcaos_rcut;
    std::vector<double> g_abfs_ccp_rcut;

    std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string,std::string>>> coulomb_param;
    int nks0;
    std::vector<TA> atoms_vec;

    std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> g_lcaos;
    std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> g_abfs;
    std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> g_abfs_ccp;

    /*
  MPI distribute
    distribute_atoms_periods:
      - list_A0 / list_A1 : {ia0, {ia1, R}} from the local Coulomb table
      - list_A0_k / list_A1_k : {ia0, {ia1, ik}} ; range -> [-Nk/2, Nk/2)

    distribute_atoms:
      - list_A0_pair_R / list_A1_pair_R : {ia0, ia1} for R ; range -> [-Rmax,
  Rmax)
      - list_A0_pair_k / list_A1_pair_k : {ia0, ia1} for k ; range -> [-Nk/2,
  Nk/2)
      - list_A0_pair_R_period / list_A1_pair_R_period : {ia0, ia1} for R ; range
  -> match with kmesh
  */
    std::vector<TA> list_A0;
    std::vector<TAC> list_A1;
    std::vector<TA> list_A0_k;
    std::vector<TAK> list_A1_k;
    std::vector<TA> list_A0_pair_R;
    std::vector<TAC> list_A1_pair_R;
    std::vector<TA> list_A0_pair_R_period;
    std::vector<TAC> list_A1_pair_R_period;
    std::vector<TA> list_A0_pair_k;
    std::vector<TAK> list_A1_pair_k;

  private:
    inline std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> cal_Vs_gauss(const UnitCell& ucell,
                                                                       const std::vector<TA>& list_A0,
                                                                       const std::vector<TAC>& list_A1);
    inline std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>> cal_dVs_gauss(
        const UnitCell& ucell,
        const std::vector<TA>& list_A0,
        const std::vector<TAC>& list_A1);

    inline std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> cal_Vs_minus_gauss(
        const UnitCell& ucell,
        const std::vector<TA>& list_A0,
        const std::vector<TAC>& list_A1,
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_in);
    inline std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>> cal_dVs_minus_gauss(
        const UnitCell& ucell,
        const std::vector<TA>& list_A0,
        const std::vector<TAC>& list_A1,
        std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>& dVs_in);
    template <typename Tresult>
    std::map<TA, std::map<TAC, Tresult>> set_Vs_dVs_minus_gauss(const UnitCell& ucell,
                                                                const std::vector<TA>& list_A0,
                                                                const std::vector<TAC>& list_A1,
                                                                std::map<TA, std::map<TAC, Tresult>>& Vs_dVs_in,
                                                                std::map<TA, std::map<TAC, Tresult>>& Vs_dVs_gauss_in);

    template <typename Tresult>
    using T_func_DPget_Vq_dVq
        = std::function<Tresult(const int& lp_max,
                                const int& lq_max, // Maximum L for which to calculate interaction.
                                const size_t& ik,
                                const ModuleBase::Vector3<double>& tau)>;
    inline std::map<TA, std::map<TAK, RI::Tensor<std::complex<double>>>> cal_Vq_gauss(
        const UnitCell& ucell,
        const std::vector<TA>& list_A0_k,
        const std::vector<TAK>& list_A1_k,
        const double& chi,
        const int& shift_for_mpi); // return Vq [-Nk/2, Nk/2)
    inline std::map<TA, std::map<TAK, std::array<RI::Tensor<std::complex<double>>, Ndim>>> cal_dVq_gauss(
        const UnitCell& ucell,
        const std::vector<TA>& list_A0_k,
        const std::vector<TAK>& list_A1_k,
        const double& chi,
        const int& shift_for_mpi); // return dVq [-Nk/2, Nk/2)
    template <typename Tresult>
    std::map<TA, std::map<TAK, Tresult>> set_Vq_dVq_gauss(const UnitCell& ucell,
                                                          const std::vector<TA>& list_A0_k,
                                                          const std::vector<TAK>& list_A1_k,
                                                          const int& shift_for_mpi,
                                                          const T_func_DPget_Vq_dVq<Tresult>& func_DPget_Vq_dVq);

    inline std::map<TA, std::map<TAK, RI::Tensor<std::complex<double>>>> cal_Vq_minus_gauss(
        const UnitCell& ucell,
        const std::vector<TA>& list_A0,
        const std::vector<TAC>& list_A1,
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_minus_gauss); // return Vq [0, Nk)
    inline std::map<TA, std::map<TAK, std::array<RI::Tensor<std::complex<double>>, Ndim>>> cal_dVq_minus_gauss(
        const UnitCell& ucell,
        const std::vector<TA>& list_A0,
        const std::vector<TAC>& list_A1,
        std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>& dVs_minus_gauss); // return Vq [0, Nk)
    template <typename Tout, typename Tin>
    std::map<TA, std::map<TAK, Tout>> set_Vq_dVq_minus_gauss(const UnitCell& ucell,
                                                             const std::vector<TA>& list_A0,
                                                             const std::vector<TAC>& list_A1,
                                                             std::map<TA, std::map<TAC, Tin>>& Vs_dVs_minus_gauss);

    template <typename Tout, typename Tin>
    using T_func_DPcal_Vq_dVq_minus_gauss
        = std::function<std::map<TA, std::map<TAK, Tout>>(std::map<TA, std::map<TAC, Tin>>& Vs_dVs_minus_gauss)>;
    template <typename Tout>
    using T_func_DPcal_Vq_dVq_gauss = std::function<std::map<TA, std::map<TAK, Tout>>(const int& shift_for_mpi)>;
    template <typename Tout, typename Tin>
    std::map<TA, std::map<TAK, Tout>> set_Vq_dVq(
        const UnitCell& ucell,
        const std::vector<TA>& list_A0_pair_k,
        const std::vector<TAK>& list_A1_pair_k,
        std::map<TA, std::map<TAC, Tin>>& Vs_dVs_minus_gauss_in,
        const T_func_DPcal_Vq_dVq_minus_gauss<Tout, Tin>& func_cal_Vq_dVq_minus_gauss,
        const T_func_DPcal_Vq_dVq_gauss<Tout>& func_cal_Vq_dVq_gauss); // return Vq [0, Nk)

    template <typename Tout, typename Tin>
    std::map<TA, std::map<TAC, Tout>> set_Vs_dVs(const UnitCell& ucell,
                                                 const std::vector<TA>& list_A0_pair_R,
                                                 const std::vector<TAC>& list_A1_pair_R,
                                                 std::map<TA, std::map<TAK, Tin>>& Vq);

    std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> init_gauss(
        std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_in);

    /// Removes the monopole and dipole terms from the block V(q = 0).
    inline void apply_gamma_g0_correction(const UnitCell& ucell,
                                           const int it0,
                                           const int it1,
                                           const int ik,
                                           RI::Tensor<std::complex<double>>& data) const;
    /// The terms do not depend on the distance between the atoms, so the
    /// derivative is not corrected.
    inline void apply_gamma_g0_correction(
        const UnitCell& ucell,
        const int it0,
        const int it1,
        const int ik,
        std::array<RI::Tensor<std::complex<double>>, Ndim>& data) const;

    inline double cal_V_Rcut(const int it0, const int it1);
    inline double get_Rcut_max(const int it0, const int it1);
};
#include "ewald_vq.hpp"

#endif
