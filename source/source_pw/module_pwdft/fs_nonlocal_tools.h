#ifndef W_ABACUS_DEVELOP_ABACUS_DEVELOP_SOURCE_source_pw_HAMILT_PWDFT_FS_NONLOCAL_TOOLS_H
#define W_ABACUS_DEVELOP_ABACUS_DEVELOP_SOURCE_source_pw_HAMILT_PWDFT_FS_NONLOCAL_TOOLS_H

#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_device/device.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_psi/psi.h"
#include "source_pw/module_pwdft/kernels/stress_op.h"
#include "source_pw/module_pwdft/vnl_pw.h"

#include <complex>

namespace hamilt
{

/**
 * @brief Nonlocal pseudopotential tools in plane wave basis set.
 * used for calculating force and stress for different algorithm
 * the main functions are:
 * 1. cal_becp: calculate the becp = <psi|beta> for all beta functions
 * 2. cal_dbecp_s: calculate the dbecp_{ij} = <psi|\partial beta/\partial varepsilon_{ij}> for all beta functions
 *                 stress_{ij} = -1/omega \sum_{n,k}f_{nk} \sum_I \sum_{lm,l'm'}D_{l,l'}^{I} becp * dbecp_{ij} also
 * calculated
 * 3. cal_dbecp_f: calculate the dbecp_i = <psi|\partial beta/\partial \tau^I_i> for all beta functions
 * 4. cal_force: calculate the force^I_i = - \sum_{n,k}f_{nk} \sum_{lm,l'm'}D_{l,l'}^{I} becp * dbecp_i
 */
template <typename FPTYPE, typename Device>
class FS_Nonlocal_tools
{
  public:
    FS_Nonlocal_tools(
        const pseudopot_cell_vnl *nlpp_in,
        const UnitCell *ucell_in,
        const K_Vectors *kv_in,
        const ModulePW::PW_Basis_K *wfc_basis_in,
        const Structure_Factor *sf_in,
        const ModuleBase::matrix &wg,
        const ModuleBase::matrix *p_ekb);
    ~FS_Nonlocal_tools();
    /** @brief Load immutable endpoint projectors into the writable force workspace and reuse reduced overlaps. */
    void load_orbs(
        const int &ik,
        const int &cols,
        const int &ld,
        const std::complex<FPTYPE> *beta,
        const std::complex<FPTYPE> *proj);

    /**
     * @brief Build projectors with a Hartree-unit momentum shift and a compact npw stride.
     * @param a RT-TDDFT nonlocal momentum shift; zero for ground-state force and stress calculations.
     * @param ion_vel RT-TDDFT nuclear velocities in type-major order and Hartree atomic units; non-RT callers pass an
     * empty vector.
     */
    void cal_vkb(
        const int &ik,
        const int &nbdall,
        const ModuleBase::Vector3<double> &a,
        const std::vector<ModuleBase::Vector3<double>> &ion_vel);

    /**
     * @brief calculate the becp = <psi|beta> for all beta functions
     *
     * @param ik the index of k point
     * @param npm the number of bands
     * @param ppsi the wave functions
     * @param nbd0 the start index of the bands
     */
    void cal_becp(
        const int &ik,
        const int &npm,
        const std::complex<FPTYPE> *ppsi,
        const int &nbd0 = 0);

    /// @brief mpi_allreduce the becp in the pool
    void reduce_pool_becp(const int &npm);

    /**
     * @brief calculate vkb_deri
     *
     * @param ik the index of k point
     * @param nbdall the number of all bands, it decides the size of vkb_deri
     * @param ipol the i index of the direction
     * @param jpol the j index of the direction
     */
    void cal_vkb_deri_s(
        const int &ik,
        const int &nbdall,
        const int &ipol,
        const int &jpol);

    /**
     * @brief calculate the dbecp_{ij} = <psi|\partial beta/\partial varepsilon_{ij}> for all beta functions
     *       stress_{ij} = -1/omega \sum_{n,k}f_{nk} \sum_I \sum_{lm,l'm'}D_{l,l'}^{I} becp * dbecp_{ij} also calculated
     *
     * @param ik the index of k point
     * @param npm the number of bands
     * @param ppsi the wave functions
     * @param nbd0 the start index of the bands
     */
    void cal_dbecp_s(
        const int &ik,
        const int &npm,
        const std::complex<FPTYPE> *ppsi,
        const int &nbd0 = 0);

    /**
     * @brief calculate stress
     *
     * @param ik the index of k point
     * @param npm the number of bands
     * @param occ if use the occupation of the bands
     * @param ipol the i index of the direction
     * @param jpol the j index of the direction
     * @param stress [out] the stress tensor
     * @param nbd0 the start index of the bands
     */
    void cal_stress(
        const int &ik,
        const int &npm,
        const bool &occ,
        const int &ipol,
        const int &jpol,
        FPTYPE *stress,
        const int &nbd0 = 0);

    /**
     * @brief calculate vkb_deri
     *
     * @param ik the index of k point
     * @param nbdall the number of all bands, it decides the size of vkb_deri
     * @param ipol the index of the polar
     */
    void cal_vkb_deri_f(const int &ik, const int &nbdall, const int &ipol);
    /**
     * @brief calculate the dbecp_i = <psi|\partial beta/\partial \tau^I_i> for all beta functions
     *
     * @param ik the index of k point
     * @param nbdall the number of all bands, which is the dimension of dbecp and becp
     * @param npm the number of bands
     * @param ipol the index of the polar
     * @param ppsi the wave functions
     * @param nbd0 the start index of the bands
     */
    void cal_dbecp_f(
        const int &ik,
        const int &nbdall,
        const int &npm,
        const int &ipol,
        const std::complex<FPTYPE> *ppsi,
        const int &nbd0 = 0);
    /**
     * @brief calculate the force^I_i = - \sum_{n,k}f_{nk} \sum_{lm,l'm'}D_{l,l'}^{I} becp * dbecp_i
     *
     * @param ik the index of k point
     * @param npm the number of bands
     * @param nbdall the number of all bands, which is the dimension of dbecp and becp
     * @param nbd0 start band index for dbecp and becp
     * @param occ if use the occupation of the bands
     * @param force [out] the force
     */
    void cal_force(
        const int &ik,
        const int &nbdall,
        const int &npm,
        const bool &occ,
        FPTYPE *force,
        const int &nbd0 = 0);

    /// @brief revert the 0-value dvkbs for calculating the dbecp_i in the force calculation
    void revert_vkb(const int &ik, const int &ipol);

  private:
    /**
     * @brief allocate the memory for the variables
     */
    void allocate_memory(const ModuleBase::matrix &wg, const ModuleBase::matrix *p_ekb);
    /// Allocate the buffers used only by nonlocal stress derivatives.
    void allocate_stress_memory();
    /**
     * @brief delete the memory for the variables
     */
    void delete_memory();

  private:
    /// pointers to access the data without memory arrangement
    const Structure_Factor *sf_ = nullptr;
    const pseudopot_cell_vnl *nlpp_ = nullptr;
    const UnitCell *ucell_ = nullptr;
    const K_Vectors *kv_ = nullptr;
    const ModulePW::PW_Basis_K *wfc_basis_ = nullptr;

    /// the following variables are used for the calculation
    Device *ctx = {};
    base_device::DEVICE_CPU *cpu_ctx = {};
    base_device::AbacusDevice_t device = {};
    int nkb = 0;
    int nbands = 0;

    int max_npw = 0;
    int ntype = 0;
    bool nondiagonal = false;
    int pre_ik_s = -1;
    int pre_ik_f = -1;

    int *atom_nh = nullptr;
    int *atom_na = nullptr;
    std::vector<int> h_atom_nh;
    std::vector<int> h_atom_na;

    /// ------------------------- Key optimization -------------------------
    /// @brief the following variables are used for transfer gcar and reuse the values of vkb for force calculation
    int *gcar_zero_indexes = nullptr;
    int gcar_zero_counts[3] = {0, 0, 0};
    std::complex<FPTYPE> *vkb_save = nullptr;
    /// @brief count zero gcar indexes and prepare zero_indexes, do gcar_y /= gcar_x, gcar_z /= gcar_y
    void transfer_gcar(const int &npw, const int &npw_max, const FPTYPE *gcar_in);
    /// @brief save the 0-value dvkbs for calculating the dbecp_i in the force calculation
    void save_vkb(const int &npw, const int &ipol);
    /// ---------------------------------------------------------------------

    /// pointers to access the data without memory arrangement
    FPTYPE *d_wg = nullptr;
    FPTYPE *d_wk = nullptr;
    FPTYPE *d_ekb = nullptr;
    FPTYPE *gcar = nullptr;
    FPTYPE *deeq = nullptr;
    FPTYPE *qq_nt = nullptr;
    /// --------------------- Key variable ---------------------
    /// borrow the memory from the vkb in VNL_in_pw to calculate vkb and dvkb
    std::complex<FPTYPE> *ppcell_vkb = nullptr;
    /// ---------------------------------------------------------
    /// the following variables are used for the calculation
    /// allocate memory on CPU device only
    std::vector<FPTYPE> g_plus_k;
    /// allocate memory on CPU/GPU device
    FPTYPE *hd_ylm = nullptr;              // (lmax + 1) * (lmax + 1) * npw
    FPTYPE *hd_ylm_deri = nullptr;         // 3 * (lmax + 1) * (lmax + 1) * npw
    FPTYPE *hd_vq = nullptr;               // this->ucell->atoms[it].ncpp.nbeta * npw
    FPTYPE *hd_vq_deri = nullptr;          // this->ucell->atoms[it].ncpp.nbeta * npw
    std::complex<FPTYPE> *hd_sk = nullptr; // this->ucell->nat * npw
    /// allocate global memory on GPU device only
    FPTYPE *d_g_plus_k = nullptr;              // npw * 5
    FPTYPE *d_vq_tab = nullptr;                // this->ucell->atoms[it].ncpp.nbeta * npw
    std::vector<int> dvkb_indexes;             // this->ucell->atoms[it].ncpp.nh * 4
    int *d_dvkb_indexes = nullptr;             // this->ucell->atoms[it].ncpp.nh * 4
    std::complex<FPTYPE> *d_pref_in = nullptr; // this->ucell->atoms[it].ncpp.nh

    /// becp and dbecp:
    std::complex<FPTYPE> *dbecp = nullptr; // nbands * nkb (for stress) or nbands * nkb * 3 (for force)
    std::complex<FPTYPE> *becp = nullptr;  // nbands * nkb

    /// @brief rename the operators for CPU/GPU device
    using gemm_op = ModuleBase::gemm_op<std::complex<FPTYPE>, Device>;
    using cal_stress_nl_op = hamilt::cal_stress_nl_op<FPTYPE, Device>;
    using cal_dbecp_noevc_nl_op = hamilt::cal_dbecp_noevc_nl_op<FPTYPE, Device>;

    using resmem_complex_op = base_device::memory::resize_memory_op<std::complex<FPTYPE>, Device>;
    using resmem_complex_h_op = base_device::memory::resize_memory_op<std::complex<FPTYPE>, base_device::DEVICE_CPU>;
    using setmem_complex_op = base_device::memory::set_memory_op<std::complex<FPTYPE>, Device>;
    using delmem_complex_op = base_device::memory::delete_memory_op<std::complex<FPTYPE>, Device>;
    using delmem_complex_h_op = base_device::memory::delete_memory_op<std::complex<FPTYPE>, base_device::DEVICE_CPU>;
    using syncmem_complex_h2d_op =
        base_device::memory::synchronize_memory_op<std::complex<FPTYPE>, Device, base_device::DEVICE_CPU>;
    using syncmem_complex_d2h_op =
        base_device::memory::synchronize_memory_op<std::complex<FPTYPE>, base_device::DEVICE_CPU, Device>;

    using resmem_var_op = base_device::memory::resize_memory_op<FPTYPE, Device>;
    using resmem_var_h_op = base_device::memory::resize_memory_op<FPTYPE, base_device::DEVICE_CPU>;
    using setmem_var_op = base_device::memory::set_memory_op<FPTYPE, Device>;
    using delmem_var_op = base_device::memory::delete_memory_op<FPTYPE, Device>;
    using delmem_var_h_op = base_device::memory::delete_memory_op<FPTYPE, base_device::DEVICE_CPU>;
    using syncmem_var_h2d_op = base_device::memory::synchronize_memory_op<FPTYPE, Device, base_device::DEVICE_CPU>;
    using syncmem_var_d2h_op = base_device::memory::synchronize_memory_op<FPTYPE, base_device::DEVICE_CPU, Device>;

    using resmem_int_op = base_device::memory::resize_memory_op<int, Device>;
    using delmem_int_op = base_device::memory::delete_memory_op<int, Device>;
    using syncmem_int_h2d_op = base_device::memory::synchronize_memory_op<int, Device, base_device::DEVICE_CPU>;

    using cal_vq_op = hamilt::cal_vq_op<FPTYPE, Device>;
    using cal_vq_deri_op = hamilt::cal_vq_deri_op<FPTYPE, Device>;

    using cal_vkb_deri_op = hamilt::cal_vkb_deri_op<FPTYPE, Device>;
};

} // namespace hamilt

#endif
