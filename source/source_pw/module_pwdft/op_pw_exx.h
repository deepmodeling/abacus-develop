#ifndef OPEXXPW_H
#define OPEXXPW_H

#include "source_base/kernels/math_kernel_op.h"
#include "source_base/macros.h"
#include "source_base/matrix.h"
#include "source_base/module_container/ATen/core/tensor.h"
#include "source_base/module_container/ATen/kernels/lapack.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/klist.h"
#include "source_hamilt/module_xc/coulomb_config.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_psi/psi.h"
#include "source_pw/module_pwdft/op_pw.h"

#include <complex>
#include <map>
#include <memory>
#include <vector>

namespace hamilt
{

template <typename T, typename Device>
class OperatorEXXPW : public OperatorPW<T, Device>
{
  private:
    using Real = typename GetTypeReal<T>::type;
    using ct_Device = typename ct::PsiToContainer<Device>::type;
    static constexpr ct::DataType dtype_ = ct::DataTypeToEnum<T>::value;
    static constexpr ct::DeviceType device_ = ct::DeviceTypeToEnum<ct_Device>::value;

  public:
    OperatorEXXPW(
        const int *isk_in,
        const ModulePW::PW_Basis_K *wfcpw_in,
        const ModulePW::PW_Basis *rhopw_in,
        K_Vectors *kv_in,
        const UnitCell *ucell,
        const General_Exx_Info &exx_info,
        const int nspin_in,
        const int kpar_in,
        const int my_rank_in,
        const int my_pool_in);

    virtual ~OperatorEXXPW();

    virtual void act(
        const int nbands,
        const int nbasis,
        const int npol,
        const T *tmpsi_in,
        T *tmhpsi,
        const int ngk_ik = 0,
        const bool is_first_node = false) const override;

    //! Contract the installed exchange operator with target orbitals and weighted occupations.
    double cal_exx_energy(const psi::Psi<T, Device> &target_psi, const ModuleBase::matrix &target_wg) const;

    //! Copy source orbitals and weighted occupations, then rebuild ACE when enabled.
    void update_source(const psi::Psi<T, Device> &source_psi, const ModuleBase::matrix &source_wg);

    //! Install a frozen NSCF source and take ownership of its independent basis and k points.
    void set_source(
        std::unique_ptr<ModulePW::PW_Basis_K> source_basis,
        std::unique_ptr<K_Vectors> source_points,
        const psi::Psi<T, Device> &source_psi,
        ModuleBase::matrix source_weights);

  private:
    //! A zero-occupation source is ready and contributes zero exchange.
    bool source_ready_ = false;
    const Real hybrid_alpha_;
    const CoulombParam coulomb_param_;

    //! Auxiliary corrections indexed by local target k point and Coulomb component.
    std::vector<std::vector<double>> fock_div_;
    std::vector<std::vector<double>> erfc_div_;
    const int *isk = nullptr;
    const ModulePW::PW_Basis_K *wfcpw = nullptr;
    const ModulePW::PW_Basis_K *source_basis_ = nullptr;
    const K_Vectors *source_points_ = nullptr;
    // Owned frozen SCF source for hybrid NSCF; null in ordinary SCF, where the
    // observer pointers above alias wfcpw/kv instead.
    std::unique_ptr<ModulePW::PW_Basis_K> owned_source_basis_;
    std::unique_ptr<K_Vectors> owned_source_points_;
    // Equation numbers refer to Lin Lin, J. Chem. Theory Comput. 12, 2242 (2016), DOI 10.1021/acs.jctc.6b00092.
    // For complex plane waves we use Hermitian conjugates. The last tensor index is contiguous.
    //! Frozen source wavefunctions Ψ_src. The band count can change
    //! with the plane-wave basis, FFT grid and k-point distribution fixed.
    ct::Tensor source_psi_{dtype_, device_, {0, 0, 0}}; //!< [local k point, source band, plane wave]
    //! Weighted occupations frozen together with the source orbitals.
    ModuleBase::matrix source_wg_;
    //! Exchange part of HΨ at one k point, including the hybrid fraction.
    //! ACE builds H_EXX Ψ_src = W (Eq. 10). The energy trace reuses this buffer for H_EXX Ψ_tgt.
    mutable ct::Tensor hpsi_{dtype_, device_, {0, 0}};

    //! ACE projector bras L^(-1) (H_EXX Ψ_src)† = Ξ† (Eq. 14).
    ct::Tensor ace_xi_{dtype_, device_, {0, 0, 0}}; //!< [local k point, plane wave, source band]
    //! Exchange matrix in the source orbital basis, Ψ_src† H_EXX Ψ_src = M (after Eq. 13).
    ct::Tensor ace_m_{dtype_, device_, {0, 0}};
    //! Lower Cholesky factor of the negative exchange matrix, -M = L L†, then L^(-1) in place.
    ct::Tensor ace_l_{dtype_, device_, {0, 0}};
    //! Overlaps of ACE projectors with target wavefunctions, Ξ† Ψ_tgt.
    mutable ct::Tensor xi_psi_{dtype_, device_, {0, 0}}; //!< [target band, source band]
    const ModulePW::PW_Basis *rhopw = nullptr;
    std::unique_ptr<ModulePW::PW_Basis> rhopw_dev_;
    const UnitCell *ucell = nullptr;
    Real tpiba = 0;

    // INPUT/runtime configuration snapshotted at construction, so the
    // operator never touches the global parameter objects itself
    int nspin_ = 1;
    double ecut_exx_ = 0.0;         // resolved EXX cutoff (Ry)
    bool ecutexx_user_set_ = false; // gates the small-grid fallback warnings
    int exx_batch_size_ = 0;        // band chunk width, 0 = all bands
    bool exxace_ = false;
    int my_rank_ = 0; // world rank, gates the one-time reports
    int my_pool_ = 0; // k-point pool of this rank

    //! Check the source layout and copy all bands into operator-owned storage.
    void copy_source_psi(const psi::Psi<T, Device> &source_psi);

    //! Rebuild the ACE projectors from the current source orbitals and occupations.
    void construct_ace();

    std::vector<int> get_q_points(const int ik) const;
    //! Read a band of the frozen source in k-point-major order.
    const T *get_pw(const int iq, const int ib) const;

    void multiply_potential(T *density_recip, int ik, int iq) const;

    //! Accumulate direct or ACE exchange at the specified local target k point.
    void apply_exx(
        const int ik,
        const int nbands,
        const int nbasis,
        const T *psi_in,
        T *hpsi) const;

    void act_op(
        const int ik,
        const int nbands,
        const int nbasis,
        const T *tmpsi_in,
        T *tmhpsi) const;

    // Both active and idle ACE pools join the same source-q broadcasts.
    // has_kpoint identifies a local target k point in the current spin channel.
    void act_op_kpar(
        const int ik,
        const int nbands,
        const int nbasis,
        const T *tmpsi_in,
        T *tmhpsi,
        const int ispin,
        const bool has_kpoint) const;

    void act_op_ace(
        const int ik,
        const int nbands,
        const int nbasis,
        const T *tmpsi_in,
        T *tmhpsi) const;

    void cal_density_recip(const T *psi_nk_real, const T *psi_mq_real, double omega) const;

    void rho_recip2real(
        const T *rho_recip,
        T *rho_real,
        bool add = false,
        Real factor = 1.0) const;

    // k vectors
    K_Vectors *kv = nullptr;

    // real space memory
    T *psi_nk_real = nullptr;
    T *psi_mq_real = nullptr;
    // cache of psi_nk in real space for all bands on the active grid
    mutable T *psi_nk_real_cache = nullptr;
    mutable int psi_nk_cache_size = 0; // number of bands currently allocated in the cache

    // ---- EXX FFT grid + band-batch layer ----
    // Both EXX PW application paths (act_op and act_op_kpar)
    // share one code path built on these primitives; the
    // batched kernels are a specialization of the per-band operations,
    // selected inside the primitives (exx_grid_active). The active real-space
    // grid is the small ecut_exx box when usable, else the wfcpw box;
    // callers must not branch on this themselves.
    void maybe_setup_exx_grid() const;
    // whether the map-based (batched-kernel) path can run at all: the small
    // grid is usable, or the full box is local to this rank
    bool exx_grid_active() const;
    // band chunk width of one batched round, 1..nbands: the exx_batch_size
    // INPUT (0 = all bands). Only meaningful when exx_grid_active(); the
    // result is independent of the chunking.
    int exx_band_chunk(const int nbands) const;
    int exx_grid_size() const { return exx_sg_ok ? sg_nxyz : wfcpw->nrxx; }
    // G-vector -> active FFT box index maps, hiding the grid choice: the
    // small-grid maps when exx_sg_ok, the basis's own ig2ixyz arrays on CUDA,
    // and the host-built full-box maps (full_map_*) on CPU otherwise
    const int *active_map_rho() const;
    const int *active_map_wfc(const int ik) const;
    // fill psi_nk_real_cache: all bands of psi_in at k-point ik, real space on
    // the active grid
    void cache_psi_nk_real(
        const int nbands,
        const int nbasis,
        const T *psi_in,
        const int ik) const;
    // psi_mq_real: single band psi_m at k-point iq, real space on the active
    // grid (psi_m points to a band block with row stride psi_stride)
    void wfc_to_real_exx(const T *psi_m, const int iq, const int psi_stride) const;
    // tmhpsi += factor * V_x|psi> for all bands; needs psi_nk_real_cache and
    // psi_mq_real filled, and `pot` holding the Coulomb kernel for (ik, iq)
    void apply_fock_all_bands(
        const int ik,
        const int nbands,
        const int nbasis,
        const int iq,
        const Real factor,
        T *tmhpsi) const;
    // pair densities psi_nk* psi_mq of bands [start, start+count) in the
    // exchange basis; pair_density(n) then returns band n (global index)
    // without recomputation
    void prepare_pair_densities(const int start, const int count) const;
    const T *pair_density(const int n) const;

    // Small EXX FFT grid sized for the wavefunction products and projection
    // onto the retained exchange and wavefunction bases. ecut_exx controls
    // the exchange basis independently of this FFT size.
    // Available on CPU and CUDA; on ROCm the GPU path keeps the full grid
    // (exx_sg_ok stays false there).
    void setup_exx_small_grid() const;
    // host-built full-box maps for the batched path on CPU when the small
    // grid is not active (the GPU bases own these as ig2ixyz*)
    void setup_full_grid_maps() const;
    mutable bool exx_sg_init = false;
    mutable bool exx_sg_ok = false;
    mutable int sg_nx = 0, sg_ny = 0, sg_nz = 0, sg_nxyz = 0;
    mutable int *sg_map_rho = nullptr;   // exchange G-vector ig -> small box index [rhopw_dev_->npw]
    mutable int *sg_map_wfc = nullptr;   // wfcpw (G+k) ig -> small box index [npwk_max * nks]
    mutable int *full_map_rho = nullptr; // exchange G-vector ig -> full box index (CPU only)
    mutable int *full_map_wfc = nullptr; // wfcpw (G+k) ig -> full box index (CPU only)

    // Batched n-band loop of act_op / act_op_kpar: all bands of one
    // (iq, m_iband) pair are processed with batched FFTs and a handful of
    // kernel launches instead of ~8 launches per band. Requires the psi_nk
    // real-space cache and a local (non-distributed) FFT box. `factor` is the
    // full accumulation weight (including hybrid_alpha and the k/q weights).
    void apply_exx_nbatched(
        const int ik,
        const int nbands,
        const int nbasis,
        const T *psi_mq_real,
        const Real factor,
        T *tmhpsi) const;

    // reciprocal-space density of bands [0, nbands) of the nk_real block
    // in the exchange basis, stored in dens_pw_batch
    void calc_density_pw_nbatched(const int nbands, const T *nk_real, const T *psi_mq_real) const;

    mutable void *exx_fft_plan = nullptr;  // batched FFT plan (void* to keep FFTW/cuFFT out of the header)
    mutable void *exx_fft_plan1 = nullptr; // batch-1 FFT plan (psi_mq on the active grid)
    mutable int exx_fft_plan_nx = 0;       // grid dims the plans were created for
    mutable int exx_fft_plan_ny = 0;
    mutable int exx_fft_plan_nz = 0;
    mutable T *dens_box_batch = nullptr; // band-chunk * nxyz box buffer
    mutable T *dens_pw_batch = nullptr;  // band-chunk * npw exchange plane-wave buffer
    mutable int exx_batch_alloc = 0;     // band chunk width the buffers/plan are allocated for
    mutable int dens_chunk_base = 0;     // global band index of dens_pw_batch[0]

    // create/recreate the batched FFT plans and work buffers for the active grid
    void ensure_exx_batch(const int nbands) const;
    T *density_real = nullptr;
    T *h_psi_real = nullptr;
    // density recip space memory
    T *density_recip = nullptr;
    // h_psi recip space memory
    T *h_psi_recip = nullptr;
    Real *pot = nullptr;

    mutable std::map<int, std::vector<int>> q_points;

    Device *ctx = nullptr;

    using setmem_complex_op = base_device::memory::set_memory_op<T, Device>;
    using setmem_real_op = base_device::memory::set_memory_op<Real, Device>;
    using setmem_real_cpu_op = base_device::memory::set_memory_op<Real, base_device::DEVICE_CPU>;
    using resmem_complex_op = base_device::memory::resize_memory_op<T, Device>;
    using delmem_complex_op = base_device::memory::delete_memory_op<T, Device>;
    using syncmem_complex_op = base_device::memory::synchronize_memory_op<T, Device, Device>;
    using resmem_real_op = base_device::memory::resize_memory_op<Real, Device>;
    using delmem_real_op = base_device::memory::delete_memory_op<Real, Device>;
    using gemm_complex_op = ModuleBase::gemm_op<T, Device>;
    using axpy_complex_op = ModuleBase::axpy_op<T, Device>;
    using vec_add_vec_complex_op = ModuleBase::vector_add_vector_op<T, Device, Real>;
    using dot_op = ModuleBase::dot_real_op<T, Device>;
    using syncmem_complex_c2d_op = base_device::memory::synchronize_memory_op<T, Device, base_device::DEVICE_CPU>;
    using syncmem_complex_d2c_op = base_device::memory::synchronize_memory_op<T, base_device::DEVICE_CPU, Device>;
    using syncmem_real_c2d_op = base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>;
    using syncmem_real_d2c_op = base_device::memory::synchronize_memory_op<Real, base_device::DEVICE_CPU, Device>;
    using resmem_int_op = base_device::memory::resize_memory_op<int, Device>;
    using delmem_int_op = base_device::memory::delete_memory_op<int, Device>;
    using syncmem_int_h2d_op = base_device::memory::synchronize_memory_op<int, Device, base_device::DEVICE_CPU>;
    using syncmem_int_d2h_op = base_device::memory::synchronize_memory_op<int, base_device::DEVICE_CPU, Device>;
    using lapack_potrf = container::kernels::lapack_potrf<T, ct_Device>;
    using lapack_trtri = container::kernels::lapack_trtri<T, ct_Device>;

    bool gamma_extrapolation = true;
};

// Explicit specializations must be declared before any implicit instantiation.
// The extern template declarations below would otherwise instantiate the
// generic cal_density_recip / rho_recip2real members.
template <>
void OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>::cal_density_recip(
    const std::complex<double> *psi_nk_real, const std::complex<double> *psi_mq_real, double omega) const;

template <>
void OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>::cal_density_recip(
    const std::complex<float> *psi_nk_real, const std::complex<float> *psi_mq_real, double omega) const;

template <>
void OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>::rho_recip2real(
    const std::complex<double> *rho_recip,
    std::complex<double> *rho_real,
    bool add,
    double factor) const;

template <>
void OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>::rho_recip2real(
    const std::complex<float> *rho_recip,
    std::complex<float> *rho_real,
    bool add,
    float factor) const;

#if ((defined __CUDA) || (defined __ROCM))
template <>
void OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>::cal_density_recip(
    const std::complex<double> *psi_nk_real, const std::complex<double> *psi_mq_real, double omega) const;

template <>
void OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>::cal_density_recip(
    const std::complex<float> *psi_nk_real, const std::complex<float> *psi_mq_real, double omega) const;

template <>
void OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>::rho_recip2real(
    const std::complex<double> *rho_recip,
    std::complex<double> *rho_real,
    bool add,
    double factor) const;

template <>
void OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>::rho_recip2real(
    const std::complex<float> *rho_recip,
    std::complex<float> *rho_real,
    bool add,
    float factor) const;
#endif

extern template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
extern template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
extern template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
extern template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif

template <typename Real, typename Device>
void get_exx_potential(
    const K_Vectors *kv,
    const ModulePW::PW_Basis_K *wfcpw,
    ModulePW::PW_Basis *rhopw_dev,
    Real *pot,
    double tpiba,
    bool gamma_extrapolation,
    double ucell_omega,
    int ik,
    int iq,
    bool is_stress,
    const CoulombParam &coulomb_param_in,
    const std::vector<std::vector<double>> &fock_div,
    const std::vector<std::vector<double>> &erfc_div);

template <typename Real, typename Device>
void get_exx_stress_potential(
    const K_Vectors *kv,
    const ModulePW::PW_Basis_K *wfcpw,
    ModulePW::PW_Basis *rhopw_dev,
    Real *pot,
    double tpiba,
    bool gamma_extrapolation,
    double ucell_omega,
    int ik,
    int iq,
    const CoulombParam &coulomb_param_in);

/**
 * @brief Calculate weighted auxiliary corrections for each local target k point.
 * @param source_cutoff Wavefunction cutoff in units of tpiba squared (PW_Basis_K::gk_ecut).
 * @param exchange_cutoff Pair-density cutoff in Ry.
 */
void cal_exx_divs(
    const CoulombParam &coulomb_param,
    const K_Vectors &source_points,
    const ModulePW::PW_Basis_K &target_basis,
    const ModulePW::PW_Basis &rho_basis,
    const double &source_cutoff,
    const double &exchange_cutoff,
    const bool &gamma_extrapolation,
    const double &omega,
    const int &nspin,
    const int &my_rank,
    const int &my_pool,
    std::vector<std::vector<double>> *fock_div,
    std::vector<std::vector<double>> *erfc_div);

} // namespace hamilt

#endif // OPEXXPW_H
