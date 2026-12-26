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
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_psi/psi.h"
#include "source_pw/module_pwdft/exx_fft_grid_policy.h"
#include "source_pw/module_pwdft/op_pw.h"
#ifdef __MPI
#include "source_pw/module_pwdft/exx_slab.h"
#endif

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <map>
#include <memory>
#include <vector>

namespace hamilt
{
//! Treatment of the zero-momentum term in PW exchange.
enum class Singularity
{
    Gygi,
    Limits
};

//! One weighted PW interaction, with range2 = 1/(4 mu^2) for erfc and zero for Fock.
struct CoulombTerm
{
    double weight;
    double range2;
    Singularity correction;
};

//! Whether this term contributes to the Gygi auxiliary-function sum.
inline bool uses_gygi(const CoulombTerm &term) { return term.correction == Singularity::Gygi; }

//! Skip negligible occupations while retaining the sign of all other weights.
inline bool skip_exx_band(const double weight) { return std::abs(weight) < 1e-12; }

template <typename T, typename Device>
class OperatorEXXPW : public OperatorPW<T, Device>
{
  private:
    using Real = typename GetTypeReal<T>::type;
    using Tensor = std::array<double, 6>; //!< xx, xy, xz, yy, yz, zz
    using ct_Device = typename ct::PsiToContainer<Device>::type;
    static constexpr ct::DataType dtype_ = ct::DataTypeToEnum<T>::value;
    static constexpr ct::DeviceType device_ = ct::DeviceTypeToEnum<ct_Device>::value;

  public:
    OperatorEXXPW(
        const int *isk_in,
        const ModulePW::PW_Basis_K *wfcpw_in,
        const ModulePW::PW_Basis *rhopw_in,
        const K_Vectors *kv_in,
        const UnitCell *ucell,
        const General_Exx_Info &exx_info,
        const int nspin_in,
        const int my_rank_in);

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

    //! Evaluate the symmetric exchange stress in Ry/bohr^3 from the current SCF orbitals.
    ModuleBase::matrix cal_exx_stress(const psi::Psi<T, Device> &psi, const ModuleBase::matrix &wg) const;

    //! Whether the installed source k mesh is distributed across multiple MPI pools.
    bool source_distributed() const { return source_points_->para_k.kpar > 1; }

    //! Accumulate the Hartree-unit EXX velocity (0.5 * dH_EXX,Ry / dk) in Cartesian direction blocks.
    //! For distributed sources use act_velocity_kpar so all pools exchange source orbitals in lockstep.
    void act_velocity(
        const int ik,
        const int nbands,
        const int nbasis,
        const int npol,
        const T *tmpsi_in,
        T *tmvpsi,
        const int vpsi_ld) const;

    //! Collect one spin channel of source occupations in geometric q order for multi-pool act_velocity_kpar.
    bool gather_velocity_bands(
        const int spin,
        ModuleBase::matrix *weights,
        std::vector<std::vector<int>> *bands) const;

    //! Multi-pool lockstep version of act_velocity. Idle pools pass active = false and participate in broadcasts.
    void act_velocity_kpar(
        const int ik,
        const int spin,
        const bool active,
        const int nbands,
        const int nbasis,
        const int npol,
        const T *tmpsi_in,
        T *tmvpsi,
        const int vpsi_ld,
        const ModuleBase::matrix &weights,
        const std::vector<std::vector<int>> &bands) const;

    //! Update the frozen source and rebuild ACE. Pass nullptr to skip the unscaled source exchange energy.
    void update_source(const psi::Psi<T, Device> &psi, const ModuleBase::matrix &wg, double *exx);

    //! Take ownership of the frozen NSCF orbitals, basis, k points and occupations.
    void set_source(
        std::unique_ptr<ModulePW::PW_Basis_K> source_basis,
        std::unique_ptr<K_Vectors> source_points,
        ct::Tensor &&source_psi,
        ModuleBase::matrix source_weights);

  private:
    //! A zero-occupation source is ready and contributes zero exchange.
    bool source_ready_ = false;
    const Real hybrid_alpha_;
    std::vector<CoulombTerm> terms_;

    //! Global q mesh cached for distributed or symmetry-reduced sources, shared by both spin channels.
    mutable std::vector<ModuleBase::Vector3<double>> qvec_c_;
    mutable std::vector<ModuleBase::Vector3<double>> qvec_d_;
    mutable std::vector<double> q_weights_; //!< Gygi quadrature weights per spin.
    mutable std::vector<ExxQPoint> full_q_; //!< Full-BZ q-points reconstructed from IBZ stars.
    mutable bool has_reduced_q_ = false;
    mutable bool has_kstars_q_ = false;
    mutable bool pool_grid_init_ = false;
#ifdef __MPI
    mutable std::unique_ptr<exx_grid::SlabExchange<T, Device>> slabs_;
    mutable std::vector<T> bcast_host_; //!< Host staging for one orbital when MPI needs it.
#endif
    //! Signed reciprocal kernel at Q=0 in Ry bohr^3, shared by both spins at a local k point.
    std::vector<double> zero_pot_;
    const int *isk = nullptr;
    const ModulePW::PW_Basis_K *wfcpw = nullptr;
    const ModulePW::PW_Basis_K *source_basis_ = nullptr;
    const K_Vectors *source_points_ = nullptr;
    //! Frozen orbitals for hybrid NSCF use their own basis and k points.
    std::unique_ptr<ModulePW::PW_Basis_K> owned_source_basis_;
    std::unique_ptr<K_Vectors> owned_source_points_;
    // Equation numbers refer to Lin Lin, J. Chem. Theory Comput. 12, 2242 (2016), DOI 10.1021/acs.jctc.6b00092.
    // For complex plane waves we use Hermitian conjugates. The last tensor index is contiguous.
    //! Frozen source wavefunctions Ψ_src. The band count can change
    //! with the plane-wave basis, FFT grid and k-point distribution fixed.
    ct::Tensor source_psi_{
        dtype_, device_, {0, 0, 0}}; //!< [local k point, source band, component * npwk_max + plane wave]
    //! Weighted occupations frozen together with the source orbitals.
    ModuleBase::matrix source_wg_;
    //! Contributions from all source bands, before weighting each target.
    mutable ct::Tensor band_energy_{ct::DataTypeToEnum<double>::value, device_, {0}};
    //! Compact targets only when occupied bands are separated by empty bands.
    mutable ct::Tensor packed_psi_{dtype_, device_, {0, 0}};

    //! Exchange images W and the construction matrix -M.
    ct::Tensor hpsi_{dtype_, device_, {0, 0}};
    ct::Tensor ace_m_{dtype_, device_, {0, 0}};
    //! Projector bras, laid out as [k, component * npwk_max + plane wave, projector].
    ct::Tensor ace_xi_{dtype_, device_, {0, 0, 0}};
    std::vector<int> ace_rank_;                          //!< Number of active projector rows at each k point.
    mutable ct::Tensor xi_psi_{dtype_, device_, {0, 0}}; //!< [target band, active projector]
    ct::Tensor eigenvalues_{ct::DataTypeToEnum<Real>::value, device_, {0}};
    mutable ct::Tensor pair_weights_{ct::DataTypeToEnum<Real>::value, device_, {0}};
    const ModulePW::PW_Basis *rhopw = nullptr;
    std::unique_ptr<ModulePW::PW_Basis> rhopw_dev_;
    const UnitCell *ucell = nullptr;

    // INPUT/runtime configuration snapshotted at construction, so the
    // operator never touches the global parameter objects itself
    int nspin_ = 1;
    int npol_ = 1;                  //!< Spinor components per physical band.
    double ecut_exx_ = 0.0;         // resolved EXX cutoff (Ry)
    bool ecutexx_user_set_ = false; // gates the small-grid fallback warnings
    int exx_batch_size_ = 0;        // band chunk width, 0 = all bands
    bool exxace_ = false;
    int my_rank_ = 0; //!< World rank for pool broadcasts and one-time reports.

    //! Set up the global q mesh and inter-pool FFT redistribution on first use.
    void init_pool_grid() const;
    //! Reconstruct full-BZ q-point descriptors from IBZ stars when symmetry reduction is active.
    void init_full_q() const;
    //! Compute the aliasing-free minimum FFT box covering rotated full-BZ source orbitals.
    void symm_grid_shape(int *shape) const;
    //! Choose a symmetry-compatible EXX FFT box (returning true when handled for reduced-k).
    bool set_symm_grid() const;
    //! Materialize one real-space source orbital for a q-point (unrotated when qp is null or identity).
    T *rot_src_wfc(const ExxQPoint *qp, int rep_local_spin, const T *source_pw) const;
    //! Symmetrize the exchange stress tensor when computed from IBZ target k-points.
    void symm_exx_stress(ModuleBase::matrix *sigma) const;

    //! Evaluate the potential at Q=0 once per target geometry.
    void init_zero_pot();

    //! Fill the signed exchange potential for one target and one source point.
    void get_exx_potential(
        const int ik, const ModuleBase::Vector3<double> &q_c, const ModuleBase::Vector3<double> &q_d) const;

    //! Return the sampled zero weight and accumulate the scalar or six stress components.
    template <bool Stress>
    double gygi_sum(const int ik, double *sum) const;

    //! Stress kernel at Q=0 without the common factor 4 pi e^2.
    Tensor stress_q0(const int ik) const;

    //! Fill six contiguous columns for the contraction with the weighted sum of |rho_ij(G)|^2.
    void stress_kernel(
        const int ik,
        const ModuleBase::Vector3<double> &q_c,
        const ModuleBase::Vector3<double> &q_d,
        const Tensor &zero,
        double *kernel) const;

    //! Fill the 3 Cartesian components of dV_EXX/dk (Ry*bohr^4) laid out as kernel[dir * npw + ig].
    void velocity_kernel(
        const int ik,
        const ModuleBase::Vector3<double> &q_c,
        const ModuleBase::Vector3<double> &q_d,
        Real *kernel) const;

    //! Expand the three derivative kernels onto the local FFT box when dense kernels are used.
    void prepare_velocity_kernel(const ct::Tensor &vel_kernel_dev, ct::Tensor *box_vel_kernel) const;

    //! Accumulate one real-space source orbital weighted by source_wg / spin_deg into all 3 velocity directions.
    void add_source_velocity(
        const int nbands,
        const Real weight,
        const ct::Tensor &vel_kernel_dev,
        const ct::Tensor &box_vel_kernel,
        ct::Tensor *vel_rho,
        ct::Tensor *fock_dir) const;

    //! Transform and accumulate all 3 real-space EXX velocity directions with the given output scale.
    void project_fock_dir(
        const int ik,
        const int nbands,
        const int width,
        const Real scale,
        ct::Tensor *fock_dir,
        T *output) const;

    //! Copy SCF orbitals before the eigensolver updates them.
    void copy_source_psi(const psi::Psi<T, Device> &source_psi);

    //! Zero the unused plane-wave coefficients of each source spin component.
    void zero_source_pad();

    //! Build ACE projectors and optionally compute the exchange energy from the diagonal of M.
    void construct_ace(double *exx);
    //! Factor -M and form the projector bras for one k point.
    void build_projectors(const int ik, double *trace);
    //! Replace the positive eigenvectors by Q_+ times the inverse square roots of the eigenvalues.
    int scale_eigenvectors(const int ik);
    //! Compute the pool-summed overlaps for application or energy.
    void ace_overlaps(
        const int ik,
        const int count,
        const int width,
        const T *target) const;

    //! Read a band of the frozen source in k-point-major order.
    const T *get_pw(const int iq, const int ib) const;

    //! Visit each contributing q point with its Coulomb kernel and occupied band indices.
    template <typename Action>
    bool for_each_q(
        const int ik,
        const int nbands,
        const int nbasis,
        const T *target,
        const Action &action) const;

    //! Evaluate direct exchange from pair densities in reciprocal space.
    double direct_energy(const psi::Psi<T, Device> &target, const ModuleBase::matrix &weights) const;

    //! Collect non-negligible band indices in their original order.
    static void active_bands(const ModuleBase::matrix &wg, const int ik, std::vector<int> *bands);

    //! View consecutive target orbitals directly and pack separated runs into packed_psi_.
    const T *active_targets(const T *psi_k, const int width, const std::vector<int> &bands) const;

    //! Accumulate the weighted |rho_ij(G)|^2 for a single real-space source orbital.
    void add_pair_rho2(
        const int count,
        const double *weights,
        const T *orbital,
        const double source_weight,
        double *rho2) const;

    /**
     * @brief Sum the occupation-weighted |rho_ij(G)|^2 for one same-spin (k, q) pair.
     * @param local_q Source index on its owning pool, or -1 on other pools.
     * @param send_pool Pool sending the orbital, or -1 for a local pair.
     * @param psi_q Source orbitals on the owning pool, null on other pools.
     * @param count Number of cached target bands, zero on idle pools.
     * @param rho2 Pre-zeroed output on the target device.
     */
    void cal_kq_rho2(
        const int ik,
        const int local_q,
        const int send_pool,
        const T *psi_q,
        const int width,
        const std::vector<int> &bands,
        const double *source_wg,
        const double source_scale,
        const ExxQPoint *qpoint,
        const int count,
        const double *target_wg,
        double *rho2) const;

    //! Trace the compressed operator over the target orbitals.
    double ace_energy(const psi::Psi<T, Device> &target, const ModuleBase::matrix &weights) const;

    void act_op(
        const int ik,
        const int nbands,
        const int nbasis,
        const T *tmpsi_in,
        T *tmhpsi) const;

    //! Collect one spin channel of the supplied local occupations in geometric q order.
    bool gather_bands(
        const int spin,
        const ModuleBase::matrix &wg,
        ModuleBase::matrix *weights,
        std::vector<std::vector<int>> *bands) const;

#ifdef __MPI
    //! Transfer a single source orbital. Pitch is the distance between spin components.
    void transfer_source(const int owner, T *orbital, const std::size_t pitch) const;
#endif

    //! All pools transfer sources in the same order, including pools without a target in this round.
    void act_op_kpar(
        const int ik,
        const int spin,
        const bool active,
        const ModuleBase::matrix &weights,
        const std::vector<std::vector<int>> &bands);

    void act_op_ace(
        const int ik,
        const int nbands,
        const int nbasis,
        const T *tmpsi_in,
        T *tmhpsi) const;

    // real space memory
    mutable T *psi_mq_real = nullptr;
    mutable ct::Tensor psi_rot_real_{dtype_, device_, {0}};
    //! Real-space orbitals, indexed by component, physical band and local grid point.
    mutable ct::Tensor targets_{dtype_, device_, {0, 0, 0}};
    mutable ct::Tensor fock_real_{dtype_, device_, {0, 0, 0}};
    mutable ct::Tensor box_pot_{ct::DataTypeToEnum<Real>::value, device_, {0}};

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
    //! Physical bands per FFT batch. Distributed transforms process one band at a time.
    int exx_band_chunk(const int nbands) const;
    int exx_grid_size() const { return exx_sg_ok ? sg_nxyz : wfcpw->nrxx; }
    //! Maps into the local FFT box. CUDA full grids reuse the basis maps.
    const int *active_map_rho() const;
    const int *active_map_wfc(const ModulePW::PW_Basis_K &basis, int ik) const;
    //! Cache both components of all targets on the active grid.
    void cache_targets(
        const int ik,
        const int nbands,
        const int width,
        const T *target) const;
    //! Transform one source band using its own plane-wave stride.
    void wfc_to_real_exx(const T *source, const int iq) const;
    //! Accumulate one weighted source into all real-space target bands.
    void add_source(const int nbands, const Real weight, const T *source_real) const;
    //! Reuse the construction states and accumulate both directions of each same-k pair.
    void add_same_k(const int ik, const std::vector<int> &bands, const double spin_deg) const;
    //! Convolve one cached source with the target bands in [begin, end).
    void add_pair_range(
        const int j,
        const int begin,
        const int end,
        const int chunk) const;
    //! Use compact products on sparse CPU grids.
    bool compact_kernel() const;
    //! Expand the kernel once per k-point pair on dense local grids.
    void prepare_kernel() const;
    const T *pair_potential(
        const int start,
        const int count,
        const std::size_t spin_stride,
        const T *source,
        const std::size_t source_stride) const;
    //! Project each component once after summing over all sources.
    void project_fock(
        const int ik,
        const int nbands,
        const int width,
        T *output) const;
    //! Form a scalar density per pair and transform it to the FFT box or distributed basis.
    T *pair_densities(
        const int start,
        const int count,
        const std::size_t spin_stride,
        const T *source,
        const std::size_t source_stride) const;

    // Small EXX FFT grid sized for the wavefunction products and projection
    // onto the retained exchange and wavefunction bases. ecut_exx controls
    // the exchange basis independently of this FFT size.
    // Available on CPU and CUDA; on ROCm the GPU path keeps the full grid
    // (exx_sg_ok stays false there).
    void setup_exx_small_grid() const;
    //! Map the retained exchange and orbital Miller indices to the selected box.
    void setup_grid_maps() const;
    //! Build the orbital map for one basis on the active FFT grid.
    ct::Tensor build_wfc_map(
        const ModulePW::PW_Basis_K &basis,
        int nx,
        int ny,
        int nz) const;
    mutable bool exx_sg_init = false;
    mutable bool exx_sg_ok = false;
    mutable int sg_nx = 0, sg_ny = 0, sg_nz = 0, sg_nxyz = 0;
    mutable ct::Tensor rho_map_{ct::DataType::DT_INT, device_, {0}};
    mutable ct::Tensor target_map_{ct::DataType::DT_INT, device_, {0}};
    mutable ct::Tensor source_map_{ct::DataType::DT_INT, device_, {0}}; //!< Only for a distinct source basis.

    //! The grid is fixed for the operator's lifetime, so only the batch width varies.
    mutable std::map<int, void *> fft_plans_;
    mutable T *dens_box_batch = nullptr; // band-chunk * nxyz box buffer
    mutable int exx_batch_alloc = 0;     // capacity of the shared work buffers in bands

    //! Size the workspace and release obsolete plan widths once per target k point.
    void ensure_exx_batch(const int nbands) const;
    //! Create each FFT plan on first use.
    void *batch_plan(const int count) const;
    T *density_real = nullptr;
    // density recip space memory
    T *density_recip = nullptr;
    Real *pot = nullptr;
    Real *host_pot_ = nullptr; //!< Reusable pinned host buffer for GPU potential transfers.

    Device *ctx = nullptr;

    using setmem_complex_op = base_device::memory::set_memory_op<T, Device>;
    using resmem_complex_op = base_device::memory::resize_memory_op<T, Device>;
    using delmem_complex_op = base_device::memory::delete_memory_op<T, Device>;
    using syncmem_complex_op = base_device::memory::synchronize_memory_op<T, Device, Device>;
    using resmem_real_op = base_device::memory::resize_memory_op<Real, Device>;
    using delmem_real_op = base_device::memory::delete_memory_op<Real, Device>;
    using gemm_complex_op = ModuleBase::gemm_op<T, Device>;
    using lapack_potrf = container::kernels::lapack_potrf<T, ct_Device>;
    using lapack_trtri = container::kernels::lapack_trtri<T, ct_Device>;

    bool gamma_extrapolation = true;
};

extern template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
extern template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
extern template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
extern template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace hamilt

#endif // OPEXXPW_H
