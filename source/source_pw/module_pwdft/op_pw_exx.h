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
//! Skip negligible occupations while retaining the sign of all other weights.
inline bool skip_exx_band(const double weight) { return std::abs(weight) < 1e-12; }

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
    const CoulombParam coulomb_param_;

    //! Global source coordinates for multi-pool ACE, shared by both spin channels.
    std::vector<ModuleBase::Vector3<double>> qvec_c_;
    std::vector<ModuleBase::Vector3<double>> qvec_d_;
    //! Time-reversal (-q) unfolding metadata for symmetry=0 (collinear spins only).
    std::vector<bool> has_tr_;
    std::vector<ModuleBase::Vector3<double>> q_tr_c_;
    std::vector<ModuleBase::Vector3<double>> q_tr_d_;
    std::vector<std::array<int, 3>> tr_shift_;
    bool has_tr_any_ = false;
#ifdef __MPI
    std::unique_ptr<exx_grid::SlabExchange<T, Device>> slabs_;
    mutable std::vector<T> bcast_host_; //!< Host staging for one orbital when MPI needs it.
#endif
    //! Auxiliary corrections indexed by local target k point and Coulomb component.
    std::vector<std::vector<double>> fock_div_;
    std::vector<std::vector<double>> erfc_div_;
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
    Real tpiba = 0;

    // INPUT/runtime configuration snapshotted at construction, so the
    // operator never touches the global parameter objects itself
    int nspin_ = 1;
    int npol_ = 1;                  //!< Spinor components per physical band.
    double ecut_exx_ = 0.0;         // resolved EXX cutoff (Ry)
    bool ecutexx_user_set_ = false; // gates the small-grid fallback warnings
    int exx_batch_size_ = 0;        // band chunk width, 0 = all bands
    bool exxace_ = false;
    int my_rank_ = 0; //!< World rank for pool broadcasts and one-time reports.

    //! Collect the source coordinates and compute the zero-mode corrections together.
    void init_source_grid();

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

    //! Whether global IBZ source point q carries a distinct time-reversal partner -q.
    bool tr_partner(const int q) const { return static_cast<std::size_t>(q) < has_tr_.size() && has_tr_[q]; }

    //! Evaluate direct exchange from pair densities in reciprocal space.
    double direct_energy(const psi::Psi<T, Device> &target, const ModuleBase::matrix &weights) const;

    //! Trace the compressed operator over the target orbitals.
    double ace_energy(const psi::Psi<T, Device> &target, const ModuleBase::matrix &weights) const;

    void act_op(
        const int ik,
        const int nbands,
        const int nbasis,
        const T *tmpsi_in,
        T *tmhpsi) const;

    //! Collect one spin channel of source occupations once per ACE rebuild.
    bool gather_bands(const int spin, ModuleBase::matrix *weights, std::vector<std::vector<int>> *bands) const;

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
    T *psi_mq_real = nullptr;
    //! Real-space orbitals, indexed by component, physical band and local grid point.
    mutable ct::Tensor targets_{dtype_, device_, {0, 0, 0}};
    mutable ct::Tensor fock_real_{dtype_, device_, {0, 0, 0}};
    mutable ct::Tensor box_pot_{ct::DataTypeToEnum<Real>::value, device_, {0}};
    mutable ct::Tensor pot_tr_{ct::DataTypeToEnum<Real>::value, device_, {0}};
    mutable ct::Tensor box_pot_tr_{ct::DataTypeToEnum<Real>::value, device_, {0}};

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
    //! Conjugate psi_mq_real in-place (with optional reciprocal shift G0) to form u_{m,-q+G0}.
    void conjugate_source(const std::array<int, 3> &shift) const;
    //! Accumulate one weighted source into all real-space target bands.
    void add_source(
        const int nbands,
        const Real weight,
        const Real *pot_in,
        const Real *box_pot_in) const;
    //! Reuse the construction states and accumulate both directions of each same-k pair.
    void add_same_k(
        const int ik,
        const std::vector<int> &bands,
        const double spin_deg,
        const Real pair_scale) const;
    //! Convolve one cached source with the target bands in [begin, end).
    void add_pair_range(
        const int j,
        const int begin,
        const int end,
        const int chunk) const;
    //! Use compact products on sparse CPU grids.
    bool compact_kernel() const;
    //! Expand the kernel once per k-point pair on dense local grids.
    void prepare_kernel(const Real *pot_in, ct::Tensor *box_pot_out) const;
    const T *pair_potential(
        const int start,
        const int count,
        const std::size_t spin_stride,
        const T *source,
        const std::size_t source_stride,
        const Real *pot_in,
        const Real *box_pot_in) const;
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

template <typename Real, typename Device>
void get_exx_potential(
    const int *nmp,
    const ModulePW::PW_Basis_K *wfcpw,
    ModulePW::PW_Basis *rhopw_dev,
    Real *pot,
    double tpiba,
    bool gamma_extrapolation,
    int ik,
    const ModuleBase::Vector3<double> &q_c,
    const ModuleBase::Vector3<double> &q_d,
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
    const ModuleBase::Vector3<double> &q_c,
    const ModuleBase::Vector3<double> &q_d,
    const CoulombParam &coulomb_param_in);

/**
 * @brief Detect time-reversal (-q) partners folded into IBZ source points (symmetry=0).
 */
void build_tr_partners(
    const K_Vectors &source_points,
    const ModuleBase::Matrix3 &latvec,
    const ModuleBase::Matrix3 &G,
    const int nspin,
    const std::vector<ModuleBase::Vector3<double>> &qvec_d,
    std::vector<bool> *has_tr,
    std::vector<ModuleBase::Vector3<double>> *q_tr_c,
    std::vector<ModuleBase::Vector3<double>> *q_tr_d,
    std::vector<std::array<int, 3>> *tr_shift);

/**
 * @brief Calculate weighted auxiliary corrections for each local target k point.
 * @param source_cutoff Wavefunction cutoff in units of tpiba squared (PW_Basis_K::gk_ecut).
 * @param exchange_cutoff Pair-density cutoff in Ry.
 */
void cal_exx_divs(
    const CoulombParam &coulomb_param,
    const K_Vectors &source_points,
    const std::vector<ModuleBase::Vector3<double>> &qvec_c,
    const std::vector<ModuleBase::Vector3<double>> &qvec_d,
    const std::vector<bool> &has_tr,
    const std::vector<ModuleBase::Vector3<double>> &q_tr_c,
    const std::vector<ModuleBase::Vector3<double>> &q_tr_d,
    const ModulePW::PW_Basis_K &target_basis,
    const ModulePW::PW_Basis &rho_basis,
    const double &source_cutoff,
    const double &exchange_cutoff,
    const bool &gamma_extrapolation,
    const double &omega,
    const int &nspin,
    const int &my_rank,
    std::vector<std::vector<double>> *fock_div,
    std::vector<std::vector<double>> *erfc_div);

} // namespace hamilt

#endif // OPEXXPW_H
