#include "op_pw_exx.h"

#include "source_base/constants.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/parallel_comm.h" // use KP_WORLD
#include "source_base/parallel_common.h"
#include "source_base/parallel_device.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_cell/klist.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_hamilt/operator.h"
#include "source_psi/psi.h"
#include "source_pw/module_pwdft/kernels/cal_density_real_op.h"
#include "source_pw/module_pwdft/kernels/exx_batch_op.h"
#include "source_pw/module_pwdft/kernels/exx_cal_energy_op.h"
#include "source_pw/module_pwdft/kernels/mul_potential_op.h"
#include "source_pw/module_pwdft/kernels/vec_mul_cx_op.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>

namespace hamilt
{
namespace exx_grid
{
#ifdef __MPI
// Transfer source orbitals between MPI k-point pools with unequal process counts.
// Their FFT slab partitions differ, so each rank receives the pieces covering its own z range.
template <typename T, typename Device>
class SlabExchange
{
  private:
    const ModulePW::PW_Basis &basis_;
    const Parallel_Kpoints &pools_;
    std::vector<int> z_offset_;
    std::vector<int> z_count_;
    std::vector<int> send_counts_;
    std::vector<int> recv_counts_;
    std::vector<int> send_displs_;
    std::vector<int> recv_displs_;
    std::vector<T> local_;
    std::vector<T> send_;
    std::vector<T> recv_;

  public:
    SlabExchange(const ModulePW::PW_Basis &basis, const Parallel_Kpoints &pools) : basis_(basis), pools_(pools)
    {
        const std::size_t send_size = static_cast<std::size_t>(basis.nrxx) * (pools.kpar - 1);
        const std::size_t max_displ = static_cast<std::size_t>(std::numeric_limits<int>::max());
        if (send_size > max_displ)
        {
            ModuleBase::WARNING_QUIT(
                "SlabExchange",
                "EXX transfer between unequal k-point pools exceeds the MPI_Alltoallv integer displacement limit");
        }
        const int nproc = pools.nproc;
        const int rank = pools.get_startpro_pool(pools.my_pool) + basis.poolrank;
        std::vector<int> starts(nproc, 0);
        std::vector<int> sizes(nproc, 0);
        // For unequal MPI k-point pools, collect each rank's actual z range to determine where orbital data belong.
        starts[rank] = basis.startz_current;
        sizes[rank] = basis.nplane;
        Parallel_Reduce::reduce_all(starts.data(), nproc);
        Parallel_Reduce::reduce_all(sizes.data(), nproc);
        z_offset_.resize(nproc);
        z_count_.resize(nproc);
        send_counts_.resize(nproc);
        recv_counts_.resize(nproc);
        send_displs_.resize(nproc);
        recv_displs_.resize(nproc);
        // Match overlapping z layers for redistribution between unequal MPI k-point pools.
        for (int peer = 0; peer < nproc; ++peer)
        {
            const int begin = std::max(basis.startz_current, starts[peer]);
            const int end = std::min(basis.startz_current + basis.nplane, starts[peer] + sizes[peer]);
            z_offset_[peer] = begin - basis.startz_current;
            z_count_[peer] = std::max(0, end - begin);
        }
        if (!std::is_same<Device, base_device::DEVICE_CPU>::value)
        {
            local_.resize(basis.nrxx);
        }
        // Size the unequal-pool transfer buffer for one copy of the local slab per receiving k-point pool.
        send_.resize(send_size);
        recv_.resize(basis.nrxx);
    }

    void set_source(const int source_pool)
    {
        // Select the sending ranks for unequal MPI k-point pools using the source pool's actual world-rank range.
        const int first = pools_.get_startpro_pool(source_pool);
        int end = pools_.nproc;
        if (source_pool + 1 < pools_.kpar)
        {
            end = pools_.get_startpro_pool(source_pool + 1);
        }
        int sent = 0;
        int received = 0;
        const bool is_source = pools_.my_pool == source_pool;
        for (int peer = 0; peer < pools_.nproc; ++peer)
        {
            const int count = basis_.nxy * z_count_[peer];
            const bool peer_is_source = peer >= first && peer < end;
            // During unequal-pool redistribution, keep the source pool's existing slabs and send only to other pools.
            send_counts_[peer] = is_source && !peer_is_source ? count : 0;
            recv_counts_[peer] = !is_source && peer_is_source ? count : 0;
            send_displs_[peer] = sent;
            recv_displs_[peer] = received;
            sent += send_counts_[peer];
            received += recv_counts_[peer];
        }
    }

    void transfer(T *slab)
    {
        // For unequal-pool transfers, CPU packing and unpacking use the orbital array directly to save copies.
        T *local = slab;
        const int send_size = send_displs_.back() + send_counts_.back();
        if (!std::is_same<Device, base_device::DEVICE_CPU>::value)
        {
            local = local_.data();
            if (send_size > 0)
            {
                base_device::memory::synchronize_memory_op<T, base_device::DEVICE_CPU, Device>()(
                    local, slab, basis_.nrxx);
            }
        }
        // Pack the z intervals needed by unequal MPI k-point pools into one contiguous message per peer.
        for (int peer = 0; peer < pools_.nproc; ++peer)
        {
            if (send_counts_[peer] == 0)
            {
                continue;
            }
            for (int xy = 0; xy < basis_.nxy; ++xy)
            {
                const T *from = local + xy * basis_.nplane + z_offset_[peer];
                T *to = send_.data() + send_displs_[peer] + xy * z_count_[peer];
                std::copy_n(from, z_count_[peer], to);
            }
        }
        Parallel_Common::alltoallv_data(
            send_.data(), send_counts_.data(), send_displs_.data(), recv_.data(), recv_counts_.data(),
            recv_displs_.data(), MPI_COMM_WORLD);
        // Reassemble data from unequal MPI k-point pools in the receiving rank's [xy][local_z] order.
        for (int peer = 0; peer < pools_.nproc; ++peer)
        {
            if (recv_counts_[peer] == 0)
            {
                continue;
            }
            for (int xy = 0; xy < basis_.nxy; ++xy)
            {
                const T *from = recv_.data() + recv_displs_[peer] + xy * z_count_[peer];
                T *to = local + xy * basis_.nplane + z_offset_[peer];
                std::copy_n(from, z_count_[peer], to);
            }
        }
        const int recv_size = recv_displs_.back() + recv_counts_.back();
        if (!std::is_same<Device, base_device::DEVICE_CPU>::value && recv_size > 0)
        {
            base_device::memory::synchronize_memory_op<T, Device, base_device::DEVICE_CPU>()(slab, local, basis_.nrxx);
        }
    }
};
#endif

int fft_dim(const int minimum)
{
    const int factors[3] = {2, 3, 5};
    for (int dim = minimum;; ++dim)
    {
        int remainder = dim;
        for (const int factor : factors)
        {
            while (remainder % factor == 0)
            {
                remainder /= factor;
            }
        }
        if (remainder == 1)
        {
            return dim;
        }
    }
}

void grid_shape(const ModulePW::PW_Basis_K &wfc, const ModulePW::PW_Basis &rho, int *shape)
{
    // Including G=0 gives valid bounds even on a rank with no plane waves.
    int gmin[3] = {0, 0, 0};
    int gmax[3] = {0, 0, 0};
    int hmax[3] = {0, 0, 0};
    for (int ik = 0; ik < wfc.nks; ++ik)
    {
        for (int ig = 0; ig < wfc.npwk[ik]; ++ig)
        {
            const ModuleBase::Vector3<double> g = wfc.getgdirect(ik, ig);
            for (int axis = 0; axis < 3; ++axis)
            {
                const int h = static_cast<int>(std::lround(g[axis]));
                gmin[axis] = std::min(gmin[axis], h);
                gmax[axis] = std::max(gmax[axis], h);
            }
        }
    }
    for (int ig = 0; ig < rho.npw; ++ig)
    {
        for (int axis = 0; axis < 3; ++axis)
        {
            const int h = static_cast<int>(std::lround(rho.gdirect[ig][axis]));
            hmax[axis] = std::max(hmax[axis], std::abs(h));
        }
    }
    for (int axis = 0; axis < 3; ++axis)
    {
        // Every pool uses the same real-space layout for source-orbital broadcasts.
        Parallel_Reduce::reduce_min(gmin[axis]);
        Parallel_Reduce::reduce_max(gmax[axis]);
        Parallel_Reduce::reduce_max(hmax[axis]);
        const int span = gmax[axis] - gmin[axis];
        const int extent = std::max(-gmin[axis], gmax[axis]);
        // Both products require N > span + hmax: omitted pair-density
        // frequencies must not wrap into retained ones, and potential * psi
        // must project correctly onto the wavefunction basis. The other bounds
        // keep the wavefunction and potential mappings individually distinct.
        const int pair_bound = span + hmax[axis];
        const int map_extent = std::max(extent, hmax[axis]);
        const int map_bound = 2 * map_extent;
        const int bound = std::max(pair_bound, map_bound);
        const int minimum = bound + 1;
        shape[axis] = fft_dim(minimum);
    }
}
} // namespace exx_grid

template <typename T, typename Device>
OperatorEXXPW<T, Device>::OperatorEXXPW(
    const int *isk_in,
    const ModulePW::PW_Basis_K *wfcpw_in,
    const ModulePW::PW_Basis *rhopw_in,
    K_Vectors *kv_in,
    const UnitCell *ucell,
    const General_Exx_Info &exx_info,
    const int nspin_in,
    const int kpar_in,
    const int my_rank_in,
    const int my_pool_in)
    : isk(isk_in), wfcpw(wfcpw_in), rhopw(rhopw_in), kv(kv_in), ucell(ucell), separate_loop(exx_info.separate_loop),
      hybrid_alpha(exx_info.hybrid_alpha), coulomb_param(exx_info.coulomb_param), nspin_(nspin_in),
      ecut_exx_(exx_info.ecut_exx), ecutexx_user_set_(exx_info.ecutexx_user_set),
      exx_batch_size_(exx_info.exx_batch_size), exxace_(exx_info.exxace), my_rank_(my_rank_in), my_pool_(my_pool_in)
{
    if (kpar_in != 1 && !exxace_)
    {
        ModuleBase::WARNING_QUIT(
            "OperatorEXXPW", "EXX Calculation does not support k-point parallelism when exxace is set to false");
    }
    source_basis_ = wfcpw_in;
    source_points_ = kv_in;
    gamma_extrapolation = exx_info.gamma_extrapolation;
    bool is_mp = kv_in->get_is_mp();
#ifdef __MPI
    Parallel_Common::bcast_bool(is_mp);
#endif
    if (!is_mp)
    {
        gamma_extrapolation = false;
    }

    this->classname = "OperatorEXXPW";
    this->ctx = nullptr;
    this->cpu_ctx = nullptr;
    this->cal_type = hamilt::calculation_type::pw_exx;

    // allocate real space memory
    // assert(wfcpw->nrxx == rhopw->nrxx);
    resmem_complex_op()(psi_nk_real, wfcpw->nrxx);
    resmem_complex_op()(psi_mq_real, wfcpw->nrxx);
    resmem_complex_op()(density_real, rhopw->nrxx);
    resmem_complex_op()(h_psi_real, rhopw->nrxx);
    // allocate density recip space memory
    resmem_complex_op()(density_recip, rhopw->npw);
    // allocate h_psi recip space memory
    resmem_complex_op()(h_psi_recip, wfcpw->npwk_max);
    // resmem_complex_op()(this->ctx, psi_all_real, wfcpw->nrxx * GlobalV::NBANDS);

    int nks = wfcpw->nks;
    int nk_fac = nspin_ == 2 ? 2 : 1;
    resmem_real_op()(pot, rhopw->npw);

    tpiba = ucell->tpiba;
    Real tpiba2 = tpiba * tpiba;

    // initialize rhopw_dev on the resolved EXX cutoff
    // Pair densities have the wavefunction precision, while the ordinary
    // charge density may retain double precision in a single-precision run.
    const std::string exchange_device = wfcpw->get_device();
    const std::string exchange_precision = wfcpw->get_precision();
    rhopw_dev = new ModulePW::PW_Basis(exchange_device, exchange_precision);
    rhopw_dev->fft_bundle.setfft(exchange_device, exchange_precision);
#ifdef __MPI
    rhopw_dev->initmpi(rhopw->poolnproc, rhopw->poolrank, rhopw->pool_world);
#endif
    // here we can actually use different ecut to init the grids
    rhopw_dev->initgrids(rhopw->lat0, rhopw->latvec, ecut_exx_);
    rhopw_dev->initgrids(rhopw->lat0, rhopw->latvec, rhopw->nx, rhopw->ny, rhopw->nz);
    rhopw_dev->initparameters(rhopw->gamma_only, ecut_exx_, rhopw->distribution_type, rhopw->xprime);
    rhopw_dev->setuptransform();
    rhopw_dev->collect_local_pw();

    cal_exx_divs(
        coulomb_param, *source_points_, *wfcpw, *rhopw_dev, source_basis_->gk_ecut, ecut_exx_, gamma_extrapolation,
        ucell->omega, nspin_, my_rank_, my_pool_, &fock_div_, &erfc_div_);

} // end of constructor

template <typename T, typename Device>
OperatorEXXPW<T, Device>::~OperatorEXXPW()
{
    // use delete_memory_op to delete the allocated pws
    delmem_complex_op()(psi_nk_real);
    delmem_complex_op()(psi_mq_real);
    if (psi_nk_real_cache != nullptr)
    {
        delmem_complex_op()(psi_nk_real_cache);
    }
    if (dens_box_batch != nullptr)
    {
        delmem_complex_op()(dens_box_batch);
        delmem_complex_op()(dens_pw_batch);
        exx_batch_fft_plan_destroy<T, Device>(&exx_fft_plan);
        exx_batch_fft_plan_destroy<T, Device>(&exx_fft_plan1);
    }
    if (sg_map_rho != nullptr)
    {
        delmem_int_op()(sg_map_rho);
    }
    if (sg_map_wfc != nullptr)
    {
        delmem_int_op()(sg_map_wfc);
    }
    if (full_map_rho != nullptr)
    {
        delmem_int_op()(full_map_rho);
    }
    if (full_map_wfc != nullptr)
    {
        delmem_int_op()(full_map_wfc);
    }
    delmem_complex_op()(density_real);
    delmem_complex_op()(h_psi_real);
    delmem_complex_op()(density_recip);
    delmem_complex_op()(h_psi_recip);

    delmem_real_op()(pot);

    delmem_complex_op()(h_psi_ace);
    delmem_complex_op()(psi_h_psi_ace);
    delmem_complex_op()(L_ace);
    for (T *&Xi_ace : Xi_ace_k)
    {
        delmem_complex_op()(Xi_ace);
    }
    Xi_ace_k.clear();
    delete rhopw_dev;
}

template <typename T>
inline bool is_finite(const T &val)
{
    return std::isfinite(val);
}

template <>
inline bool is_finite(const std::complex<float> &val)
{
    return std::isfinite(val.real()) && std::isfinite(val.imag());
}

template <>
inline bool is_finite(const std::complex<double> &val)
{
    return std::isfinite(val.real()) && std::isfinite(val.imag());
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act(
    const int nbands,
    const int nbasis,
    const int npol,
    const T *tmpsi_in,
    T *tmhpsi,
    const int ngk_ik,
    const bool is_first_node) const
{
    if (first_iter)
    {
        return;
    }
    // std::cout << cal_exx_energy_ace(&psi) << " EXX energy" << std::endl;
    // MPI_Abort(MPI_COMM_WORLD, 0);
    // return;

    if (is_first_node)
    {
        setmem_complex_op()(tmhpsi, 0, nbasis * nbands / npol);
    }

    if (exxace_ && this->separate_loop)
    {
        act_op_ace(nbands, nbasis, npol, tmpsi_in, tmhpsi, ngk_ik, is_first_node);
    }
    else
    {
        act_op(nbands, nbasis, npol, tmpsi_in, tmhpsi, ngk_ik, is_first_node);
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::set_source(
    std::unique_ptr<ModulePW::PW_Basis_K> source_basis,
    std::unique_ptr<K_Vectors> source_points,
    const psi::Psi<T, Device> &source_psi,
    ModuleBase::matrix source_weights)
{
    if (exxace_ || gamma_extrapolation || exx_sg_init)
    {
        ModuleBase::WARNING_QUIT(
            "OperatorEXXPW",
            "Independent EXX sources require direct exchange without gamma extrapolation, before FFT initialization");
    }
    if (source_basis->nks != source_points->get_nks() || source_psi.get_nk() != source_basis->nks ||
        source_weights.nr != source_basis->nks || source_weights.nc != source_psi.get_nbands() ||
        source_psi.get_nbasis() != source_basis->npwk_max || source_basis->nx != wfcpw->nx ||
        source_basis->ny != wfcpw->ny || source_basis->nz != wfcpw->nz || source_basis->nrxx != wfcpw->nrxx ||
        source_basis->poolnproc != wfcpw->poolnproc)
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", "Incompatible EXX source dimensions or FFT distribution");
    }
    owned_source_basis_ = std::move(source_basis);
    owned_source_points_ = std::move(source_points);
    owned_source_weights_ = std::move(source_weights);
    source_basis_ = owned_source_basis_.get();
    source_points_ = owned_source_points_.get();
    wg = &owned_source_weights_;
    psi = source_psi;
    cal_exx_divs(
        coulomb_param, *source_points_, *wfcpw, *rhopw_dev, source_basis_->gk_ecut, ecut_exx_, gamma_extrapolation,
        ucell->omega, nspin_, my_rank_, my_pool_, &fock_div_, &erfc_div_);
    q_points.clear();
    first_iter = false;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act_op(
    const int nbands,
    const int nbasis,
    const int npol,
    const T *tmpsi_in,
    T *tmhpsi,
    const int ngk_ik,
    const bool is_first_node) const
{
    ModuleBase::timer::start("OperatorEXXPW", "act_op");

    setmem_complex_op()(h_psi_recip, 0, wfcpw->npwk_max);
    setmem_complex_op()(h_psi_real, 0, rhopw_dev->nrxx);
    setmem_complex_op()(density_real, 0, rhopw_dev->nrxx);
    setmem_complex_op()(density_recip, 0, rhopw_dev->npw);
    setmem_complex_op()(psi_nk_real, 0, wfcpw->nrxx);
    setmem_complex_op()(psi_mq_real, 0, wfcpw->nrxx);

    std::vector<int> q_points = get_q_points(this->ik);
    int nk_fac = nspin_ == 2 ? 2 : 1;
    int nk = source_basis_->nks / nk_fac;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;

    maybe_setup_exx_grid();
    // psi_nk in real space for all bands once per ik, reused over (iq, m)
    cache_psi_nk_real(nbands, nbasis, tmpsi_in, this->ik);

    for (int iq : q_points)
    {
        const int iq_nospin = iq % nk;
        get_exx_potential<Real, Device>(
            source_points_, wfcpw, rhopw_dev, pot, tpiba, gamma_extrapolation, ucell->omega, this->ik, iq_nospin, false,
            this->coulomb_param, fock_div_, erfc_div_);
        for (int m_iband = 0; m_iband < psi.get_nbands(); m_iband++)
        {
            // occupation of the source state (m, iq), not of the target k-point
            double wg_mqb_real = (*wg)(iq, m_iband);
            if (wg_mqb_real < 1e-12)
            {
                continue;
            }

            const T *source_band = get_pw(m_iband, iq);
            if (source_basis_ == wfcpw)
            {
                wfc_to_real_exx(source_band, iq, psi.get_nbasis());
            }
            else
            {
                source_basis_->recip_to_real(ctx, source_band, psi_mq_real, iq);
            }

            // full accumulation weight, hybrid_alpha included
            const Real factor = this->hybrid_alpha * wg_mqb_real / spin_deg;
            apply_fock_all_bands(nbands, nbasis, iq, factor, tmhpsi);

        } // end of m_iband

    } // end of iq

    ModuleBase::timer::end("OperatorEXXPW", "act_op");
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act_op_kpar(
    const int nbands,
    const int nbasis,
    const T *tmpsi_in,
    T *tmhpsi,
    const int ispin,
    const bool has_kpoint) const
{
    ModuleBase::timer::start("OperatorEXXPW", "act_op_kpar");

    setmem_complex_op()(h_psi_recip, 0, wfcpw->npwk_max);
    setmem_complex_op()(h_psi_real, 0, rhopw_dev->nrxx);
    setmem_complex_op()(density_real, 0, rhopw_dev->nrxx);
    setmem_complex_op()(density_recip, 0, rhopw_dev->npw);
    // setmem_complex_op()(psi_all_real, 0, wfcpw->nrxx * GlobalV::NBANDS);
    // std::map<std::pair<int, int>, bool> has_real;
    setmem_complex_op()(psi_nk_real, 0, wfcpw->nrxx);
    setmem_complex_op()(psi_mq_real, 0, wfcpw->nrxx);
    int nqs = kv->get_nkstot_nospin();
    int nspin_fac = nspin_ == 2 ? 2 : 1;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;

    maybe_setup_exx_grid();
    // psi_nk in real space for all bands once per ik, reused over (iq, m);
    // the MPI communication order below is unchanged
    if (has_kpoint)
    {
        cache_psi_nk_real(nbands, nbasis, tmpsi_in, this->ik);
    }
#ifdef __MPI
    std::unique_ptr<exx_grid::SlabExchange<T, Device>> source_transfer;
    // Handle unequal MPI k-point pools: KP_WORLD is null, and source orbitals need FFT slab redistribution.
    if (KP_WORLD == MPI_COMM_NULL)
    {
        source_transfer.reset(new exx_grid::SlabExchange<T, Device>(*wfcpw, kv->para_k));
    }
#endif

    // ik fixed here, select band n
    for (int iq = 0; iq < nqs; iq++)
    {
        // for \psi_nk, get the pw of iq and band m
        get_exx_potential<Real, Device>(
            kv, wfcpw, rhopw_dev, pot, tpiba, gamma_extrapolation, ucell->omega, this->ik, iq, false,
            this->coulomb_param, fock_div_, erfc_div_);

        // decide which pool does the iq belong to
        int iq_pool = kv->para_k.whichpool[iq];
        int iq_loc = iq - kv->para_k.startk_pool[iq_pool];
        int iq_loc_spin = iq_loc;
        if (ispin == 1)
        {
            iq_loc_spin += wfcpw->nks / nspin_fac;
        }

        // Weighted occupations from the pool owning the source k point.
        const int nb = psi.get_nbands();
        const int occupation_count = nb;
        std::vector<double> occ_q(occupation_count);
        if (iq_pool == my_pool_)
        {
            for (int m = 0; m < nb; m++)
            {
                occ_q[m] = (*wg)(iq_loc_spin, m);
            }
        }
#ifdef __MPI
        const int source_rank = kv->para_k.get_startpro_pool(iq_pool);
        Parallel_Common::bcast_dev<double, base_device::DEVICE_CPU>(
            occ_q.data(), occupation_count, MPI_COMM_WORLD, source_rank);
        if (source_transfer)
        {
            // Prepare unequal-pool redistribution once per source k point, reusing the counts for all its bands.
            source_transfer->set_source(iq_pool);
        }
#endif

        for (int m_iband = 0; m_iband < nb; m_iband++)
        {
            const double wg_mqb = occ_q[m_iband];
            if (wg_mqb < 1e-12)
            {
                continue;
            }

            if (iq_pool == my_pool_)
            {
                wfc_to_real_exx(get_pw(m_iband, iq_loc_spin), iq_loc, nbasis);
            }
#ifdef __MPI
            if (source_transfer)
            {
                // Redistribute this orbital between unequal MPI k-point pools. Idle target pools also participate.
                source_transfer->transfer(psi_mq_real);
            }
            else
            {
                // Equal-sized pools give corresponding ranks identical FFT slabs, allowing a direct broadcast.
                const int grid_size = exx_grid_size();
                Parallel_Common::bcast_dev<T, Device>(psi_mq_real, grid_size, KP_WORLD, iq_pool);
            }
#endif

            const Real factor = this->hybrid_alpha * wg_mqb / spin_deg;
            if (has_kpoint)
            {
                apply_fock_all_bands(nbands, nbasis, iq, factor, tmhpsi);
            }

        } // end of m_iband

    } // end of iq

    ModuleBase::timer::end("OperatorEXXPW", "act_op_kpar");
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::maybe_setup_exx_grid() const
{
    if (exx_sg_init)
    {
        return;
    }
#if !defined(__CUDA)
    // the small-grid/batched path on GPU is implemented for CUDA only; on
    // ROCm builds the GPU instantiation keeps the full-grid path
    if (!std::is_same<Device, base_device::DEVICE_CPU>::value)
    {
        exx_sg_init = true;
        return;
    }
#endif
    if (source_basis_ != wfcpw)
    {
        exx_sg_init = true;
        return;
    }
    setup_exx_small_grid();
    if (std::is_same<Device, base_device::DEVICE_CPU>::value && !exx_sg_ok)
    {
        // the GPU bases own these maps as ig2ixyz*; the CPU batched path
        // needs host-built ones for the full grid
        setup_full_grid_maps();
    }
}

template <typename T, typename Device>
bool OperatorEXXPW<T, Device>::exx_grid_active() const
{
    if (source_basis_ != wfcpw)
    {
        return false;
    }
#if !defined(__CUDA)
    if (!std::is_same<Device, base_device::DEVICE_CPU>::value)
    {
        return false; // ROCm GPU
    }
#endif
    // the map-based FFT path needs the whole box local to this rank; the
    // small grid additionally cuts the FFT work, the full-grid path mainly
    // keeps the code path unified
    return exx_sg_ok ||
           (wfcpw->nrxx == rhopw_dev->nrxx && wfcpw->nxyz == rhopw_dev->nxyz && wfcpw->nrxx == wfcpw->nxyz);
}

template <typename T, typename Device>
int OperatorEXXPW<T, Device>::exx_band_chunk(const int nbands) const
{
    if (exx_batch_size_ > 0 && exx_batch_size_ < nbands)
    {
        return exx_batch_size_;
    }
    return nbands;
}

template <typename T, typename Device>
const int *OperatorEXXPW<T, Device>::active_map_rho() const
{
    if (exx_sg_ok)
    {
        return sg_map_rho;
    }
#if defined(__CUDA)
    if (std::is_same<Device, base_device::DEVICE_GPU>::value)
    {
        return rhopw_dev->ig2ixyz_gpu;
    }
#endif
    return full_map_rho;
}

template <typename T, typename Device>
const int *OperatorEXXPW<T, Device>::active_map_wfc(const int ik) const
{
    if (exx_sg_ok)
    {
        return sg_map_wfc + ik * wfcpw->npwk_max;
    }
#if defined(__CUDA)
    if (std::is_same<Device, base_device::DEVICE_GPU>::value)
    {
        return wfcpw->ig2ixyz_k + ik * wfcpw->npwk_max;
    }
#endif
    return full_map_wfc + ik * wfcpw->npwk_max;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::cache_psi_nk_real(
    const int nbands,
    const int nbasis,
    const T *psi_in,
    const int ik) const
{
    if (psi_nk_cache_size < nbands)
    {
        // resize_memory_op frees the old block itself
        resmem_complex_op()(psi_nk_real_cache, nbands * exx_grid_size());
        psi_nk_cache_size = nbands;
    }
    if (exx_grid_active())
    {
        // scatter the PW coefficients into the active box and do batched
        // backward FFTs (unnormalized, like recip_to_real), one band chunk
        // at a time; the full cache stays valid for reuse over (iq, m)
        const int chunk = exx_band_chunk(nbands);
        for (int n0 = 0; n0 < nbands; n0 += chunk)
        {
            const int bn = std::min(chunk, nbands - n0);
            ensure_exx_batch(bn);
            T *cache_n = psi_nk_real_cache + n0 * exx_grid_size();
            setmem_complex_op()(cache_n, 0, bn * exx_grid_size());
            exx_batch_scatter_wfc<T, Device>(
                bn, wfcpw->npwk[ik], exx_grid_size(), active_map_wfc(ik), psi_in + n0 * nbasis, nbasis, cache_n);
            exx_batch_fft_exec<T, Device>(exx_fft_plan, cache_n, false);
        }
        return;
    }
    for (int n = 0; n < nbands; n++)
    {
        wfcpw->recip_to_real(ctx, psi_in + n * nbasis, psi_nk_real_cache + n * wfcpw->nrxx, ik);
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::wfc_to_real_exx(const T *psi_m, const int iq, const int psi_stride) const
{
    if (exx_grid_active())
    {
        // scatter + backward FFT on the active grid
        setmem_complex_op()(psi_mq_real, 0, exx_grid_size());
        exx_batch_scatter_wfc<T, Device>(
            1, wfcpw->npwk[iq], exx_grid_size(), active_map_wfc(iq), psi_m, psi_stride, psi_mq_real);
        exx_batch_fft_exec<T, Device>(exx_fft_plan1, psi_mq_real, false);
        return;
    }
    wfcpw->recip_to_real(ctx, psi_m, psi_mq_real, iq);
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::apply_fock_all_bands(
    const int nbands,
    const int nbasis,
    const int iq,
    const Real factor,
    T *tmhpsi) const
{
    if (exx_grid_active())
    {
        apply_exx_nbatched(nbands, nbasis, psi_mq_real, factor, tmhpsi);
        return;
    }
    for (int n = 0; n < nbands; n++)
    {
        const T *nk_real = psi_nk_real_cache + n * wfcpw->nrxx;

        // direct multiplication in real space, \psi_nk(r) * \psi_mq(r)
        cal_density_recip(nk_real, psi_mq_real, ucell->omega);

        // multiply the density with the potential in recip space
        multiply_potential(density_recip, this->ik, iq);

        // bring the potential back to real space
        rho_recip2real(density_recip, density_real);

        vec_mul_vec_complex_op<T, Device>()(density_real, psi_mq_real, density_real, wfcpw->nrxx);

        wfcpw->real_to_recip(ctx, density_real, tmhpsi + n * nbasis, this->ik, true, factor);
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::prepare_pair_densities(const int start, const int count) const
{
    if (exx_grid_active())
    {
        // pair densities of one band chunk in one batched round, rhopw_dev G-space
        dens_chunk_base = start;
        ensure_exx_batch(count);
        calc_density_pw_nbatched(count, psi_nk_real_cache + start * exx_grid_size(), psi_mq_real);
    }
}

template <typename T, typename Device>
const T *OperatorEXXPW<T, Device>::pair_density(const int n) const
{
    if (exx_grid_active())
    {
        return dens_pw_batch + (n - dens_chunk_base) * rhopw_dev->npw;
    }
    cal_density_recip(psi_nk_real_cache + n * wfcpw->nrxx, psi_mq_real, ucell->omega);
    return density_recip;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::setup_exx_small_grid() const
{
    exx_sg_init = true;
    exx_sg_ok = false;

    const bool user_set = ecutexx_user_set_;
    const double ecut_exx = ecut_exx_;

#ifdef __MPI
    // Use a common full FFT grid for unequal MPI k-point pools so redistributed slabs share the same sample points.
    // This also applies to single-rank pools that could otherwise select a smaller local grid.
    if (KP_WORLD == MPI_COMM_NULL)
    {
        return;
    }
#endif
    if (rhopw->poolnproc != 1)
    {
        if (user_set && my_rank_ == 0)
        {
            ModuleBase::WARNING(
                "OperatorEXXPW", "ecutexx is set but the FFT box is distributed over the plane-wave pool; "
                                 "the small-grid EXX path needs a local box, so EXX stays on the full grid");
        }
        return; // batched path assumes the whole box is local
    }

    // Only single-rank pools need small-grid sizing; all such pools participate in the bounds reductions.
    // ecut_exx selects the exchange basis; products determine the FFT size.
    int shape[3] = {0, 0, 0};
    exx_grid::grid_shape(*wfcpw, *rhopw_dev, shape);
    // The small grid must be strictly smaller than the wavefunction box:
    // psi_mq_real and psi_nk_real hold wfcpw->nrxx entries, so any larger
    // box would overflow them. Compare volumes, not individual dimensions.
    const long long sg_volume = static_cast<long long>(shape[0]) * shape[1] * shape[2];
    if (sg_volume >= wfcpw->nrxx)
    {
        if (user_set && my_rank_ == 0)
        {
            ModuleBase::WARNING(
                "OperatorEXXPW", "EXX products require an FFT grid at least as large as the allocated box; "
                                 "EXX uses the full grid");
        }
        return; // no gain over the current grid
    }
    sg_nx = shape[0];
    sg_ny = shape[1];
    sg_nz = shape[2];
    sg_nxyz = sg_nx * sg_ny * sg_nz;

    // Remap a box index of the (nx, ny, nz) grid to the small grid, going
    // through the Miller indices (both boxes are centered at G=0).
    auto remap =
        [](const int idx, const int nx, const int ny, const int nz, const int tnx, const int tny, const int tnz)
    {
        const int iz = idx % nz;
        const int iy = (idx / nz) % ny;
        const int ix = idx / (ny * nz);
        const int hx = ix >= nx / 2 + 1 ? ix - nx : ix;
        const int hy = iy >= ny / 2 + 1 ? iy - ny : iy;
        const int hz = iz >= nz / 2 + 1 ? iz - nz : iz;
        const int tx = hx < 0 ? hx + tnx : hx;
        const int ty = hy < 0 ? hy + tny : hy;
        const int tz = hz < 0 ? hz + tnz : hz;
        return tz + ty * tnz + tx * tny * tnz;
    };

    // rho map: rhopw_dev G-vectors (box = wfcpw/rhopw grid) -> small box
    const int npw_rho = rhopw_dev->npw;
    std::vector<int> host_map(npw_rho);
    std::vector<int> host_ig2ixyz(npw_rho);
    if (rhopw_dev->ig2ixyz_gpu != nullptr)
    {
        syncmem_int_d2h_op()(host_ig2ixyz.data(), rhopw_dev->ig2ixyz_gpu, npw_rho);
    }
    else
    {
        // host basis without ig2ixyz: rebuild the big-box index from the
        // Miller indices (gdirect holds integer values as doubles)
        for (int ig = 0; ig < npw_rho; ig++)
        {
            const int hx = static_cast<int>(std::lround(rhopw_dev->gdirect[ig].x));
            const int hy = static_cast<int>(std::lround(rhopw_dev->gdirect[ig].y));
            const int hz = static_cast<int>(std::lround(rhopw_dev->gdirect[ig].z));
            const int ix = hx < 0 ? hx + wfcpw->nx : hx;
            const int iy = hy < 0 ? hy + wfcpw->ny : hy;
            const int iz = hz < 0 ? hz + wfcpw->nz : hz;
            host_ig2ixyz[ig] = iz + iy * wfcpw->nz + ix * wfcpw->ny * wfcpw->nz;
        }
    }
    for (int ig = 0; ig < npw_rho; ig++)
    {
        host_map[ig] = remap(host_ig2ixyz[ig], wfcpw->nx, wfcpw->ny, wfcpw->nz, sg_nx, sg_ny, sg_nz);
    }
    resmem_int_op()(sg_map_rho, npw_rho);
    syncmem_int_h2d_op()(sg_map_rho, host_map.data(), npw_rho);

    // wfc map: (G+k) components of every k-point -> small box
    const int n_tot = wfcpw->npwk_max * wfcpw->nks;
    host_map.resize(n_tot);
    if (!wfcpw->ig2ixyz_k_cpu.empty())
    {
        for (int ik = 0; ik < wfcpw->nks; ++ik)
        {
            for (int ig = 0; ig < wfcpw->npwk[ik]; ++ig)
            {
                const int i = ik * wfcpw->npwk_max + ig;
                host_map[i] = remap(wfcpw->ig2ixyz_k_cpu[i], wfcpw->nx, wfcpw->ny, wfcpw->nz, sg_nx, sg_ny, sg_nz);
            }
        }
    }
    else
    {
        // host basis without ig2ixyz_k_cpu: same construction as
        // PW_Basis_K::get_ig2ixyz_k, from the stick decomposition (the small
        // grid requires a local box, so all sticks are on this rank)
        for (int ik = 0; ik < wfcpw->nks; ik++)
        {
            for (int igl = 0; igl < wfcpw->npwk[ik]; igl++)
            {
                const int isz = wfcpw->igl2isz_k[igl + ik * wfcpw->npwk_max];
                const int iz = isz % wfcpw->nz;
                const int is = isz / wfcpw->nz;
                const int ixy = wfcpw->is2fftixy[is];
                const int iy = ixy % wfcpw->ny;
                const int ix = ixy / wfcpw->ny;
                host_map[igl + ik * wfcpw->npwk_max] = remap(
                    iz + iy * wfcpw->nz + ix * wfcpw->ny * wfcpw->nz, wfcpw->nx, wfcpw->ny, wfcpw->nz, sg_nx, sg_ny,
                    sg_nz);
            }
        }
    }
    resmem_int_op()(sg_map_wfc, n_tot);
    syncmem_int_h2d_op()(sg_map_wfc, host_map.data(), n_tot);

    exx_sg_ok = true;
    if (my_rank_ == 0)
    {
        std::cout << " EXX small grid enabled: FFT (" << sg_nx << "," << sg_ny << "," << sg_nz << ") instead of ("
                  << wfcpw->nx << "," << wfcpw->ny << "," << wfcpw->nz << ") for ecut_exx = " << ecut_exx << " Ry"
                  << std::endl;
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::setup_full_grid_maps() const
{
    // host-built full-box maps for the CPU batched path when the small grid
    // is not active; same sources as in setup_exx_small_grid
    const int npw_rho = rhopw_dev->npw;
    std::vector<int> host_map(npw_rho);
    for (int ig = 0; ig < npw_rho; ig++)
    {
        const int hx = static_cast<int>(std::lround(rhopw_dev->gdirect[ig].x));
        const int hy = static_cast<int>(std::lround(rhopw_dev->gdirect[ig].y));
        const int hz = static_cast<int>(std::lround(rhopw_dev->gdirect[ig].z));
        const int ix = hx < 0 ? hx + wfcpw->nx : hx;
        const int iy = hy < 0 ? hy + wfcpw->ny : hy;
        const int iz = hz < 0 ? hz + wfcpw->nz : hz;
        host_map[ig] = iz + iy * wfcpw->nz + ix * wfcpw->ny * wfcpw->nz;
    }
    resmem_int_op()(full_map_rho, npw_rho);
    syncmem_int_h2d_op()(full_map_rho, host_map.data(), npw_rho);

    const int n_tot = wfcpw->npwk_max * wfcpw->nks;
    host_map.resize(n_tot);
    for (int ik = 0; ik < wfcpw->nks; ik++)
    {
        for (int igl = 0; igl < wfcpw->npwk[ik]; igl++)
        {
            const int isz = wfcpw->igl2isz_k[igl + ik * wfcpw->npwk_max];
            const int iz = isz % wfcpw->nz;
            const int is = isz / wfcpw->nz;
            const int ixy = wfcpw->is2fftixy[is];
            const int iy = ixy % wfcpw->ny;
            const int ix = ixy / wfcpw->ny;
            host_map[igl + ik * wfcpw->npwk_max] = iz + iy * wfcpw->nz + ix * wfcpw->ny * wfcpw->nz;
        }
    }
    resmem_int_op()(full_map_wfc, n_tot);
    syncmem_int_h2d_op()(full_map_wfc, host_map.data(), n_tot);
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::ensure_exx_batch(const int nbands) const
{
    const int nx = exx_sg_ok ? sg_nx : wfcpw->nx;
    const int ny = exx_sg_ok ? sg_ny : wfcpw->ny;
    const int nz = exx_sg_ok ? sg_nz : wfcpw->nz;
    const int nxyz = exx_sg_ok ? sg_nxyz : wfcpw->nxyz;
    if (exx_batch_alloc == nbands && exx_fft_plan_nx == nx && exx_fft_plan_ny == ny && exx_fft_plan_nz == nz)
    {
        return;
    }
    if (dens_box_batch != nullptr)
    {
        // resize_memory_op frees the old block itself; the plans need an
        // explicit destroy (they are plain library handles)
        exx_batch_fft_plan_destroy<T, Device>(&exx_fft_plan);
        exx_batch_fft_plan_destroy<T, Device>(&exx_fft_plan1);
    }
    resmem_complex_op()(dens_box_batch, nbands * nxyz);
    resmem_complex_op()(dens_pw_batch, nbands * rhopw_dev->npw);
    exx_batch_fft_plan_create<T, Device>(&exx_fft_plan, nx, ny, nz, nbands);
    exx_batch_fft_plan_create<T, Device>(&exx_fft_plan1, nx, ny, nz, 1);
    exx_batch_alloc = nbands;
    exx_fft_plan_nx = nx;
    exx_fft_plan_ny = ny;
    exx_fft_plan_nz = nz;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::apply_exx_nbatched(
    const int nbands,
    const int nbasis,
    const T *psi_mq_real,
    const Real factor,
    T *tmhpsi) const
{
    // active FFT grid: the small ecut_exx grid when usable, else the wfcpw grid
    const int nxyz = exx_sg_ok ? sg_nxyz : wfcpw->nxyz;
    const int nrxx = nxyz; // batched path requires the whole box to be local
    const int npw_rho = rhopw_dev->npw;
    const int npwk = wfcpw->npwk[this->ik];
    const int *map_rho = active_map_rho();
    const int *map_wfc = active_map_wfc(this->ik);

    const int chunk = exx_band_chunk(nbands);
    for (int n0 = 0; n0 < nbands; n0 += chunk)
    {
        const int bn = std::min(chunk, nbands - n0);
        ensure_exx_batch(bn);
        // 1. reciprocal-space density of this band chunk, ends up in dens_pw_batch
        calc_density_pw_nbatched(bn, psi_nk_real_cache + n0 * exx_grid_size(), psi_mq_real);
        // 2. multiply by the Coulomb potential in recip space
        exx_batch_mul_pot<T, Real, Device>(bn, npw_rho, pot, dens_pw_batch);
        // 3. scatter back to the (pre-zeroed) box
        setmem_complex_op()(dens_box_batch, 0, bn * nxyz);
        exx_batch_scatter_pw<T, Device>(bn, npw_rho, nxyz, map_rho, dens_pw_batch, dens_box_batch);
        // 4. batched backward FFT (unnormalized, matching recip2real)
        exx_batch_fft_exec<T, Device>(exx_fft_plan, dens_box_batch, false);
        // 5. multiply by psi_mq(r) in real space
        exx_batch_mul_real<T, Device>(bn, nrxx, psi_mq_real, dens_box_batch);
        // 6. batched forward FFT
        exx_batch_fft_exec<T, Device>(exx_fft_plan, dens_box_batch, true);
        // 7. gather and accumulate into hpsi with the EXX weight
        exx_batch_gather_accum<T, Real, Device>(
            bn, npwk, nxyz, map_wfc, dens_box_batch, factor, tmhpsi + n0 * nbasis, nbasis);
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::calc_density_pw_nbatched(const int nbands, const T *nk_real, const T *psi_mq_real) const
{
    // active FFT grid: the small ecut_exx grid when usable, else the wfcpw grid
    const int nxyz = exx_sg_ok ? sg_nxyz : wfcpw->nxyz;
    const int nrxx = nxyz; // batched path requires the whole box to be local
    const int npw_rho = rhopw_dev->npw;
    const int *map_rho = active_map_rho();

    // 1. density_real(r) = psi_nk(r) * conj(psi_mq(r)) / omega for all bands at once
    exx_batch_density_real<T, Device>(nbands, nrxx, nk_real, psi_mq_real, ucell->omega, dens_box_batch);
    // 2. batched forward FFT to the box
    exx_batch_fft_exec<T, Device>(exx_fft_plan, dens_box_batch, true);
    // 3. gather the PW components (with the 1/nxyz of real_to_recip)
    exx_batch_gather_pw<T, Device>(nbands, npw_rho, nxyz, map_rho, dens_box_batch, dens_pw_batch);
}

template <typename T, typename Device>
std::vector<int> OperatorEXXPW<T, Device>::get_q_points(const int ik) const
{
    // stored in q_points
    if (q_points.find(ik) != q_points.end())
    {
        return q_points.find(ik)->second;
    }

    std::vector<int> q_points_ik;

    // if () // downsampling
    {
        for (int iq = 0; iq < source_basis_->nks; iq++)
        {
            if (nspin_ == 1)
            {
                q_points_ik.push_back(iq);
            }
            else if (nspin_ == 2)
            {
                if (source_points_->isk[iq] == isk[ik])
                {
                    q_points_ik.push_back(iq);
                }
            }
            else
            {
                ModuleBase::WARNING_QUIT("OperatorEXXPW", "nspin == 4 not supported");
            }
        }
    }
    // else
    // {
    //     for (int iq = 0; iq < source_basis_->nks; iq++)
    //     {
    //         kv->
    //     }
    // }

    q_points[ik] = q_points_ik;
    return q_points_ik;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::multiply_potential(T *density_recip, int ik, int iq) const
{
    ModuleBase::timer::start("OperatorEXXPW", "multiply_potential");
    int npw = rhopw_dev->npw;
    int nks = wfcpw->nks;
    int nk_fac = nspin_ == 2 ? 2 : 1;
    int nk = nks / nk_fac;

    mul_potential_op<T, Device>()(pot, density_recip, npw, nks, ik, iq);

    ModuleBase::timer::end("OperatorEXXPW", "multiply_potential");
}

template <typename T, typename Device>
const T *OperatorEXXPW<T, Device>::get_pw(const int m, const int iq) const
{
    // return pws[iq].get() + m * wfcpw->npwk[iq];
    psi.fix_kb(iq, m);
    T *psi_mq = psi.get_pointer();
    return psi_mq;
}

template <typename T, typename Device>
template <typename T_in, typename Device_in>
OperatorEXXPW<T, Device>::OperatorEXXPW(const OperatorEXXPW<T_in, Device_in> *op)
{
    if (op->owned_source_basis_ || op->owned_source_points_)
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", "Precision conversion after EXX source installation is unsupported");
    }
    // copy all the datas
    this->isk = op->isk;
    this->wfcpw = op->wfcpw;
    this->source_basis_ = op->source_basis_;
    this->source_points_ = op->source_points_;
    this->fock_div_ = op->fock_div_;
    this->erfc_div_ = op->erfc_div_;
    this->rhopw = op->rhopw;
    this->rhopw_dev = op->rhopw_dev;
    this->psi = op->psi;
    this->ctx = op->ctx;
    this->cpu_ctx = op->cpu_ctx;
    this->nspin_ = op->nspin_;
    this->ecut_exx_ = op->ecut_exx_;
    this->ecutexx_user_set_ = op->ecutexx_user_set_;
    this->exx_batch_size_ = op->exx_batch_size_;
    this->exxace_ = op->exxace_;
    this->my_rank_ = op->my_rank_;
    this->my_pool_ = op->my_pool_;
    resmem_complex_op()(this->ctx, psi_nk_real, wfcpw->nrxx);
    resmem_complex_op()(this->ctx, psi_mq_real, wfcpw->nrxx);
    resmem_complex_op()(this->ctx, density_real, rhopw_dev->nrxx);
    resmem_complex_op()(this->ctx, h_psi_real, rhopw_dev->nrxx);
    resmem_complex_op()(this->ctx, density_recip, rhopw_dev->npw);
    resmem_complex_op()(this->ctx, h_psi_recip, wfcpw->npwk_max);
    //    this->pws.resize(wfcpw->nks);
}

template <typename T, typename Device>
double OperatorEXXPW<T, Device>::cal_exx_energy(psi::Psi<T, Device> *psi_) const
{
    if (exxace_ && this->separate_loop)
    {
        return cal_exx_energy_ace(psi_);
    }
    else
    {
        return cal_exx_energy_op(psi_);
    }
}

template <typename T, typename Device>
double OperatorEXXPW<T, Device>::cal_exx_energy_op(psi::Psi<T, Device> *ppsi_) const
{
    psi::Psi<T, Device> psi_ = *ppsi_;

    using setmem_complex_op = base_device::memory::set_memory_op<T, Device>;
    using delmem_complex_op = base_device::memory::delete_memory_op<T, Device>;
    setmem_complex_op()(psi_nk_real, 0, wfcpw->nrxx);
    setmem_complex_op()(psi_mq_real, 0, wfcpw->nrxx);
    setmem_complex_op()(h_psi_recip, 0, wfcpw->npwk_max);
    setmem_complex_op()(h_psi_real, 0, rhopw_dev->nrxx);
    setmem_complex_op()(density_real, 0, rhopw_dev->nrxx);
    setmem_complex_op()(density_recip, 0, rhopw_dev->npw);

    if (wg == nullptr)
    {
        return 0.0;
    }
    const int nk_fac = nspin_ == 2 ? 2 : 1;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    const int nb = psi.get_nbands();
    const int nbasis = psi_.get_nbasis();
    const int npw = rhopw_dev->npw;
    maybe_setup_exx_grid();

    double Eexx_ik_real = 0.0;
    for (int ik = 0; ik < wfcpw->nks; ik++)
    {
        // NOTE: psi_nk intentionally comes from the member psi (state of the
        // previous set_psi), while psi_mq comes from the argument psi_ —
        // iter_finish computes dexx as the difference of two cal_exx_energy
        // calls around set_psi, so the asymmetry is load-bearing for the EXX
        // outer-loop convergence check.
        psi.fix_kb(ik, 0);
        cache_psi_nk_real(nb, nbasis, psi.get_pointer(), ik);

        // q points of the same spin channel as ik
        std::vector<int> q_points_ik;
        if (nspin_ == 1)
        {
            for (int iq = 0; iq < wfcpw->nks; iq++)
            {
                q_points_ik.push_back(iq);
            }
        }
        else if (nspin_ == 2)
        {
            const int nk = wfcpw->nks / nk_fac;
            const int k_spin = ik / nk;
            for (int iq = k_spin * nk; iq < (k_spin + 1) * nk; iq++)
            {
                q_points_ik.push_back(iq);
            }
        }
        else
        {
            ModuleBase::WARNING_QUIT("OperatorEXXPW", "nspin == 4 not supported");
        }
        const int nk = wfcpw->nks / nk_fac;

        for (int iq : q_points_ik)
        {
            const int iq_nospin = iq % nk;
            get_exx_potential<Real, Device>(
                kv, wfcpw, rhopw_dev, pot, tpiba, gamma_extrapolation, ucell->omega, ik, iq_nospin, false,
                this->coulomb_param, fock_div_, erfc_div_);
            for (int m_iband = 0; m_iband < nb; m_iband++)
            {
                const double wg_iqb_real = (*wg)(iq, m_iband);
                if (wg_iqb_real < 1e-12)
                {
                    continue;
                }
                psi_.fix_kb(iq, m_iband);
                wfc_to_real_exx(psi_.get_pointer(), iq, nbasis);

                // pair densities on the active grid, one band chunk per
                // batched round; the energy kernel works purely in G-space
                const int chunk = exx_grid_active() ? exx_band_chunk(nb) : nb;
                for (int n0 = 0; n0 < nb; n0 += chunk)
                {
                    const int bn = std::min(chunk, nb - n0);
                    prepare_pair_densities(n0, bn);
                    for (int nn = 0; nn < bn; nn++)
                    {
                        const int n_iband = n0 + nn;
                        const double wg_ikb_real = (*wg)(ik, n_iband);
                        if (wg_ikb_real < 1e-12)
                        {
                            continue;
                        }
                        // Both states carry their BZ weight; exchange couples one spin channel.
                        const double exx_weight = wg_iqb_real * wg_ikb_real / spin_deg;
                        Eexx_ik_real += exx_cal_energy_op<T, Device>()(pair_density(n_iband), pot, exx_weight, npw);
                    }
                }
            } // m_iband
        } // iq

    } // ik
    Eexx_ik_real *= 0.5 * ucell->omega;
    Parallel_Reduce::reduce_pool(Eexx_ik_real);
    //    std::cout << "omega = " << this_->pelec->omega << " tpiba = " << this_->pw_rho->tpiba2 << " exx_div = " <<
    //    exx_div << std::endl;

    setmem_complex_op()(psi_nk_real, 0, wfcpw->nrxx);
    setmem_complex_op()(psi_mq_real, 0, wfcpw->nrxx);
    setmem_complex_op()(h_psi_recip, 0, wfcpw->npwk_max);
    setmem_complex_op()(h_psi_real, 0, rhopw_dev->nrxx);
    setmem_complex_op()(density_real, 0, rhopw_dev->nrxx);
    setmem_complex_op()(density_recip, 0, rhopw_dev->npw);

    return Eexx_ik_real;
}

template <>
void OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>::cal_density_recip(
    const std::complex<double> *psi_nk_real, const std::complex<double> *psi_mq_real, double omega) const
{
    cal_density_real_op<std::complex<double>, base_device::DEVICE_CPU>()(
        psi_nk_real, psi_mq_real, density_real, omega, wfcpw->nrxx);
    rhopw_dev->real2recip(density_real, density_recip);
}

template <>
void OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>::cal_density_recip(
    const std::complex<float> *psi_nk_real, const std::complex<float> *psi_mq_real, double omega) const
{
    cal_density_real_op<std::complex<float>, base_device::DEVICE_CPU>()(
        psi_nk_real, psi_mq_real, density_real, omega, wfcpw->nrxx);
    rhopw_dev->real2recip(density_real, density_recip);
}

template <>
void OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>::rho_recip2real(
    const std::complex<double> *rho_recip,
    std::complex<double> *rho_real,
    bool add,
    double factor) const
{
    rhopw_dev->recip2real(rho_recip, rho_real, add, factor);
}

template <>
void OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>::rho_recip2real(
    const std::complex<float> *rho_recip,
    std::complex<float> *rho_real,
    bool add,
    float factor) const
{
    rhopw_dev->recip2real(rho_recip, rho_real, add, factor);
}

template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;

template <>
void OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>::cal_density_recip(
    const std::complex<double> *psi_nk_real, const std::complex<double> *psi_mq_real, double omega) const
{
    cal_density_real_op<std::complex<double>, base_device::DEVICE_GPU>()(
        psi_nk_real, psi_mq_real, density_real, omega, wfcpw->nrxx);
    rhopw_dev->real2recip_gpu(density_real, density_recip);
}

template <>
void OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>::cal_density_recip(
    const std::complex<float> *psi_nk_real, const std::complex<float> *psi_mq_real, double omega) const
{
    cal_density_real_op<std::complex<float>, base_device::DEVICE_GPU>()(
        psi_nk_real, psi_mq_real, density_real, omega, wfcpw->nrxx);
    rhopw_dev->real2recip_gpu(density_real, density_recip);
}

template <>
void OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>::rho_recip2real(
    const std::complex<double> *rho_recip,
    std::complex<double> *rho_real,
    bool add,
    double factor) const
{
    rhopw_dev->recip2real_gpu(rho_recip, rho_real, add, factor);
}

template <>
void OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>::rho_recip2real(
    const std::complex<float> *rho_recip,
    std::complex<float> *rho_real,
    bool add,
    float factor) const
{
    rhopw_dev->recip2real_gpu(rho_recip, rho_real, add, factor);
}

#endif

} // namespace hamilt
