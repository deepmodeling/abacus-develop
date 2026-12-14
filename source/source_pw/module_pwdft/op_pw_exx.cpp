#include "source_pw/module_pwdft/op_pw_exx.h"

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
#include <iostream>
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
    : hybrid_alpha_(exx_info.hybrid_alpha), coulomb_param_(exx_info.coulomb_param), isk(isk_in), wfcpw(wfcpw_in),
      source_basis_(wfcpw_in), source_points_(kv_in), rhopw(rhopw_in), ucell(ucell), nspin_(nspin_in),
      ecut_exx_(exx_info.ecut_exx), ecutexx_user_set_(exx_info.ecutexx_user_set),
      exx_batch_size_(exx_info.exx_batch_size), exxace_(exx_info.exxace), my_rank_(my_rank_in), my_pool_(my_pool_in),
      kv(kv_in)
{
    npol_ = nspin_ == 4 ? 2 : 1;
    if (kpar_in != 1 && !exxace_)
    {
        ModuleBase::WARNING_QUIT(
            "OperatorEXXPW", "EXX Calculation does not support k-point parallelism when exxace is set to false");
    }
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
    this->cal_type = hamilt::calculation_type::pw_exx;

    // allocate real space memory
    const std::size_t source_size = static_cast<std::size_t>(npol_) * wfcpw->nrxx;
    resmem_complex_op()(psi_mq_real, source_size);
    resmem_complex_op()(density_real, rhopw->nrxx);

    tpiba = ucell->tpiba;

    // initialize rhopw_dev_ on the resolved EXX cutoff
    // Pair densities have the wavefunction precision, while the ordinary
    // charge density may retain double precision in a single-precision run.
    const std::string exchange_device = wfcpw->get_device();
    const std::string exchange_precision = wfcpw->get_precision();
    rhopw_dev_.reset(new ModulePW::PW_Basis(exchange_device, exchange_precision));
    rhopw_dev_->fft_bundle.setfft(exchange_device, exchange_precision);
#ifdef __MPI
    rhopw_dev_->initmpi(rhopw->poolnproc, rhopw->poolrank, rhopw->pool_world);
#endif
    // here we can actually use different ecut to init the grids
    rhopw_dev_->initgrids(rhopw->lat0, rhopw->latvec, ecut_exx_);
    rhopw_dev_->initgrids(rhopw->lat0, rhopw->latvec, rhopw->nx, rhopw->ny, rhopw->nz);
    rhopw_dev_->initparameters(rhopw->gamma_only, ecut_exx_, rhopw->distribution_type, rhopw->xprime);
    rhopw_dev_->setuptransform();
    rhopw_dev_->collect_local_pw();
    resmem_complex_op()(density_recip, rhopw_dev_->npw);
    resmem_real_op()(pot, rhopw_dev_->npw);

    cal_exx_divs(
        coulomb_param_, *source_points_, *wfcpw, *rhopw_dev_, source_basis_->gk_ecut, ecut_exx_, gamma_extrapolation,
        ucell->omega, nspin_, my_rank_, my_pool_, &fock_div_, &erfc_div_);

} // end of constructor

template <typename T, typename Device>
OperatorEXXPW<T, Device>::~OperatorEXXPW()
{
    delmem_complex_op()(psi_mq_real);
    if (dens_box_batch != nullptr)
    {
        delmem_complex_op()(dens_box_batch);
    }
    for (std::pair<const int, void *> &entry : fft_plans_)
    {
        exx_batch_fft_plan_destroy<T, Device>(&entry.second);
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
    delmem_complex_op()(density_recip);

    delmem_real_op()(pot);
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act(
    const int nbands,
    const int nbasis,
    const int npol,
    const T *tmpsi_in,
    T *tmhpsi,
    const int,
    const bool is_first_node) const
{
    // Psi::to_range counts components. All internal loops count physical bands.
    const int count = nbands / npol;
    if (is_first_node)
    {
        const std::size_t size = static_cast<std::size_t>(count) * nbasis;
        setmem_complex_op()(tmhpsi, 0, size);
    }
    if (!source_ready_)
    {
        return;
    }
    if (exxace_)
    {
        act_op_ace(this->ik, count, nbasis, tmpsi_in, tmhpsi);
    }
    else
    {
        act_op(this->ik, count, nbasis, tmpsi_in, tmhpsi);
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::copy_source_psi(const psi::Psi<T, Device> &source_psi)
{
    const int nk = source_psi.get_nk();
    const int nbands = source_psi.get_nbands();
    const int nbasis = source_psi.get_nbasis();
    const int *ngk = source_psi.get_ngk_pointer();
    if (!source_psi.get_k_first() || nk != source_basis_->nks || nbasis != npol_ * source_basis_->npwk_max ||
        source_wg_.nr != nk || source_wg_.nc != nbands ||
        (ngk != nullptr && !std::equal(ngk, ngk + nk, source_basis_->npwk)))
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", "Incompatible EXX source orbitals, occupations or plane-wave basis");
    }

    source_psi_.resize({nk, nbands, nbasis});
    const T *data = source_psi.get_pointer() - source_psi.get_psi_bias();
    T *copy = source_psi_.data<T>();
    syncmem_complex_op()(copy, data, source_psi_.NumElements());

    const int stride = source_basis_->npwk_max;
    const std::size_t rows = static_cast<std::size_t>(nbands) * npol_;
    for (int iq = 0; iq < nk; ++iq)
    {
        const int npw = source_basis_->npwk[iq];
        const int padding = stride - npw;
        if (padding > 0)
        {
            T *tail = copy + iq * rows * stride + npw;
            base_device::memory::set_memory_2d_op<T, Device>()(tail, stride, 0, padding, rows);
        }
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::update_source(const psi::Psi<T, Device> &psi, const ModuleBase::matrix &wg, double *exx)
{
    source_wg_ = wg;
    copy_source_psi(psi);
    if (exxace_)
    {
        construct_ace(exx);
    }
    source_ready_ = true;
    if (exx && !exxace_)
    {
        *exx = cal_exx_energy(psi, wg);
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
    if (source_basis->nks != source_points->get_nks() || source_basis->nx != wfcpw->nx ||
        source_basis->ny != wfcpw->ny || source_basis->nz != wfcpw->nz || source_basis->nrxx != wfcpw->nrxx ||
        source_basis->poolnproc != wfcpw->poolnproc)
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", "Incompatible EXX source dimensions or FFT distribution");
    }
    owned_source_basis_ = std::move(source_basis);
    owned_source_points_ = std::move(source_points);
    source_wg_ = std::move(source_weights);
    source_basis_ = owned_source_basis_.get();
    source_points_ = owned_source_points_.get();
    copy_source_psi(source_psi);
    cal_exx_divs(
        coulomb_param_, *source_points_, *wfcpw, *rhopw_dev_, source_basis_->gk_ecut, ecut_exx_, gamma_extrapolation,
        ucell->omega, nspin_, my_rank_, my_pool_, &fock_div_, &erfc_div_);
    source_ready_ = true;
}

template <typename T, typename Device>
template <typename Action>
bool OperatorEXXPW<T, Device>::for_each_q(
    const int ik,
    const int nbands,
    const int nbasis,
    const T *target,
    const Action &action) const
{
    const int nq = source_basis_->nks / (nspin_ == 2 ? 2 : 1);
    std::vector<int> bands;
    bands.reserve(source_wg_.nc);
    bool has_source = false;
    for (int iq = 0; iq < source_basis_->nks; ++iq)
    {
        if (nspin_ == 2 && source_points_->isk[iq] != isk[ik])
        {
            continue;
        }
        bands.clear();
        for (int ib = 0; ib < source_wg_.nc; ++ib)
        {
            if (!skip_exx_band(source_wg_(iq, ib)))
            {
                bands.push_back(ib);
            }
        }
        if (bands.empty())
        {
            continue;
        }
        if (!has_source)
        {
            cache_targets(ik, nbands, nbasis, target);
            has_source = true;
        }
        const int q = iq % nq;
        get_exx_potential<Real, Device>(
            source_points_, wfcpw, rhopw_dev_.get(), pot, tpiba, gamma_extrapolation, ucell->omega, ik, q, false,
            coulomb_param_, fock_div_, erfc_div_);
        action(iq, bands);
    }
    return has_source;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act_op(
    const int ik,
    const int nbands,
    const int nbasis,
    const T *tmpsi_in,
    T *tmhpsi) const
{
    ModuleBase::timer::start("OperatorEXXPW", "act_op");
    maybe_setup_exx_grid();
    // Include every trial state, even if its occupation is zero.
    const int grid = exx_grid_size();
    fock_real_.resize({npol_, nbands, grid});
    fock_real_.zero();
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    const bool has_source = for_each_q(
        ik, nbands, nbasis, tmpsi_in,
        [&](const int iq, const std::vector<int> &bands)
        {
            prepare_kernel();
            // At k=q the ACE construction states are the cached targets.
            if (exxace_ && iq == ik)
            {
                add_same_k(ik, bands, spin_deg);
                return;
            }
            for (const int ib : bands)
            {
                const T *source = get_pw(iq, ib);
                wfc_to_real_exx(source, iq);
                const Real weight = source_wg_(iq, ib) / spin_deg;
                add_source(nbands, weight);
            }
        });
    if (has_source)
    {
        project_fock(ik, nbands, nbasis, tmhpsi);
    }
    ModuleBase::timer::end("OperatorEXXPW", "act_op");
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act_op_kpar(
    const int ik,
    const int nbands,
    const int nbasis,
    const T *tmpsi_in,
    T *tmhpsi,
    const int ispin,
    const bool has_kpoint) const
{
    ModuleBase::timer::start("OperatorEXXPW", "act_op_kpar");

    const int nqs = kv->get_nkstot_nospin();
    const int nspin_fac = nspin_ == 2 ? 2 : 1;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;

    maybe_setup_exx_grid();
    if (has_kpoint)
    {
        cache_targets(ik, nbands, nbasis, tmpsi_in);
        const int grid = exx_grid_size();
        fock_real_.resize({npol_, nbands, grid});
        fock_real_.zero();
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
        // Idle target pools also participate in gathering the source k vectors.
        get_exx_potential<Real, Device>(
            kv, wfcpw, rhopw_dev_.get(), pot, tpiba, gamma_extrapolation, ucell->omega, ik, iq, false, coulomb_param_,
            fock_div_, erfc_div_);

        // decide which pool does the iq belong to
        int iq_pool = kv->para_k.whichpool[iq];
        int iq_loc = iq - kv->para_k.startk_pool[iq_pool];
        int iq_loc_spin = iq_loc;
        if (ispin == 1)
        {
            iq_loc_spin += wfcpw->nks / nspin_fac;
        }

        // Weighted occupations from the pool owning the source k point.
        const int nb = source_wg_.nc;
        const int occupation_count = nb;
        std::vector<double> occ_q(occupation_count);
        if (iq_pool == my_pool_)
        {
            for (int m = 0; m < nb; m++)
            {
                occ_q[m] = source_wg_(iq_loc_spin, m);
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

        bool first_band = true;
        for (int m_iband = 0; m_iband < nb; m_iband++)
        {
            const double wg_mqb = occ_q[m_iband];
            if (skip_exx_band(wg_mqb))
            {
                continue;
            }

            if (iq_pool == my_pool_)
            {
                const T *source = get_pw(iq_loc_spin, m_iband);
                wfc_to_real_exx(source, iq_loc_spin);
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

            const Real weight = wg_mqb / spin_deg;
            if (has_kpoint)
            {
                if (first_band)
                {
                    prepare_kernel();
                    first_band = false;
                }
                add_source(nbands, weight);
            }

        } // end of m_iband

    } // end of iq

    if (has_kpoint)
    {
        project_fock(ik, nbands, nbasis, tmhpsi);
    }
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
    if (std::is_same<Device, base_device::DEVICE_CPU>::value && !exx_sg_ok && exx_grid_active())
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
           (wfcpw->nrxx == rhopw_dev_->nrxx && wfcpw->nxyz == rhopw_dev_->nxyz && wfcpw->nrxx == wfcpw->nxyz);
}

template <typename T, typename Device>
int OperatorEXXPW<T, Device>::exx_band_chunk(const int nbands) const
{
    if (!exx_grid_active())
    {
        return 1;
    }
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
        return rhopw_dev_->ig2ixyz_gpu;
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
void OperatorEXXPW<T, Device>::cache_targets(
    const int ik,
    const int nbands,
    const int width,
    const T *target) const
{
    const int grid = exx_grid_size();
    const int stride = width / npol_;
    const bool local = exx_grid_active();
    const int chunk = exx_band_chunk(nbands);
    targets_.resize({npol_, nbands, grid});
    if (local)
    {
        ensure_exx_batch(nbands);
    }
    for (int s = 0; s < npol_; ++s)
    {
        for (int start = 0; start < nbands; start += chunk)
        {
            const std::size_t row = static_cast<std::size_t>(s) * nbands + start;
            T *box = targets_.data<T>() + row * grid;
            const T *input = target + static_cast<std::size_t>(start) * width + s * stride;
            if (local)
            {
                const int count = std::min(chunk, nbands - start);
                const std::size_t size = static_cast<std::size_t>(count) * grid;
                setmem_complex_op()(box, 0, size);
                exx_batch_scatter_wfc<T, Device>(count, wfcpw->npwk[ik], grid, active_map_wfc(ik), input, width, box);
                exx_batch_fft_exec<T, Device>(batch_plan(count), box, false);
            }
            else
            {
                wfcpw->recip_to_real(ctx, input, box, ik);
            }
        }
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::wfc_to_real_exx(const T *source, const int iq) const
{
    const int grid = exx_grid_size();
    const int stride = source_basis_->npwk_max;
    for (int s = 0; s < npol_; ++s)
    {
        const T *input = source + s * stride;
        T *box = psi_mq_real + s * grid;
        if (exx_grid_active())
        {
            setmem_complex_op()(box, 0, grid);
            exx_batch_scatter_wfc<T, Device>(1, source_basis_->npwk[iq], grid, active_map_wfc(iq), input, stride, box);
            exx_batch_fft_exec<T, Device>(batch_plan(1), box, false);
        }
        else
        {
            source_basis_->recip_to_real(ctx, input, box, iq);
        }
    }
}

template <typename T, typename Device>
T *OperatorEXXPW<T, Device>::pair_densities(
    const int start,
    const int count,
    const std::size_t spin_stride,
    const T *source,
    const std::size_t source_stride) const
{
    const int grid = exx_grid_size();
    const bool local = exx_grid_active();
    const T *target = targets_.data<T>() + static_cast<std::size_t>(start) * grid;
    T *density = local ? dens_box_batch : density_real;
    const Real inv_volume = 1.0 / ucell->omega;
    cal_density_real_op<T, Device>()(count, grid, spin_stride, target, source, source_stride, inv_volume, density);
    if (local)
    {
        exx_batch_fft_exec<T, Device>(batch_plan(count), density, true);
        return density;
    }
    rhopw_dev_->real_to_recip<T, T, Device>(density, density_recip);
    return density_recip;
}

template <typename T, typename Device>
bool OperatorEXXPW<T, Device>::compact_kernel() const
{
    return std::is_same<Device, base_device::DEVICE_CPU>::value && rhopw_dev_->npw <= exx_grid_size() / 4;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::prepare_kernel() const
{
    if (exx_grid_active() && !compact_kernel())
    {
        const int grid = exx_grid_size();
        // The map is immutable. Only the retained G entries change with k and q.
        if (box_pot_.NumElements() == 0)
        {
            box_pot_.resize({grid});
            box_pot_.zero();
        }
        const Real scale = Real(1) / grid;
        exx_expand_pot<Real, Device>(rhopw_dev_->npw, active_map_rho(), pot, scale, box_pot_.data<Real>());
    }
}

template <typename T, typename Device>
const T *OperatorEXXPW<T, Device>::pair_potential(
    const int start,
    const int count,
    const std::size_t spin_stride,
    const T *source,
    const std::size_t source_stride) const
{
    T *rho = pair_densities(start, count, spin_stride, source, source_stride);
    if (!exx_grid_active())
    {
        mul_potential_op<T, Device>()(count, rhopw_dev_->npw, pot, rho);
        rhopw_dev_->recip_to_real<T, T, Device>(rho, density_real);
        return density_real;
    }
    const int grid = exx_grid_size();
    if (compact_kernel())
    {
        exx_compact_pot(count, grid, rhopw_dev_->npw, active_map_rho(), pot, density_recip, rho);
    }
    else
    {
        mul_potential_op<T, Device>()(count, grid, box_pot_.data<Real>(), rho);
    }
    exx_batch_fft_exec<T, Device>(batch_plan(count), rho, false);
    return rho;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::add_source(const int nbands, const Real weight) const
{
    const int grid = exx_grid_size();
    const int chunk = exx_band_chunk(nbands);
    const std::size_t spin_stride = npol_ == 2 ? static_cast<std::size_t>(nbands) * grid : 0;
    for (int start = 0; start < nbands; start += chunk)
    {
        const int count = std::min(chunk, nbands - start);
        const T *potential = pair_potential(start, count, spin_stride, psi_mq_real, grid);
        T *out = fock_real_.data<T>() + static_cast<std::size_t>(start) * grid;
        exx_accum_op<T, Device>()(count, grid, spin_stride, potential, psi_mq_real, weight, out);
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::add_same_k(const int ik, const std::vector<int> &bands, const double spin_deg) const
{
    const int m = source_wg_.nc;
    const int chunk = exx_band_chunk(m);
    pair_weights_.resize({m});
    Real *weights = pair_weights_.data<Real>();
    std::vector<Real> host;
    if (device_ == ct::DeviceType::GpuDevice)
    {
        host.resize(m, Real(0));
        weights = host.data();
    }
    else
    {
        std::fill_n(weights, m, Real(0));
    }
    for (const int ib : bands)
    {
        weights[ib] = source_wg_(ik, ib) / spin_deg;
    }
    if (device_ == ct::DeviceType::GpuDevice)
    {
        base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>()(
            pair_weights_.data<Real>(), weights, m);
    }

    // At k=q the real Coulomb kernel is even in G, including the zero mode
    // and the gamma extrapolation mask. The reverse potential is its conjugate.
    std::vector<std::pair<int, int>> gaps;
    int begin = 0;
    for (const int j : bands)
    {
        // Earlier occupied bands already contributed in reverse. Keep their intervening empty bands.
        for (const std::pair<int, int> &gap : gaps)
        {
            add_pair_range(j, gap.first, gap.second, chunk);
        }
        add_pair_range(j, begin, m, chunk);
        if (begin < j)
        {
            gaps.emplace_back(begin, j);
        }
        begin = j + 1;
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::add_pair_range(
    const int j,
    const int begin,
    const int end,
    const int chunk) const
{
    const int grid = exx_grid_size();
    const std::size_t pitch = static_cast<std::size_t>(source_wg_.nc) * grid;
    const std::size_t spin_stride = npol_ == 2 ? pitch : 0;
    const T *states = targets_.data<T>();
    const T *source = states + static_cast<std::size_t>(j) * grid;
    const Real *weights = pair_weights_.data<Real>();
    T *images = fock_real_.data<T>();
    for (int start = begin; start < end;)
    {
        // Split a partial batch into powers of two to bound the number of FFT plans.
        int count = chunk;
        if (end - start < chunk)
        {
            count = 1;
            while (count <= (end - start) / 2)
            {
                count *= 2;
            }
        }
        const T *potential = pair_potential(start, count, spin_stride, source, pitch);
        exx_accum_op<T, Device>().add_pairs(count, grid, spin_stride, start, j, weights, potential, states, images);
        start += count;
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::project_fock(
    const int ik,
    const int nbands,
    const int width,
    T *output) const
{
    const int grid = exx_grid_size();
    const int stride = width / npol_;
    const bool local = exx_grid_active();
    const int chunk = exx_band_chunk(nbands);
    for (int s = 0; s < npol_; ++s)
    {
        for (int start = 0; start < nbands; start += chunk)
        {
            const std::size_t row = static_cast<std::size_t>(s) * nbands + start;
            T *box = fock_real_.data<T>() + row * grid;
            T *out = output + static_cast<std::size_t>(start) * width + s * stride;
            if (local)
            {
                const int count = std::min(chunk, nbands - start);
                exx_batch_fft_exec<T, Device>(batch_plan(count), box, true);
                exx_batch_gather_accum<T, Real, Device>(
                    count, wfcpw->npwk[ik], grid, active_map_wfc(ik), box, hybrid_alpha_, out, width);
            }
            else
            {
                wfcpw->real_to_recip(ctx, box, out, ik, true, hybrid_alpha_);
            }
        }
    }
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
    exx_grid::grid_shape(*wfcpw, *rhopw_dev_, shape);
    // The small grid must be strictly smaller than the wavefunction box:
    // psi_mq_real holds wfcpw->nrxx entries. Compare the box volumes.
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

    // rho map: rhopw_dev_ G-vectors (box = wfcpw/rhopw grid) -> small box
    const int npw_rho = rhopw_dev_->npw;
    std::vector<int> host_map(npw_rho);
    std::vector<int> host_ig2ixyz(npw_rho);
    if (rhopw_dev_->ig2ixyz_gpu != nullptr)
    {
        syncmem_int_d2h_op()(host_ig2ixyz.data(), rhopw_dev_->ig2ixyz_gpu, npw_rho);
    }
    else
    {
        // host basis without ig2ixyz: rebuild the big-box index from the
        // Miller indices (gdirect holds integer values as doubles)
        for (int ig = 0; ig < npw_rho; ig++)
        {
            const int hx = static_cast<int>(std::lround(rhopw_dev_->gdirect[ig].x));
            const int hy = static_cast<int>(std::lround(rhopw_dev_->gdirect[ig].y));
            const int hz = static_cast<int>(std::lround(rhopw_dev_->gdirect[ig].z));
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
    const int npw_rho = rhopw_dev_->npw;
    std::vector<int> host_map(npw_rho);
    for (int ig = 0; ig < npw_rho; ig++)
    {
        const int hx = static_cast<int>(std::lround(rhopw_dev_->gdirect[ig].x));
        const int hy = static_cast<int>(std::lround(rhopw_dev_->gdirect[ig].y));
        const int hz = static_cast<int>(std::lround(rhopw_dev_->gdirect[ig].z));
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
    const int chunk = exx_band_chunk(nbands);
    if (chunk > exx_batch_alloc)
    {
        resmem_complex_op()(dens_box_batch, static_cast<std::size_t>(chunk) * exx_grid_size());
        exx_batch_alloc = chunk;
    }
    // A single-band application reuses the source plan and leaves the last batch intact.
    if (chunk == 1)
    {
        return;
    }
    const int tail = nbands > chunk ? nbands % chunk : 0;
    for (std::map<int, void *>::iterator it = fft_plans_.begin(); it != fft_plans_.end();)
    {
        const int width = it->first;
        const bool triangular = exxace_ && width < chunk && (width & (width - 1)) == 0;
        if (width == 1 || width == chunk || width == tail || triangular)
        {
            ++it;
        }
        else
        {
            exx_batch_fft_plan_destroy<T, Device>(&it->second);
            it = fft_plans_.erase(it);
        }
    }
}

template <typename T, typename Device>
void *OperatorEXXPW<T, Device>::batch_plan(const int count) const
{
    void *&plan = fft_plans_[count];
    if (plan == nullptr)
    {
        const int nx = exx_sg_ok ? sg_nx : wfcpw->nx;
        const int ny = exx_sg_ok ? sg_ny : wfcpw->ny;
        const int nz = exx_sg_ok ? sg_nz : wfcpw->nz;
        exx_batch_fft_plan_create<T, Device>(&plan, nx, ny, nz, count);
    }
    return plan;
}

template <typename T, typename Device>
const T *OperatorEXXPW<T, Device>::get_pw(const int iq, const int ib) const
{
    const std::size_t band = static_cast<std::size_t>(iq) * source_wg_.nc + ib;
    return source_psi_.data<T>() + band * npol_ * source_basis_->npwk_max;
}

template <typename T, typename Device>
double OperatorEXXPW<T, Device>::cal_exx_energy(
    const psi::Psi<T, Device> &target_psi, const ModuleBase::matrix &target_wg) const
{
    if (!source_ready_)
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW::cal_exx_energy", "Exchange energy requires an installed source");
    }
    ModuleBase::timer::start("OperatorEXXPW", "cal_exx_energy");
    double energy = exxace_ ? ace_energy(target_psi, target_wg) : direct_energy(target_psi, target_wg);
    Parallel_Reduce::reduce_all(energy);
    ModuleBase::timer::end("OperatorEXXPW", "cal_exx_energy");
    return energy;
}

template <typename T, typename Device>
double OperatorEXXPW<T, Device>::direct_energy(
    const psi::Psi<T, Device> &target, const ModuleBase::matrix &weights) const
{
    using copy_to_host = base_device::memory::synchronize_memory_op<double, base_device::DEVICE_CPU, Device>;
    const int nbands = target.get_nbands();
    const int nbasis = target.get_nbasis();
    const T *data = target.get_pointer() - target.get_psi_bias();
    std::vector<int> active;
    active.reserve(nbands);
    std::vector<double> host;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    double energy = 0.0;
    maybe_setup_exx_grid();
    for (int ik = 0; ik < wfcpw->nks; ++ik)
    {
        active.clear();
        for (int ib = 0; ib < nbands; ++ib)
        {
            if (!skip_exx_band(weights(ik, ib)))
            {
                active.push_back(ib);
            }
        }
        if (active.empty())
        {
            continue;
        }
        const int count = static_cast<int>(active.size());
        const T *psi_k = data + static_cast<std::size_t>(ik) * nbands * nbasis;
        const T *occupied = psi_k + static_cast<std::size_t>(active.front()) * nbasis;
        if (active.back() - active.front() + 1 != count)
        {
            // Pack contiguous runs once per k point, before any pair FFTs.
            packed_psi_.resize({count, nbasis});
            T *packed = packed_psi_.data<T>();
            for (int start = 0; start < count;)
            {
                int end = start + 1;
                while (end < count && active[end] == active[end - 1] + 1)
                {
                    ++end;
                }
                syncmem_complex_op()(
                    packed + static_cast<std::size_t>(start) * nbasis,
                    psi_k + static_cast<std::size_t>(active[start]) * nbasis,
                    static_cast<std::size_t>(end - start) * nbasis);
                start = end;
            }
            occupied = packed;
        }

        // ⟨ψ_nk | H_EXX | ψ_nk⟩ / α = Ω Σ_mq (wg_mq / spin_deg) Σ_G V_kq(G) |ρ_nm(G)|².
        // ρ_nm is the FFT of ψ_nk conj(ψ_mq) / Ω. The Coulomb kernel carries the exchange sign.
        band_energy_.resize({count});
        band_energy_.zero();
        double *band = band_energy_.data<double>();
        const bool local = exx_grid_active();
        const int chunk = exx_band_chunk(count);
        const int grid = exx_grid_size();
        const int stride = local ? grid : rhopw_dev_->npw;
        const int *map = local ? active_map_rho() : nullptr;
        const std::size_t spin_stride = npol_ == 2 ? static_cast<std::size_t>(count) * grid : 0;
        // Distributed transforms return normalized coefficients. Local FFTs return the raw box.
        const double norm = local ? 1.0 / grid / grid : 1.0;
        for_each_q(
            ik, count, nbasis, occupied,
            [&](const int iq, const std::vector<int> &bands)
            {
                for (const int ib : bands)
                {
                    const T *source = get_pw(iq, ib);
                    wfc_to_real_exx(source, iq);
                    const double scale = source_wg_(iq, ib) / spin_deg * norm;
                    for (int start = 0; start < count; start += chunk)
                    {
                        const int size = std::min(chunk, count - start);
                        const T *rho = pair_densities(start, size, spin_stride, psi_mq_real, grid);
                        double *batch_energy = band + start;
                        exx_cal_energy_op<Real, Device>()(
                            size, rhopw_dev_->npw, stride, map, rho, pot, scale, batch_energy);
                    }
                }
            });
        if (device_ == ct::DeviceType::GpuDevice)
        {
            host.resize(count);
            copy_to_host()(host.data(), band, count);
            band = host.data();
        }
        for (int n = 0; n < count; ++n)
        {
            energy += weights(ik, active[n]) * band[n];
        }
    }
    // The target and source sums count each pair twice in the exchange energy.
    return 0.5 * ucell->omega * energy;
}

template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace hamilt
