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
#include "source_pw/module_pwdft/kernels/exx_batch_op.h"
#include "source_pw/module_pwdft/kernels/exx_cal_energy_op.h"

#include <algorithm>
#include <complex>
#include <string>
#include <utility>

namespace hamilt
{
template <typename T, typename Device>
OperatorEXXPW<T, Device>::OperatorEXXPW(
    const int *isk_in,
    const ModulePW::PW_Basis_K *wfcpw_in,
    const ModulePW::PW_Basis *rhopw_in,
    const K_Vectors *kv_in,
    const UnitCell *ucell,
    const General_Exx_Info &exx_info,
    const int nspin_in,
    const int my_rank_in)
    : hybrid_alpha_(exx_info.hybrid_alpha), coulomb_param_(exx_info.coulomb_param), isk(isk_in), wfcpw(wfcpw_in),
      source_basis_(wfcpw_in), source_points_(kv_in), rhopw(rhopw_in), ucell(ucell), nspin_(nspin_in),
      ecut_exx_(exx_info.ecut_exx), ecutexx_user_set_(exx_info.ecutexx_user_set),
      exx_batch_size_(exx_info.exx_batch_size), exxace_(exx_info.exxace), my_rank_(my_rank_in)
{
    npol_ = nspin_ == 4 ? 2 : 1;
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
    rhopw_dev_->initgrids(rhopw->lat0, rhopw->latvec, rhopw->nx, rhopw->ny, rhopw->nz);
    rhopw_dev_->initparameters(rhopw->gamma_only, ecut_exx_, rhopw->distribution_type, rhopw->xprime);
    rhopw_dev_->setuptransform();
    rhopw_dev_->collect_local_pw();
    resmem_complex_op()(density_recip, rhopw_dev_->npw);
    resmem_real_op()(pot, rhopw_dev_->npw);
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::init_source_grid()
{
    const bool multi_pool = source_points_->para_k.kpar > 1;
#ifdef __MPI
    if (multi_pool)
    {
        if (KP_WORLD == MPI_COMM_NULL)
        {
            slabs_.reset(new exx_grid::SlabExchange<T, Device>(*wfcpw, source_points_->para_k));
        }
        source_points_->para_k.gatherkvec(source_points_->kvec_c, qvec_c_);
        source_points_->para_k.gatherkvec(source_points_->kvec_d, qvec_d_);
    }
#endif
    const std::vector<ModuleBase::Vector3<double>> &qvec_c = multi_pool ? qvec_c_ : source_points_->kvec_c;
    const std::vector<ModuleBase::Vector3<double>> &qvec_d = multi_pool ? qvec_d_ : source_points_->kvec_d;
    build_tr_partners(
        *source_points_, ucell->latvec, ucell->G, nspin_, qvec_d, &has_tr_, &q_tr_c_, &q_tr_d_, &tr_shift_);
    has_tr_any_ = std::any_of(has_tr_.begin(), has_tr_.end(), [](bool value) { return value; });
    if (has_tr_any_)
    {
        pot_tr_.resize({rhopw_dev_->npw});
    }
    cal_exx_divs(
        coulomb_param_, *source_points_, qvec_c, qvec_d, has_tr_, q_tr_c_, q_tr_d_, *wfcpw, *rhopw_dev_,
        source_basis_->gk_ecut, ecut_exx_, gamma_extrapolation, ucell->omega, nspin_, my_rank_, &fock_div_, &erfc_div_);
}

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
    syncmem_complex_op()(source_psi_.data<T>(), data, source_psi_.NumElements());
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::zero_source_pad()
{
    T *data = source_psi_.data<T>();
    const int stride = source_basis_->npwk_max;
    const std::size_t rows = static_cast<std::size_t>(source_wg_.nc) * npol_;
    for (int iq = 0; iq < source_basis_->nks; ++iq)
    {
        const int npw = source_basis_->npwk[iq];
        const int padding = stride - npw;
        if (padding > 0)
        {
            T *tail = data + iq * rows * stride + npw;
            base_device::memory::set_memory_2d_op<T, Device>()(tail, stride, 0, padding, rows);
        }
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::update_source(const psi::Psi<T, Device> &psi, const ModuleBase::matrix &wg, double *exx)
{
    if (!source_ready_)
    {
        init_source_grid();
    }
    source_wg_ = wg;
    copy_source_psi(psi);
    zero_source_pad();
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
    ct::Tensor &&source_psi,
    ModuleBase::matrix source_weights)
{
    if (exx_sg_init)
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", "Install the frozen source before initializing the EXX FFT grid");
    }
    const int nks = source_basis->nks;
    if (source_psi.data_type() != dtype_ || source_psi.device_type() != device_ ||
        source_psi.shape() != ct::TensorShape({nks, source_weights.nc, npol_ * source_basis->npwk_max}) ||
        nks != source_weights.nr || nks != source_points->get_nks() || source_basis->nx != wfcpw->nx ||
        source_basis->ny != wfcpw->ny || source_basis->nz != wfcpw->nz || source_basis->nrxx != wfcpw->nrxx ||
        source_basis->poolnproc != wfcpw->poolnproc)
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", "Incompatible EXX source tensor or FFT distribution");
    }
    owned_source_basis_ = std::move(source_basis);
    owned_source_points_ = std::move(source_points);
    source_wg_ = std::move(source_weights);
    source_basis_ = owned_source_basis_.get();
    source_points_ = owned_source_points_.get();
    source_psi_ = std::move(source_psi);
    zero_source_pad();
    init_source_grid();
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
    const bool distributed_source = source_basis_ == wfcpw && source_points_->para_k.kpar > 1;
    const int start_q = distributed_source ? source_points_->para_k.startk_pool[source_points_->para_k.my_pool] : 0;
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
        const int global_q = start_q + q;
        get_exx_potential<Real, Device>(
            source_points_->nmp, wfcpw, rhopw_dev_.get(), pot, tpiba, gamma_extrapolation, ik,
            source_points_->kvec_c[q], source_points_->kvec_d[q], false, coulomb_param_, fock_div_, erfc_div_);
        if (tr_partner(global_q))
        {
            get_exx_potential<Real, Device>(
                source_points_->nmp, wfcpw, rhopw_dev_.get(), pot_tr_.data<Real>(), tpiba, gamma_extrapolation, ik,
                q_tr_c_[global_q], q_tr_d_[global_q], false, coulomb_param_, fock_div_, erfc_div_);
        }
        action(iq, global_q, bands);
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
        [&](const int iq, const int global_q, const std::vector<int> &bands)
        {
            const bool split = tr_partner(global_q);
            const Real factor = split ? Real(0.5) : Real(1.0);
            prepare_kernel(pot, &box_pot_);
            const Real *box_pot_ptr = box_pot_.NumElements() > 0 ? box_pot_.data<Real>() : nullptr;
            const Real *box_pot_tr_ptr = nullptr;
            if (split)
            {
                prepare_kernel(pot_tr_.data<Real>(), &box_pot_tr_);
                if (box_pot_tr_.NumElements() > 0)
                {
                    box_pot_tr_ptr = box_pot_tr_.data<Real>();
                }
            }
            // At k=q the ACE construction states are the cached targets.
            if (exxace_ && iq == ik)
            {
                add_same_k(ik, bands, spin_deg, factor);
                if (split)
                {
                    for (const int ib : bands)
                    {
                        const std::size_t offset = static_cast<std::size_t>(ib) * grid;
                        syncmem_complex_op()(psi_mq_real, targets_.data<T>() + offset, grid);
                        conjugate_source(tr_shift_[global_q]);
                        const Real weight = factor * static_cast<Real>(source_wg_(iq, ib) / spin_deg);
                        add_source(nbands, weight, pot_tr_.data<Real>(), box_pot_tr_ptr);
                    }
                }
                return;
            }
            for (const int ib : bands)
            {
                const T *source = get_pw(iq, ib);
                wfc_to_real_exx(source, iq);
                const Real weight = factor * static_cast<Real>(source_wg_(iq, ib) / spin_deg);
                add_source(nbands, weight, pot, box_pot_ptr);
                if (split)
                {
                    conjugate_source(tr_shift_[global_q]);
                    add_source(nbands, weight, pot_tr_.data<Real>(), box_pot_tr_ptr);
                }
            }
        });
    if (has_source)
    {
        project_fock(ik, nbands, nbasis, tmhpsi);
    }
    ModuleBase::timer::end("OperatorEXXPW", "act_op");
}

#ifdef __MPI
template <typename T, typename Device>
void OperatorEXXPW<T, Device>::transfer_source(const int owner, T *orbital, const std::size_t pitch) const
{
    if (slabs_)
    {
        for (int s = 0; s < npol_; ++s)
        {
            slabs_->transfer(owner, orbital + s * pitch);
        }
        return;
    }
    // Cached spin components are m grids apart. Broadcast one contiguous orbital.
    const int grid = exx_grid_size();
    if (npol_ == 2 && pitch != static_cast<std::size_t>(grid))
    {
        base_device::memory::synchronize_memory_2d_op<T, Device, Device>()(
            psi_mq_real, grid, orbital, pitch, grid, npol_);
        orbital = psi_mq_real;
    }
    Parallel_Common::bcast_dev<T, Device>(orbital, npol_ * grid, KP_WORLD, owner, bcast_host_.data());
}
#endif

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act_op_kpar(
    const int ik,
    const int spin,
    const bool active,
    const ModuleBase::matrix &weights,
    const std::vector<std::vector<int>> &bands)
{
    ModuleBase::timer::start("OperatorEXXPW", "act_op_kpar");
    maybe_setup_exx_grid();
    const int m = source_wg_.nc;
    const int width = npol_ * wfcpw->npwk_max;
    const int grid = exx_grid_size();
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    const Parallel_Kpoints &pools = source_points_->para_k;
    if (active)
    {
        const T *phi = get_pw(ik, 0);
        cache_targets(ik, m, width, phi);
        fock_real_.resize({npol_, m, grid});
        fock_real_.zero();
    }

    for (int iq = 0; iq < weights.nr; ++iq)
    {
        if (bands[iq].empty())
        {
            continue;
        }
        const int owner = pools.whichpool[iq];
        const int local_q = iq - pools.startk_pool[owner] + spin * pools.nks_np;
        const bool owns_q = owner == pools.my_pool;
        const bool split = tr_partner(iq);
        const Real factor = split ? Real(0.5) : Real(1.0);
        const Real *box_pot_ptr = nullptr;
        const Real *box_pot_tr_ptr = nullptr;
        if (active)
        {
            get_exx_potential<Real, Device>(
                source_points_->nmp, wfcpw, rhopw_dev_.get(), pot, tpiba, gamma_extrapolation, ik, qvec_c_[iq],
                qvec_d_[iq], false, coulomb_param_, fock_div_, erfc_div_);
            prepare_kernel(pot, &box_pot_);
            if (box_pot_.NumElements() > 0)
            {
                box_pot_ptr = box_pot_.data<Real>();
            }
            if (split)
            {
                get_exx_potential<Real, Device>(
                    source_points_->nmp, wfcpw, rhopw_dev_.get(), pot_tr_.data<Real>(), tpiba, gamma_extrapolation, ik,
                    q_tr_c_[iq], q_tr_d_[iq], false, coulomb_param_, fock_div_, erfc_div_);
                prepare_kernel(pot_tr_.data<Real>(), &box_pot_tr_);
                if (box_pot_tr_.NumElements() > 0)
                {
                    box_pot_tr_ptr = box_pot_tr_.data<Real>();
                }
            }
            if (owns_q && local_q == ik)
            {
                add_same_k(ik, bands[iq], spin_deg, factor);
                if (split)
                {
                    for (const int ib : bands[iq])
                    {
                        const std::size_t offset = static_cast<std::size_t>(ib) * grid;
                        syncmem_complex_op()(psi_mq_real, targets_.data<T>() + offset, grid);
                        conjugate_source(tr_shift_[iq]);
                        const Real weight = factor * static_cast<Real>(weights(iq, ib) / spin_deg);
                        add_source(m, weight, pot_tr_.data<Real>(), box_pot_tr_ptr);
                    }
                }
                continue;
            }
        }
        // Even an idle pool can own a source needed by the other pools.
        for (const int ib : bands[iq])
        {
            if (owns_q)
            {
                wfc_to_real_exx(get_pw(local_q, ib), local_q);
            }
#ifdef __MPI
            transfer_source(owner, psi_mq_real, grid);
#endif
            if (active)
            {
                const Real weight = factor * static_cast<Real>(weights(iq, ib) / spin_deg);
                add_source(m, weight, pot, box_pot_ptr);
                if (split)
                {
                    conjugate_source(tr_shift_[iq]);
                    add_source(m, weight, pot_tr_.data<Real>(), box_pot_tr_ptr);
                }
            }
        }
    }
    if (active)
    {
        project_fock(ik, m, width, hpsi_.data<T>());
    }
    ModuleBase::timer::end("OperatorEXXPW", "act_op_kpar");
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::add_same_k(
    const int ik,
    const std::vector<int> &bands,
    const double spin_deg,
    const Real pair_scale) const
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
        weights[ib] = static_cast<Real>(source_wg_(ik, ib) / spin_deg) * pair_scale;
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
#ifdef __MPI
        // Let other pools work on this band while the owner evaluates its same-k pairs.
        if (source_points_->para_k.kpar > 1)
        {
            const std::size_t grid = exx_grid_size();
            T *orbital = targets_.data<T>() + j * grid;
            const std::size_t pitch = m * grid;
            transfer_source(source_points_->para_k.my_pool, orbital, pitch);
        }
#endif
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
            [&](const int iq, const int global_q, const std::vector<int> &bands)
            {
                const bool split = tr_partner(global_q);
                const double factor = split ? 0.5 : 1.0;
                const int passes = split ? 2 : 1;
                for (const int ib : bands)
                {
                    const T *source = get_pw(iq, ib);
                    wfc_to_real_exx(source, iq);
                    const double scale = factor * source_wg_(iq, ib) / spin_deg * norm;
                    for (int pass = 0; pass < passes; ++pass)
                    {
                        if (pass == 1)
                        {
                            conjugate_source(tr_shift_[global_q]);
                        }
                        const Real *kernel = pass == 0 ? pot : pot_tr_.data<Real>();
                        for (int start = 0; start < count; start += chunk)
                        {
                            const int size = std::min(chunk, count - start);
                            const T *rho = pair_densities(start, size, spin_stride, psi_mq_real, grid);
                            double *batch_energy = band + start;
                            exx_cal_energy_op<Real, Device>()(
                                size, rhopw_dev_->npw, stride, map, rho, kernel, scale, batch_energy);
                        }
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
