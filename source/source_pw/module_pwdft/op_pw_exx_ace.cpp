#include "source_base/parallel_comm.h"
#include "source_base/parallel_device.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_pw/module_pwdft/kernels/exx_cal_energy_op.h"
#include "source_pw/module_pwdft/op_pw_exx.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

namespace hamilt
{
namespace
{
// The BLAS vector length and MPI reduction count are both signed integers.
int ace_matrix_size(const int rows, const int cols)
{
    const std::size_t count = static_cast<std::size_t>(rows) * cols;
    if (count > std::numeric_limits<int>::max())
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", "ACE matrix exceeds the BLAS or MPI element count limit");
    }
    return static_cast<int>(count);
}
} // namespace

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::ace_overlaps(
    const int ik,
    const int count,
    const int width,
    const T *target) const
{
    const int rank = ace_rank_[ik];
    const int m = source_wg_.nc;
    const int npw = wfcpw->npwk[ik];
    const int stride = width / npol_;
    const std::size_t pitch = static_cast<std::size_t>(m) * wfcpw->npwk_max;
    const T *xi = ace_xi_.data<T>() + ik * npol_ * pitch;
    xi_psi_.resize({count, rank});
    T *c = xi_psi_.data<T>();
    const T one = 1.0;
    const T zero = 0.0;

    // Sum both components into C before the single pool reduction. Never read trial-state padding.
    for (int s = 0; s < npol_; ++s)
    {
        const T *bra = xi + s * pitch;
        const T *ket = target + s * stride;
        const T *beta = s == 0 ? &zero : &one;
        gemm_complex_op()('N', 'N', rank, count, npw, &one, bra, m, ket, width, beta, c, rank);
    }
#ifdef __MPI
    if (wfcpw->poolnproc > 1)
    {
        const int size = ace_matrix_size(rank, count);
        Parallel_Common::reduce_dev<T, Device>(c, size, POOL_WORLD);
    }
#endif
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act_op_ace(
    const int ik,
    const int nbands,
    const int nbasis,
    const T *tmpsi_in,
    T *tmhpsi) const
{
    const int rank = ace_rank_[ik];
    if (rank == 0)
    {
        return;
    }
    ModuleBase::timer::start("OperatorEXXPW", "act_op_ace");
    ace_overlaps(ik, nbands, nbasis, tmpsi_in);
    const int m = source_wg_.nc;
    const int npw = wfcpw->npwk[ik];
    const int stride = nbasis / npol_;
    const std::size_t pitch = static_cast<std::size_t>(m) * wfcpw->npwk_max;
    const T *xi = ace_xi_.data<T>() + ik * npol_ * pitch;
    const T *c = xi_psi_.data<T>();
    const T one = 1.0;
    const T minus_one = -1.0;
    for (int s = 0; s < npol_; ++s)
    {
        const T *bra = xi + s * pitch;
        T *out = tmhpsi + s * stride;
        gemm_complex_op()('C', 'N', npw, nbands, rank, &minus_one, bra, m, c, rank, &one, out, nbasis);
    }
    ModuleBase::timer::end("OperatorEXXPW", "act_op_ace");
}

template <typename T, typename Device>
double OperatorEXXPW<T, Device>::ace_energy(const psi::Psi<T, Device> &target, const ModuleBase::matrix &weights) const
{
    using copy_to_host = base_device::memory::synchronize_memory_op<double, base_device::DEVICE_CPU, Device>;
    const int count = target.get_nbands();
    const int width = target.get_nbasis();
    const T *data = target.get_pointer() - target.get_psi_bias();
    std::vector<double> host;
    double energy = 0.0;
    for (int ik = 0; ik < wfcpw->nks; ++ik)
    {
        const int rank = ace_rank_[ik];
        if (rank == 0)
        {
            continue;
        }
        const T *psi_k = data + static_cast<std::size_t>(ik) * count * width;
        ace_overlaps(ik, count, width, psi_k);
        // Every rank has the complete C. Count its weighted column norms once per pool.
        if (wfcpw->poolrank == 0)
        {
            band_energy_.resize({count});
            double *band = band_energy_.data<double>();
            exx_cal_energy_op<Real, Device>().ace_norms(count, rank, xi_psi_.data<T>(), band);
            if (device_ == ct::DeviceType::GpuDevice)
            {
                host.resize(count);
                copy_to_host()(host.data(), band, count);
                band = host.data();
            }
            for (int ib = 0; ib < count; ++ib)
            {
                energy -= weights(ik, ib) * band[ib];
            }
        }
    }
    return energy / (2.0 * hybrid_alpha_);
}

template <typename T, typename Device>
int OperatorEXXPW<T, Device>::scale_eigenvectors(const int ik)
{
    using CPU = base_device::DEVICE_CPU;
    const int m = source_wg_.nc;
    T *q = ace_m_.data<T>();
    eigenvalues_.resize({m});
    Real *values = eigenvalues_.data<Real>();
    container::kernels::lapack_heevd<T, ct_Device>()(m, q, m, values);
    Real *eig = values;
    std::vector<Real> host;
    if (device_ == ct::DeviceType::GpuDevice)
    {
        host.resize(m);
        base_device::memory::synchronize_memory_op<Real, CPU, Device>()(host.data(), values, m);
        eig = host.data();
    }

    // A spin-polarized source may annihilate an entire subspace of trial spinors.
    const Real cutoff = m * std::numeric_limits<Real>::epsilon() * std::abs(eig[m - 1]);
    if (eig[0] < -cutoff)
    {
        std::ostringstream msg;
        msg << "Indefinite ACE matrix -M at local k point " << ik + 1 << ", eigenvalues [" << eig[0] << ", "
            << eig[m - 1] << "], tolerance " << cutoff;
        ModuleBase::WARNING_QUIT("OperatorEXXPW", msg.str());
    }
    const int first = static_cast<int>(std::upper_bound(eig, eig + m, cutoff) - eig);
    const int rank = m - first;
    if (rank > 0)
    {
        for (int i = first; i < m; ++i)
        {
            eig[i] = Real(1) / std::sqrt(eig[i]);
        }
        Real *scale = values + first;
        if (device_ == ct::DeviceType::GpuDevice)
        {
            base_device::memory::synchronize_memory_op<Real, Device, CPU>()(scale, eig + first, rank);
        }
        T *positive = q + static_cast<std::size_t>(first) * m;
        ModuleBase::matrix_mul_vector_op<T, Device>()(m, rank, positive, m, scale, Real(1), positive, m);
    }
    return rank;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::build_projectors(const int ik, double *trace)
{
    const int m = source_wg_.nc;
    const int stride = wfcpw->npwk_max;
    const int width = npol_ * stride;
    const int npw = wfcpw->npwk[ik];
    const T *phi = get_pw(ik, 0);
    const T *w = hpsi_.data<T>();
    T *a = ace_m_.data<T>();
    const T zero = 0.0;
    const T one = 1.0;
    const T minus_one = -1.0;

    // A = -Phi^H W, with one inner product per component.
    for (int s = 0; s < npol_; ++s)
    {
        const T *p = phi + s * stride;
        const T *ws = w + s * stride;
        const T *beta = s == 0 ? &zero : &one;
        gemm_complex_op()('C', 'N', m, m, npw, &minus_one, p, width, ws, width, beta, a, m);
    }
    const bool root = wfcpw->poolrank == 0;
#ifdef __MPI
    if (wfcpw->poolnproc > 1)
    {
        const int size = ace_matrix_size(m, m);
        Parallel_Common::reduce_dev_to_root<T, Device>(a, size, POOL_WORLD, 0);
    }
#endif
    if (trace && root)
    {
        const T *diagonal = a;
        std::size_t pitch = m + 1;
        std::vector<T> host;
        if (device_ == ct::DeviceType::GpuDevice)
        {
            host.resize(m);
            base_device::memory::synchronize_memory_2d_op<T, base_device::DEVICE_CPU, Device>()(
                host.data(), 1, a, pitch, 1, m);
            diagonal = host.data();
            pitch = 1;
        }
        for (int i = 0; i < m; ++i)
        {
            *trace -= source_wg_(ik, i) * diagonal[i * pitch].real();
        }
    }

    // All plane-wave slices must use the same basis, even for degenerate eigenvalues.
    int rank = m;
    if (npol_ == 2)
    {
        rank = root ? scale_eigenvectors(ik) : 0;
#ifdef __MPI
        if (wfcpw->poolnproc > 1)
        {
            Parallel_Common::bcast_data(&rank, 1, POOL_WORLD, 0);
        }
#endif
    }
    else if (root)
    {
        lapack_potrf()('L', m, a, m);
        for (int i = 1; i < m; ++i)
        {
            T *column = a + static_cast<std::size_t>(i) * m;
            setmem_complex_op()(column, 0, i);
        }
        lapack_trtri()('L', 'N', m, a, m);
    }
    ace_rank_[ik] = rank;
    if (rank == 0)
    {
        return;
    }
    // Store Xi^H = Lambda_+^(-1/2) Q_+^H W^H or L^(-1) W^H.
    T *factor = a + static_cast<std::size_t>(m - rank) * m;
#ifdef __MPI
    if (wfcpw->poolnproc > 1)
    {
        const int size = ace_matrix_size(m, rank);
        Parallel_Common::bcast_dev<T, Device>(factor, size, POOL_WORLD);
    }
#endif
    const char trans = npol_ == 2 ? 'C' : 'N';
    T *xi = ace_xi_.data<T>() + static_cast<std::size_t>(ik) * width * m;
    for (int s = 0; s < npol_; ++s)
    {
        const T *ws = w + s * stride;
        T *bra = xi + static_cast<std::size_t>(s) * stride * m;
        gemm_complex_op()(trans, 'C', rank, npw, m, &one, factor, m, ws, width, &zero, bra, m);
    }
}

template <typename T, typename Device>
bool OperatorEXXPW<T, Device>::gather_bands(
    const int spin,
    const ModuleBase::matrix &wg,
    ModuleBase::matrix *weights,
    std::vector<std::vector<int>> *bands) const
{
    const Parallel_Kpoints &pools = source_points_->para_k;
    const int m = wg.nc;
    const bool multi = pools.kpar > 1;
    const int nq = multi ? (source_points_->get_nkstot() / source_points_->get_spin_mult())
                         : (wg.nr / source_points_->get_spin_mult());
    if (multi)
    {
        weights->create(nq, m, false);
        // Each pool owns a contiguous block of geometric q points within this spin channel.
        for (int pool = 0; pool < pools.kpar; ++pool)
        {
            const int root = pools.get_startpro_pool(pool);
            const int count = pools.nks_pool[pool] * m;
            double *block = weights->c + static_cast<std::size_t>(pools.startk_pool[pool]) * m;
            if (my_rank_ == root)
            {
                const double *local = wg.c + static_cast<std::size_t>(spin) * count;
                std::copy_n(local, count, block);
            }
#ifdef __MPI
            Parallel_Common::bcast_data(block, count, MPI_COMM_WORLD, root);
#endif
        }
    }
    bands->resize(nq);
    const ModuleBase::matrix &occupations = multi ? *weights : wg;
    const int offset = multi ? 0 : spin * nq;
    bool occupied = false;
    for (int iq = 0; iq < nq; ++iq)
    {
        const int wg_idx = offset + iq;
        active_bands(occupations, wg_idx, &(*bands)[iq]);
        occupied = occupied || !(*bands)[iq].empty();
    }
    return occupied;
}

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

    const int nq_loop = has_reduced_q_ ? static_cast<int>(full_q_.size()) : weights.nr;
    for (int idx = 0; idx < nq_loop; ++idx)
    {
        const ExxQPoint *qp = has_reduced_q_ ? &full_q_[idx] : nullptr;
        const int rep = has_reduced_q_ ? qp->rep_global : idx;
        if (bands[rep].empty())
        {
            continue;
        }
        const int owner = has_reduced_q_ ? qp->rep_pool : pools.whichpool[rep];
        const int local_q = (has_reduced_q_ ? qp->rep_local : (rep - pools.startk_pool[owner]))
                            + spin * pools.nks_np;
        const bool owns_q = owner == pools.my_pool;
        const double wscale = has_reduced_q_ ? qp->weight_scale : 1.0;
        if (active)
        {
            const ModuleBase::Vector3<double> &qc_i = has_reduced_q_ ? qp->qvec_c : qvec_c_[rep];
            const ModuleBase::Vector3<double> &qd_i = has_reduced_q_ ? qp->qvec_d : qvec_d_[rep];
            get_exx_potential(ik, qc_i, qd_i);
            prepare_kernel();
            if (owns_q && local_q == ik && (qp == nullptr || qp->identity))
            {
                const double eff_deg = spin_deg / wscale;
                add_same_k(ik, bands[rep], eff_deg);
                continue;
            }
        }
        const bool needs_rot = qp != nullptr && !qp->identity && !qp->conjugate_only;
        if (needs_rot)
        {
            psi_rot_real_.resize({grid});
        }
        // Even an idle pool can own a source needed by the other pools.
        for (const int ib : bands[rep])
        {
            T *xfer_buf = needs_rot ? psi_rot_real_.data<T>() : psi_mq_real;
            if (owns_q)
            {
                const T *source = get_pw(local_q, ib);
                if (qp != nullptr) { xfer_buf = prepare_source_orbital(*qp, local_q, source); }
                else { wfc_to_real_exx(source, local_q); }
            }
#ifdef __MPI
            transfer_source(owner, xfer_buf, grid);
#endif
            if (active)
            {
                const Real weight = static_cast<Real>(weights(rep, ib) * wscale / spin_deg);
                add_source(m, weight, xfer_buf);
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
void OperatorEXXPW<T, Device>::construct_ace(double *exx)
{
    ModuleBase::timer::start("OperatorEXXPW", "construct_ace");
    const int m = source_wg_.nc;
    const int width = npol_ * wfcpw->npwk_max;
    ace_xi_.resize({wfcpw->nks, width, m});
    ace_xi_.zero();
    ace_rank_.assign(wfcpw->nks, 0);
    hpsi_.resize({m, width});
    ace_m_.resize({m, m});

    double trace = 0.0;
    double *local_trace = exx ? &trace : nullptr;
    const int spins = nspin_ == 2 ? 2 : 1;
    const int nks = wfcpw->nks / spins;
    const Parallel_Kpoints &pools = source_points_->para_k;
    const bool single_pool = pools.kpar == 1;
    const int rounds = pools.get_max_nks_pool();
    ModuleBase::matrix weights;
    std::vector<std::vector<int>> bands;
    for (int spin = 0; spin < spins; ++spin)
    {
        bool has_source = false;
        if (single_pool)
        {
            const std::size_t size = static_cast<std::size_t>(nks) * m;
            const double *first = source_wg_.c + spin * size;
            has_source = std::any_of(first, first + size, [](double w) { return !skip_exx_band(w); });
        }
        else
        {
            has_source = gather_bands(spin, source_wg_, &weights, &bands);
        }
        if (!has_source)
        {
            continue;
        }

        for (int round = 0; round < rounds; ++round)
        {
            // Idle pools participate in the source broadcasts but have no local projection.
            const bool active = round < nks;
            const int ik = round + spin * nks;
            if (active)
            {
                hpsi_.zero();
            }
            if (single_pool)
            {
                const T *phi = get_pw(ik, 0);
                act_op(ik, m, width, phi, hpsi_.data<T>());
            }
            else
            {
                act_op_kpar(ik, spin, active, weights, bands);
            }
            if (active)
            {
                build_projectors(ik, local_trace);
            }
        }
    }
    if (exx)
    {
        Parallel_Reduce::reduce_all(trace);
        *exx = trace / (2.0 * hybrid_alpha_);
    }
    ModuleBase::timer::end("OperatorEXXPW", "construct_ace");
}

// Explicit instantiation for members defined in this translation unit.
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace hamilt
