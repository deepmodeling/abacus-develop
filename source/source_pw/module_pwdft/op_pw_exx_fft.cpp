#include "source_pw/module_pwdft/op_pw_exx.h"

#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_pw/module_pwdft/kernels/cal_density_real_op.h"
#include "source_pw/module_pwdft/kernels/exx_batch_op.h"
#include "source_pw/module_pwdft/kernels/mul_potential_op.h"
#include "source_pw/module_pwdft/kernels/vec_mul_cx_op.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <type_traits>
#include <utility>
#include <vector>

namespace hamilt
{
namespace exx_grid
{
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

void include_wfc(
    const ModulePW::PW_Basis_K &wfc,
    const int startk,
    const int spin_mult,
    const std::vector<bool> &has_tr,
    const std::vector<std::array<int, 3>> &tr_shift,
    int *gmin,
    int *gmax)
{
    const int nq_local = std::max(1, wfc.nks / spin_mult);
    for (int ik = 0; ik < wfc.nks; ++ik)
    {
        const int q_global = startk + (ik % nq_local);
        const bool tr = static_cast<std::size_t>(q_global) < has_tr.size() && has_tr[q_global];
        for (int ig = 0; ig < wfc.npwk[ik]; ++ig)
        {
            const ModuleBase::Vector3<double> g = wfc.getgdirect(ik, ig);
            for (int axis = 0; axis < 3; ++axis)
            {
                const int h = static_cast<int>(std::lround(g[axis]));
                gmin[axis] = std::min(gmin[axis], h);
                gmax[axis] = std::max(gmax[axis], h);
                if (tr)
                {
                    const int h_tr = -h - tr_shift[q_global][axis];
                    gmin[axis] = std::min(gmin[axis], h_tr);
                    gmax[axis] = std::max(gmax[axis], h_tr);
                }
            }
        }
    }
}

void grid_shape(
    const ModulePW::PW_Basis_K &target,
    const ModulePW::PW_Basis_K &source,
    const ModulePW::PW_Basis &rho,
    const bool shared,
    const int spin_mult,
    const int startk,
    const std::vector<bool> &has_tr,
    const std::vector<std::array<int, 3>> &tr_shift,
    int *shape)
{
    int gmin[3] = {0, 0, 0};
    int gmax[3] = {0, 0, 0};
    int hmax[3] = {0, 0, 0};
    if (&source == &target)
    {
        include_wfc(source, startk, spin_mult, has_tr, tr_shift, gmin, gmax);
    }
    else
    {
        const std::vector<bool> no_tr;
        const std::vector<std::array<int, 3>> no_shift;
        include_wfc(target, 0, 1, no_tr, no_shift, gmin, gmax);
        include_wfc(source, startk, spin_mult, has_tr, tr_shift, gmin, gmax);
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
        // Only ACE broadcasts real-space orbitals between pools.
        if (shared)
        {
            Parallel_Reduce::reduce_min(gmin[axis]);
            Parallel_Reduce::reduce_max(gmax[axis]);
            Parallel_Reduce::reduce_max(hmax[axis]);
        }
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

int box_index(
    const ModuleBase::Vector3<double> &g,
    int nx,
    int ny,
    int nz)
{
    const int x = std::lround(g.x);
    const int y = std::lround(g.y);
    const int z = std::lround(g.z);
    return ((x < 0 ? x + nx : x) * ny + (y < 0 ? y + ny : y)) * nz + (z < 0 ? z + nz : z);
}

} // namespace exx_grid

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::maybe_setup_exx_grid() const
{
    if (exx_sg_init)
    {
        return;
    }
    exx_sg_init = true;
    setup_exx_small_grid();
    if (exx_sg_ok || (device_ == ct::DeviceType::CpuDevice && exx_grid_active()))
    {
        setup_grid_maps();
    }
#if defined(__MPI) && !defined(__CUDA_MPI) && !defined(__NCCL_PARALLEL_DEVICE)
    if (device_ == ct::DeviceType::GpuDevice && source_points_->para_k.kpar > 1 && !slabs_)
    {
        const std::size_t count = static_cast<std::size_t>(npol_) * exx_grid_size();
        bcast_host_.resize(count);
    }
#endif
}

template <typename T, typename Device>
bool OperatorEXXPW<T, Device>::exx_grid_active() const
{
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
    return !exx_sg_ok && device_ == ct::DeviceType::GpuDevice ? rhopw_dev_->ig2ixyz_gpu : rho_map_.data<int>();
}

template <typename T, typename Device>
const int *OperatorEXXPW<T, Device>::active_map_wfc(const ModulePW::PW_Basis_K &basis, int ik) const
{
    const int *map = !exx_sg_ok && device_ == ct::DeviceType::GpuDevice
                         ? basis.ig2ixyz_k
                         : (&basis == wfcpw ? target_map_ : source_map_).data<int>();
    return map + static_cast<std::size_t>(ik) * basis.npwk_max;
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
                exx_batch_scatter_wfc<T, Device>(
                    count, wfcpw->npwk[ik], grid, active_map_wfc(*wfcpw, ik), input, width, box);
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
            exx_batch_scatter_wfc<T, Device>(
                1, source_basis_->npwk[iq], grid, active_map_wfc(*source_basis_, iq), input, stride, box);
            exx_batch_fft_exec<T, Device>(batch_plan(1), box, false);
        }
        else
        {
            source_basis_->recip_to_real(ctx, input, box, iq);
        }
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::conjugate_source(const std::array<int, 3> &shift) const
{
    const bool local = exx_grid_active();
    const int nx = local && exx_sg_ok ? sg_nx : wfcpw->nx;
    const int ny = local && exx_sg_ok ? sg_ny : wfcpw->ny;
    const int nz = local && exx_sg_ok ? sg_nz : wfcpw->nz;
    const int nplane = local ? nz : wfcpw->nplane;
    const int startz = local ? 0 : wfcpw->startz_current;
    exx_conjugate_source<T, Device>(nx, ny, nz, nplane, startz, shift[0], shift[1], shift[2], psi_mq_real);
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
void OperatorEXXPW<T, Device>::prepare_kernel(const Real *pot_in, ct::Tensor *box_pot_out) const
{
    if (exx_grid_active() && !compact_kernel())
    {
        const int grid = exx_grid_size();
        // The map is immutable. Only the retained G entries change with k and q.
        if (box_pot_out->NumElements() == 0)
        {
            box_pot_out->resize({grid});
            box_pot_out->zero();
        }
        const Real scale = Real(1) / grid;
        exx_expand_pot<Real, Device>(rhopw_dev_->npw, active_map_rho(), pot_in, scale, box_pot_out->data<Real>());
    }
}

template <typename T, typename Device>
const T *OperatorEXXPW<T, Device>::pair_potential(
    const int start,
    const int count,
    const std::size_t spin_stride,
    const T *source,
    const std::size_t source_stride,
    const Real *pot_in,
    const Real *box_pot_in) const
{
    T *rho = pair_densities(start, count, spin_stride, source, source_stride);
    if (!exx_grid_active())
    {
        mul_potential_op<T, Device>()(count, rhopw_dev_->npw, pot_in, rho);
        rhopw_dev_->recip_to_real<T, T, Device>(rho, density_real);
        return density_real;
    }
    const int grid = exx_grid_size();
    if (compact_kernel())
    {
        exx_compact_pot(count, grid, rhopw_dev_->npw, active_map_rho(), pot_in, density_recip, rho);
    }
    else
    {
        mul_potential_op<T, Device>()(count, grid, box_pot_in, rho);
    }
    exx_batch_fft_exec<T, Device>(batch_plan(count), rho, false);
    return rho;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::add_source(
    const int nbands,
    const Real weight,
    const Real *pot_in,
    const Real *box_pot_in) const
{
    const int grid = exx_grid_size();
    const int chunk = exx_band_chunk(nbands);
    const std::size_t spin_stride = npol_ == 2 ? static_cast<std::size_t>(nbands) * grid : 0;
    for (int start = 0; start < nbands; start += chunk)
    {
        const int count = std::min(chunk, nbands - start);
        const T *potential = pair_potential(start, count, spin_stride, psi_mq_real, grid, pot_in, box_pot_in);
        T *out = fock_real_.data<T>() + static_cast<std::size_t>(start) * grid;
        exx_accum_op<T, Device>()(count, grid, spin_stride, potential, psi_mq_real, weight, out);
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
    const Real *box_pot_ptr = box_pot_.NumElements() > 0 ? box_pot_.data<Real>() : nullptr;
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
        const T *potential = pair_potential(start, count, spin_stride, source, pitch, pot, box_pot_ptr);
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
                    count, wfcpw->npwk[ik], grid, active_map_wfc(*wfcpw, ik), box, hybrid_alpha_, out, width);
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
#if !defined(__CUDA)
    // The ROCm path uses the full grid for both FFTs and source broadcasts.
    if (device_ == ct::DeviceType::GpuDevice)
    {
        return;
    }
#endif

    const bool user_set = ecutexx_user_set_;
    const double ecut_exx = ecut_exx_;

#ifdef __MPI
    // Unequal ACE pools exchange slabs of the full grid. Frozen NSCF pools are independent.
    if (slabs_)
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

    // ecut_exx selects the exchange basis; products determine the FFT size.
    int shape[3] = {0, 0, 0};
    const bool shared = source_points_->para_k.kpar > 1;
    const int startk = (source_basis_ == wfcpw && shared) ? source_points_->para_k.startk_pool[source_points_->para_k.my_pool] : 0;
    exx_grid::grid_shape(
        *wfcpw, *source_basis_, *rhopw_dev_, shared, source_points_->get_spin_mult(), startk, has_tr_, tr_shift_, shape);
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

    exx_sg_ok = true;
    if (my_rank_ == 0)
    {
        std::cout << " EXX small grid enabled: FFT (" << sg_nx << "," << sg_ny << "," << sg_nz << ") instead of ("
                  << wfcpw->nx << "," << wfcpw->ny << "," << wfcpw->nz << ") for ecut_exx = " << ecut_exx << " Ry"
                  << std::endl;
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::setup_grid_maps() const
{
    const int nx = exx_sg_ok ? sg_nx : wfcpw->nx;
    const int ny = exx_sg_ok ? sg_ny : wfcpw->ny;
    const int nz = exx_sg_ok ? sg_nz : wfcpw->nz;
    ct::Tensor rho(ct::DataType::DT_INT, {rhopw_dev_->npw});
    int *map = rho.data<int>();
    for (int ig = 0; ig < rhopw_dev_->npw; ++ig)
    {
        map[ig] = exx_grid::box_index(rhopw_dev_->gdirect[ig], nx, ny, nz);
    }
    rho_map_ = device_ == ct::DeviceType::CpuDevice ? std::move(rho) : rho.to_device<ct_Device>();

    target_map_ = build_wfc_map(*wfcpw, nx, ny, nz);
    if (source_basis_ != wfcpw)
    {
        source_map_ = build_wfc_map(*source_basis_, nx, ny, nz);
    }
}

template <typename T, typename Device>
ct::Tensor OperatorEXXPW<T, Device>::build_wfc_map(
    const ModulePW::PW_Basis_K &basis,
    int nx,
    int ny,
    int nz) const
{
    ct::Tensor host(ct::DataType::DT_INT, {basis.nks, basis.npwk_max});
    int *indices = host.data<int>();
    for (int ik = 0; ik < basis.nks; ++ik)
    {
        for (int ig = 0; ig < basis.npwk[ik]; ++ig)
        {
            indices[ik * basis.npwk_max + ig] = exx_grid::box_index(basis.getgdirect(ik, ig), nx, ny, nz);
        }
    }
    return device_ == ct::DeviceType::CpuDevice ? std::move(host) : host.to_device<ct_Device>();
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

template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace hamilt
