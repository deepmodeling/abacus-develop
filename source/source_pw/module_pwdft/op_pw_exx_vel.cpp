#include "source_pw/module_pwdft/op_pw_exx.h"

#include "source_base/constants.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_pw/module_pwdft/kernels/exx_batch_op.h"
#include "source_pw/module_pwdft/kernels/mul_potential_op.h"
#include "source_pw/module_pwdft/kernels/vec_mul_cx_op.h"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <vector>

namespace hamilt
{

template <typename T, typename Device>
bool OperatorEXXPW<T, Device>::gather_velocity_bands(
    const int spin,
    ModuleBase::matrix *weights,
    std::vector<std::vector<int>> *bands) const
{
    if (!source_ready_)
    {
        return false;
    }
    return gather_bands(spin, source_wg_, weights, bands);
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::prepare_velocity_kernel(const ct::Tensor &vel_kernel_dev, ct::Tensor *box_vel_kernel) const
{
    if (!exx_grid_active() || compact_kernel())
    {
        return;
    }
    const int grid = exx_grid_size();
    const int npw = rhopw_dev_->npw;
    if (box_vel_kernel->NumElements() == 0)
    {
        box_vel_kernel->resize({3, grid});
        box_vel_kernel->zero();
    }
    const Real scale = Real(1) / grid;
    const int *map = active_map_rho();
    const Real *pot_data = vel_kernel_dev.data<Real>();
    Real *box_data = box_vel_kernel->data<Real>();
    for (int dir = 0; dir < 3; ++dir)
    {
        const Real *pot_dir = pot_data + static_cast<std::size_t>(dir) * npw;
        Real *box_dir = box_data + static_cast<std::size_t>(dir) * grid;
        exx_expand_pot<Real, Device>(npw, map, pot_dir, scale, box_dir);
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::add_source_velocity(
    const int nbands,
    const Real weight,
    const ct::Tensor &vel_kernel_dev,
    const ct::Tensor &box_vel_kernel,
    ct::Tensor *vel_rho,
    ct::Tensor *fock_dir) const
{
    const int grid = exx_grid_size();
    const int npw_rho = rhopw_dev_->npw;
    const bool local = exx_grid_active();
    const int chunk = exx_band_chunk(nbands);
    const int stride = local ? grid : npw_rho;
    const std::size_t spin_stride = npol_ == 2 ? static_cast<std::size_t>(nbands) * grid : 0;
    const std::size_t dir_real_stride = static_cast<std::size_t>(npol_) * nbands * grid;
    const int *map = local ? active_map_rho() : nullptr;
    const Real *pot_base = vel_kernel_dev.data<Real>();
    const Real *box_base = local && !compact_kernel() ? box_vel_kernel.data<Real>() : nullptr;
    const bool use_compact = local && compact_kernel();

    vel_rho->resize({chunk, stride});
    T *rho_scratch = vel_rho->data<T>();
    for (int start = 0; start < nbands; start += chunk)
    {
        const int remaining = nbands - start;
        const int count = std::min(chunk, remaining);
        const std::size_t copy_size = static_cast<std::size_t>(count) * stride;
        const T *rho = pair_densities(start, count, spin_stride, psi_mq_real, grid);
        for (int dir = 0; dir < 3; ++dir)
        {
            syncmem_complex_op()(rho_scratch, rho, copy_size);
            const T *potential = nullptr;
            if (local)
            {
                if (use_compact)
                {
                    const Real *pot_dir = pot_base + static_cast<std::size_t>(dir) * npw_rho;
                    exx_compact_pot(count, grid, npw_rho, map, pot_dir, density_recip, rho_scratch);
                }
                else
                {
                    const Real *box_dir = box_base + static_cast<std::size_t>(dir) * grid;
                    mul_potential_op<T, Device>()(count, grid, box_dir, rho_scratch);
                }
                exx_batch_fft_exec<T, Device>(batch_plan(count), rho_scratch, false);
                potential = rho_scratch;
            }
            else
            {
                const Real *pot_dir = pot_base + static_cast<std::size_t>(dir) * npw_rho;
                mul_potential_op<T, Device>()(count, npw_rho, pot_dir, rho_scratch);
                rhopw_dev_->recip_to_real<T, T, Device>(rho_scratch, density_real);
                potential = density_real;
            }
            const std::size_t out_offset =
                static_cast<std::size_t>(dir) * dir_real_stride + static_cast<std::size_t>(start) * grid;
            T *out = fock_dir->data<T>() + out_offset;
            exx_accum_op<T, Device>()(count, grid, spin_stride, potential, psi_mq_real, weight, out);
        }
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::project_fock_dir(
    const int ik,
    const int nbands,
    const int width,
    const Real scale,
    ct::Tensor *fock_dir,
    T *output) const
{
    const int grid = exx_grid_size();
    const int stride = width / npol_;
    const bool local = exx_grid_active();
    const int chunk = exx_band_chunk(nbands);
    const std::size_t dir_out_stride = static_cast<std::size_t>(nbands) * width;
    const std::size_t dir_real_stride = static_cast<std::size_t>(npol_) * nbands * grid;
    for (int dir = 0; dir < 3; ++dir)
    {
        T *dir_real = fock_dir->data<T>() + static_cast<std::size_t>(dir) * dir_real_stride;
        T *dir_out = output + static_cast<std::size_t>(dir) * dir_out_stride;
        for (int s = 0; s < npol_; ++s)
        {
            for (int start = 0; start < nbands; start += chunk)
            {
                const std::size_t row = static_cast<std::size_t>(s) * nbands + start;
                T *box = dir_real + row * grid;
                T *out = dir_out + static_cast<std::size_t>(start) * width + static_cast<std::size_t>(s) * stride;
                if (local)
                {
                    const int remaining = nbands - start;
                    const int count = std::min(chunk, remaining);
                    const int *map_wfc = active_map_wfc(*wfcpw, ik);
                    exx_batch_fft_exec<T, Device>(batch_plan(count), box, true);
                    exx_batch_gather_accum<T, Real, Device>(
                        count, wfcpw->npwk[ik], grid, map_wfc, box, scale, out, width);
                }
                else
                {
                    wfcpw->real_to_recip(ctx, box, out, ik, true, scale);
                }
            }
        }
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act_velocity(
    const int ik,
    const int nbands,
    const int nbasis,
    const int npol,
    const T *tmpsi_in,
    T *tmvpsi,
    const int vpsi_ld) const
{
    ModuleBase::timer::start("OperatorEXXPW", "act_velocity");
    if (!source_ready_)
    {
        ModuleBase::timer::end("OperatorEXXPW", "act_velocity");
        return;
    }
    if (npol != npol_ || nbasis != npol_ * vpsi_ld)
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW::act_velocity", "Incompatible EXX velocity output layout");
    }
    if (source_distributed())
    {
        ModuleBase::WARNING_QUIT(
            "OperatorEXXPW::act_velocity", "Use act_velocity_kpar when the EXX source is distributed across pools");
    }

    maybe_setup_exx_grid();
    if (has_reduced_q_)
    {
        ModuleBase::WARNING_QUIT(
            "OperatorEXXPW::act_velocity", "EXX velocity operator requires unreduced k-mesh (symmetry=-1)");
    }
    const int grid = exx_grid_size();
    const int npw_rho = rhopw_dev_->npw;
    const int spin_factor = nspin_ == 2 ? 2 : 1;
    const int nq = source_basis_->nks / spin_factor;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;

    ct::Tensor vel_kernel_dev(ct::DataTypeToEnum<Real>::value, device_, {3 * npw_rho});
    ct::Tensor box_vel_kernel(ct::DataTypeToEnum<Real>::value, device_, {0});
    ct::Tensor vel_rho(dtype_, device_, {0, 0});
    ct::Tensor fock_dir(dtype_, device_, {0, 0, 0, 0});
    std::vector<int> bands;
    bool has_source = false;

    for (int iq = 0; iq < source_basis_->nks; ++iq)
    {
        if (nspin_ == 2 && source_points_->isk[iq] != isk[ik])
        {
            continue;
        }
        active_bands(source_wg_, iq, &bands);
        if (bands.empty())
        {
            continue;
        }
        if (!has_source)
        {
            cache_targets(ik, nbands, nbasis, tmpsi_in);
            fock_dir.resize({3, npol_, nbands, grid});
            fock_dir.zero();
            has_source = true;
        }
        const int q = iq % nq;
        velocity_kernel(ik, source_points_->kvec_c[q], source_points_->kvec_d[q], vel_kernel_dev.data<Real>());
        prepare_velocity_kernel(vel_kernel_dev, &box_vel_kernel);
        for (const int ib : bands)
        {
            const T *source = get_pw(iq, ib);
            wfc_to_real_exx(source, iq);
            const Real weight = static_cast<Real>(source_wg_(iq, ib) / spin_deg);
            add_source_velocity(nbands, weight, vel_kernel_dev, box_vel_kernel, &vel_rho, &fock_dir);
        }
    }

    if (has_source)
    {
        // EXX potentials are in Rydberg units (e2 = 2); velocity uses Hartree atomic units.
        const Real scale = static_cast<Real>(ModuleBase::Ry_to_Hartree * hybrid_alpha_);
        project_fock_dir(ik, nbands, nbasis, scale, &fock_dir, tmvpsi);
    }
    ModuleBase::timer::end("OperatorEXXPW", "act_velocity");
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act_velocity_kpar(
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
    const std::vector<std::vector<int>> &bands) const
{
    ModuleBase::timer::start("OperatorEXXPW", "act_velocity_kpar");
    if (!source_ready_)
    {
        ModuleBase::timer::end("OperatorEXXPW", "act_velocity_kpar");
        return;
    }
    if (active && (npol != npol_ || nbasis != npol_ * vpsi_ld))
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW::act_velocity_kpar", "Incompatible EXX velocity output layout");
    }
    if (!source_distributed())
    {
        ModuleBase::WARNING_QUIT(
            "OperatorEXXPW::act_velocity_kpar", "Use act_velocity when the EXX source is replicated in each pool");
    }

    maybe_setup_exx_grid();
    if (has_reduced_q_)
    {
        ModuleBase::WARNING_QUIT(
            "OperatorEXXPW::act_velocity_kpar", "EXX velocity operator requires unreduced k-mesh (symmetry=-1)");
    }
    const int grid = exx_grid_size();
    const int npw_rho = rhopw_dev_->npw;
    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    const Parallel_Kpoints &pools = source_points_->para_k;

    ct::Tensor vel_kernel_dev(ct::DataTypeToEnum<Real>::value, device_, {0});
    ct::Tensor box_vel_kernel(ct::DataTypeToEnum<Real>::value, device_, {0});
    ct::Tensor vel_rho(dtype_, device_, {0, 0});
    ct::Tensor fock_dir(dtype_, device_, {0, 0, 0, 0});
    bool has_source = false;
    if (active)
    {
        cache_targets(ik, nbands, nbasis, tmpsi_in);
        vel_kernel_dev.resize({3 * npw_rho});
        fock_dir.resize({3, npol_, nbands, grid});
        fock_dir.zero();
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
        if (active)
        {
            has_source = true;
            velocity_kernel(ik, qvec_c_[iq], qvec_d_[iq], vel_kernel_dev.data<Real>());
            prepare_velocity_kernel(vel_kernel_dev, &box_vel_kernel);
        }
        // Idle pools still broadcast owned source orbitals so no pool deadlocks.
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
                const Real weight = static_cast<Real>(weights(iq, ib) / spin_deg);
                add_source_velocity(nbands, weight, vel_kernel_dev, box_vel_kernel, &vel_rho, &fock_dir);
            }
        }
    }

    if (active && has_source)
    {
        // EXX potentials are in Rydberg units (e2 = 2); velocity uses Hartree atomic units.
        const Real scale = static_cast<Real>(ModuleBase::Ry_to_Hartree * hybrid_alpha_);
        project_fock_dir(ik, nbands, nbasis, scale, &fock_dir, tmvpsi);
    }
    ModuleBase::timer::end("OperatorEXXPW", "act_velocity_kpar");
}

template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace hamilt
