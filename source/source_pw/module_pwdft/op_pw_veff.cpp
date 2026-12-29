#include "op_pw_veff.h"

#include "source_base/timer.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <fftw3.h>
#include <type_traits>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace hamilt
{
namespace
{
template <typename Real>
std::shared_ptr<std::complex<Real>> allocate_fft_buffer(const std::size_t bytes)
{
    std::complex<Real> *buffer = static_cast<std::complex<Real> *>(fftw_malloc(bytes));
    return std::shared_ptr<std::complex<Real>>(buffer, fftw_free);
}

#ifdef __FLOAT_FFTW
template <>
std::shared_ptr<std::complex<float>> allocate_fft_buffer<float>(const std::size_t bytes)
{
    std::complex<float> *buffer = static_cast<std::complex<float> *>(fftwf_malloc(bytes));
    return std::shared_ptr<std::complex<float>>(buffer, fftwf_free);
}
#endif
} // namespace

template <typename T, typename Device>
Veff<OperatorPW<T, Device>>::Veff(
    const int *isk_in,
    const Real *veff_in,
    const int veff_row,
    const int veff_col,
    const ModulePW::PW_Basis_K *wfcpw_in)
{
    if (isk_in == nullptr || wfcpw_in == nullptr)
    {
        ModuleBase::WARNING_QUIT("VeffPW", "Constuctor of Operator::VeffPW is failed, please check your code!");
    }

    this->classname = "Veff";
    this->cal_type = calculation_type::pw_veff;
    this->isk = isk_in;
    this->veff = veff_in;
    // note: "veff = nullptr" means that this core does not treat potential but still treats wf.
    this->veff_row = veff_row;
    this->veff_col = veff_col;
    this->wfcpw = wfcpw_in;
    resmem_complex_op()(this->porter, this->wfcpw->nmaxgr, "Veff<PW>::porter");
    resmem_complex_op()(this->porter1, this->wfcpw->nmaxgr, "Veff<PW>::porter1");
}

template <typename T, typename Device>
Veff<OperatorPW<T, Device>>::~Veff()
{
    delmem_complex_op()(this->porter);
    delmem_complex_op()(this->porter1);
}

template <typename T, typename Device>
void Veff<OperatorPW<T, Device>>::act(
    const int nbands,
    const int nbasis,
    const int npol,
    const T *tmpsi_in,
    T *tmhpsi,
    const int ngk_ik,
    const bool is_first_node) const
{
    ModuleBase::timer::start("Operator", "veff_pw");
    if (is_first_node)
    {
        setmem_complex_op()(tmhpsi, 0, nbasis * nbands / npol);
    }
    int max_npw = nbasis / npol;
    const int current_spin = this->isk[this->ik];
    const int psi_offset = max_npw * npol;
#ifdef __DSP
    if (npol == 1)
    {
        ModuleBase::FFT_Guard guard(wfcpw->fft_bundle);
        for (int ib = 0; ib < nbands; ib += npol)
        {
            wfcpw->convolution(
                this->ctx, this->ik, this->veff_col, tmpsi_in, this->veff + current_spin * this->veff_col, tmhpsi,
                true);
            tmhpsi += psi_offset;
            tmpsi_in += psi_offset;
        }
    }
    else if (npol == 2)
    {
        const Real *current_veff[4] = {nullptr};
        for (int is = 0; is < 4; is++)
        {
            current_veff[is] = this->veff + is * this->veff_col;
        }
        for (int ib = 0; ib < nbands; ib += npol)
        {
            wfcpw->recip_to_real<T, Device>(tmpsi_in, this->porter, this->ik);
            wfcpw->recip_to_real<T, Device>(tmpsi_in + max_npw, this->porter1, this->ik);
            veff_op()(this->ctx, this->veff_col, this->porter, this->porter1, current_veff);
            wfcpw->real_to_recip<T, Device>(this->porter, tmhpsi, this->ik, true);
            wfcpw->real_to_recip<T, Device>(this->porter1, tmhpsi + max_npw, this->ik, true);
            tmhpsi += psi_offset;
            tmpsi_in += psi_offset;
        }
    }
    else
    {
        ModuleBase::WARNING_QUIT("VeffPW", "npol should be 1 or 2 or veff_col equal to 0\n");
    }
#else
    if (npol == 1)
    {
#if defined(_OPENMP) && !defined(__KML) && !defined(__MKL) && !defined(__SW)
        // Coarse-grained band-level OpenMP parallelism for single-rank-per-pool CPU PW calculations.
        // Each thread uses private aligned FFT scratch buffers with the shared thread-safe FFTW plans,
        // eliminating per-band OpenMP barriers and auxr<->porter copies.
        const int max_threads = omp_get_max_threads();
        // Small band groups leave too much work on the last occupied thread; use grid parallelism instead.
        if (std::is_same<Device, base_device::DEVICE_CPU>::value && wfcpw->poolnproc == 1 && !wfcpw->gamma_only &&
            nbands / max_threads >= 4 && max_threads > 1 && wfcpw->fft_bundle.template get_auxr_data<Real>() != nullptr)
        {
            const int nthreads = std::min(max_threads, nbands);
            const int startig = this->ik * wfcpw->npwk_max;
            const int npwk = wfcpw->npwk[this->ik];
            const int nst = wfcpw->nst;
            const int nz = wfcpw->nz;
            const int nsz = nst * nz;
            const int nrxx = wfcpw->nrxx;
            const int max_len = std::max(wfcpw->nmaxgr, nsz);
            const std::size_t buf_len = static_cast<std::size_t>(max_len);
            if (this->omp_fft_capacity_ < buf_len || this->omp_auxg_pool_.size() < static_cast<std::size_t>(nthreads))
            {
                this->omp_auxg_pool_.resize(nthreads);
                this->omp_auxr_pool_.resize(nthreads);
                const std::size_t bytes = sizeof(T) * buf_len;
                for (int tid = 0; tid < nthreads; ++tid)
                {
                    this->omp_auxg_pool_[tid] = allocate_fft_buffer<Real>(bytes);
                    this->omp_auxr_pool_[tid] = allocate_fft_buffer<Real>(bytes);
                    if (!this->omp_auxg_pool_[tid] || !this->omp_auxr_pool_[tid])
                    {
                        ModuleBase::WARNING_QUIT("VeffPW", "Failed to allocate aligned FFT scratch buffers");
                    }
                }
                this->omp_fft_capacity_ = buf_len;
            }

            const int veff_n = this->veff_col;
            const int *igl2isz_k = wfcpw->igl2isz_k + startig;
            const int *istot2ixy = wfcpw->istot2ixy;
            const Real *veff_spin = this->veff + static_cast<std::size_t>(current_spin) * veff_n;
            const Real inv_nxyz = static_cast<Real>(1.0) / static_cast<Real>(wfcpw->nxyz);

#pragma omp parallel num_threads(nthreads)
            {
                // X/Z plans retain production FFTW threading. Limit active levels
                // in each worker so FFTW cannot create another team per band.
                const int previous_active_levels = omp_get_max_active_levels();
                omp_set_max_active_levels(1);
                const int tid = omp_get_thread_num();
                T *t_auxg = this->omp_auxg_pool_[tid].get();
                T *t_auxr = this->omp_auxr_pool_[tid].get();

#pragma omp for schedule(static)
                for (int ib = 0; ib < nbands; ++ib)
                {
                    const T *psi_b = tmpsi_in + static_cast<std::size_t>(ib) * psi_offset;
                    T *hpsi_b = tmhpsi + static_cast<std::size_t>(ib) * psi_offset;

                    // 1. G-space -> Z-sticks -> backward Z FFT
                    std::fill_n(t_auxg, nsz, T(0));
                    for (int igl = 0; igl < npwk; ++igl)
                    {
                        t_auxg[igl2isz_k[igl]] = psi_b[igl];
                    }
                    wfcpw->fft_bundle.fftzbac(t_auxg, t_auxg);

                    // 2. Scatter sticks to 3D grid -> backward XY FFT
                    std::fill_n(t_auxr, nrxx, T(0));
                    for (int is = 0; is < nst; ++is)
                    {
                        const int ixy = istot2ixy[is];
                        const T *src = t_auxg + static_cast<std::size_t>(is) * nz;
                        T *dst = t_auxr + static_cast<std::size_t>(ixy) * nz;
                        std::copy_n(src, nz, dst);
                    }
                    wfcpw->fft_bundle.fftxybac(t_auxr, t_auxr);

                    // 3. Apply effective local potential in-place in real space
                    for (int ir = 0; ir < veff_n; ++ir)
                    {
                        t_auxr[ir] *= veff_spin[ir];
                    }

                    // 4. Forward XY FFT -> gather sticks -> forward Z FFT
                    wfcpw->fft_bundle.fftxyfor(t_auxr, t_auxr);
                    for (int is = 0; is < nst; ++is)
                    {
                        const int ixy = istot2ixy[is];
                        const T *src = t_auxr + static_cast<std::size_t>(ixy) * nz;
                        T *dst = t_auxg + static_cast<std::size_t>(is) * nz;
                        std::copy_n(src, nz, dst);
                    }
                    wfcpw->fft_bundle.fftzfor(t_auxg, t_auxg);

                    // 5. Accumulate back to G-space wavefunction
                    for (int igl = 0; igl < npwk; ++igl)
                    {
                        hpsi_b[igl] += inv_nxyz * t_auxg[igl2isz_k[igl]];
                    }
                }
                omp_set_max_active_levels(previous_active_levels);
            }
        }
        else
#endif
        {
            // Operate directly on the FFT bundle's aligned real-space buffer (auxr) on CPU
            // to eliminate two full nrxx-element copies per band between auxr and porter.
            T *real_buf = this->porter;
            if (std::is_same<Device, base_device::DEVICE_CPU>::value)
            {
                T *auxr = wfcpw->fft_bundle.template get_auxr_data<Real>();
                if (auxr != nullptr)
                {
                    real_buf = auxr;
                }
            }
            for (int ib = 0; ib < nbands; ib += npol)
            {
                wfcpw->recip_to_real<T, Device>(tmpsi_in, real_buf, this->ik);
                // NOTICE: when MPI threads are larger than the number of Z grids
                // veff would contain nothing, and nothing should be done in real space
                // but the 3DFFT can not be skipped, it will cause hanging
                veff_op()(this->ctx, this->veff_col, real_buf, this->veff + current_spin * this->veff_col);
                wfcpw->real_to_recip<T, Device>(real_buf, tmhpsi, this->ik, true);
                tmhpsi += psi_offset;
                tmpsi_in += psi_offset;
            }
        }
    }
    else if (npol == 2)
    {
        const Real *current_veff[4] = {nullptr};
        for (int is = 0; is < 4; is++)
        {
            current_veff[is] = this->veff + is * this->veff_col;
        }
        for (int ib = 0; ib < nbands; ib += npol)
        {
            // FFT to real space and do things.
            wfcpw->recip_to_real<T, Device>(tmpsi_in, this->porter, this->ik);
            wfcpw->recip_to_real<T, Device>(tmpsi_in + max_npw, this->porter1, this->ik);
            veff_op()(this->ctx, this->veff_col, this->porter, this->porter1, current_veff);
            // FFT back to G space.
            wfcpw->real_to_recip<T, Device>(this->porter, tmhpsi, this->ik, true);
            wfcpw->real_to_recip<T, Device>(this->porter1, tmhpsi + max_npw, this->ik, true);
            tmhpsi += psi_offset;
            tmpsi_in += psi_offset;
        }
    }
    else
    {
        ModuleBase::WARNING_QUIT("VeffPW", "npol should be 1 or 2 or veff_col equal to 0\n");
    }
#endif
    ModuleBase::timer::end("Operator", "veff_pw");
}

template <typename T, typename Device>
template <typename T_in, typename Device_in>
hamilt::Veff<OperatorPW<T, Device>>::Veff(const Veff<OperatorPW<T_in, Device_in>> *veff)
{
    this->classname = "Veff";
    this->cal_type = calculation_type::pw_veff;
    this->ik = veff->get_ik();
    this->isk = veff->get_isk();
    this->veff_col = veff->get_veff_col();
    this->veff_row = veff->get_veff_row();
    this->wfcpw = veff->get_wfcpw();
    resmem_complex_op()(this->porter, this->wfcpw->nmaxgr);
    resmem_complex_op()(this->porter1, this->wfcpw->nmaxgr);
    this->veff = veff->get_veff();
    if (this->isk == nullptr || this->veff == nullptr || this->wfcpw == nullptr)
    {
        ModuleBase::WARNING_QUIT("VeffPW", "Constuctor of Operator::VeffPW is failed, please check your code!");
    }
}

template class Veff<OperatorPW<std::complex<float>, base_device::DEVICE_CPU>>;
template class Veff<OperatorPW<std::complex<double>, base_device::DEVICE_CPU>>;
// template Veff<OperatorPW<std::complex<double>, base_device::DEVICE_CPU>>::Veff(const
// Veff<OperatorPW<std::complex<double>, base_device::DEVICE_CPU>> *veff);
#if ((defined __CUDA) || (defined __ROCM))
template class Veff<OperatorPW<std::complex<float>, base_device::DEVICE_GPU>>;
template class Veff<OperatorPW<std::complex<double>, base_device::DEVICE_GPU>>;
// template Veff<OperatorPW<std::complex<double>, base_device::DEVICE_GPU>>::Veff(const
// Veff<OperatorPW<std::complex<double>, base_device::DEVICE_GPU>> *veff);
#endif
} // namespace hamilt
