#include "source_pw/module_pwdft/kernels/projector_gradient_op.h"
#include "source_pw/module_pwdft/kernels/vnl_op.h"

#include "source_pw/module_pwdft/kernels/cuda/vnl_tools_cu.hpp"
#include <cstdint>

#include <complex>

#include <base/macros/macros.h>
#include <hip/hip_runtime.h>
#include <thrust/complex.h>

#define THREADS_PER_BLOCK 256

namespace hamilt
{

template <typename FPTYPE>
__global__ void cal_vnl(
    const int ntype,
    const int npw,
    const int npwx,
    const int nhm,
    const int tab_2,
    const int tab_3,
    const int *atom_na,
    const int *atom_nb,
    const int *atom_nh,
    const FPTYPE DQ,
    const FPTYPE tpiba,
    const thrust::complex<FPTYPE> NEG_IMAG_UNIT,
    const FPTYPE *gk,
    const FPTYPE *ylm,
    const FPTYPE *indv,
    const FPTYPE *nhtol,
    const FPTYPE *nhtolm,
    const FPTYPE *tab,
    const FPTYPE *moments,
    FPTYPE *vkb1,
    const thrust::complex<FPTYPE> *sk,
    thrust::complex<FPTYPE> *vkb_in)
{
    FPTYPE vq = 0.0;
    int iat = 0, jkb = 0, ig = blockIdx.x * blockDim.x + threadIdx.x;
    if (ig >= npw)
    {
        return;
    }
    for (int it = 0; it < ntype; it++)
    {
        // calculate beta in G-space using an interpolation table
        const int nh = atom_nh[it];
        const int nbeta = atom_nb[it];

        for (int nb = 0; nb < nbeta; nb++)
        {
            const std::int64_t g_offset = static_cast<std::int64_t>(ig) * 3;
            const FPTYPE gnorm = sqrt(
                                     gk[g_offset + 0] * gk[g_offset + 0] + gk[g_offset + 1] * gk[g_offset + 1] +
                                     gk[g_offset + 2] * gk[g_offset + 2]) *
                                 tpiba;

            vq = _polynomial_interpolation(tab, it, nb, tab_2, tab_3, DQ, gnorm);

            // add spherical harmonic part
            for (int ih = 0; ih < nh; ih++)
            {
                if (nb == indv[static_cast<std::int64_t>(it) * nhm + ih])
                {
                    const int lm = static_cast<int>(nhtolm[static_cast<std::int64_t>(it) * nhm + ih]);
                    vkb1[static_cast<std::int64_t>(ih) * npw + ig] = ylm[static_cast<std::int64_t>(lm) * npw + ig] * vq;
                    const std::int64_t im = (static_cast<std::int64_t>(it) * tab_2 + nb) * 6;
                    if (moments != nullptr && gnorm * moments[im + 5] < FPTYPE(0.05))
                    {
                        // Share the regular origin value with RT-TDDFT derivatives while retaining type-level reuse.
                        const int l = static_cast<int>(nhtol[static_cast<std::int64_t>(it) * nhm + ih]);
                        const FPTYPE q[3] = {gk[g_offset] * tpiba, gk[g_offset + 1] * tpiba, gk[g_offset + 2] * tpiba};
                        FPTYPE value[1] = {};
                        projector_origin<FPTYPE, 0>(l, lm, q, moments + im, value);
                        vkb1[static_cast<std::int64_t>(ih) * npw + ig] = value[0];
                    }
                }
            } // end ih
        } // end nbeta

        // vkb1 contains all betas including angular part for type nt
        // now add the structure factor and factor (-i)^l
        for (int ia = 0; ia < atom_na[it]; ia++)
        {
            for (int ih = 0; ih < nh; ih++)
            {
                thrust::complex<FPTYPE> pref = pow(NEG_IMAG_UNIT, nhtol[static_cast<std::int64_t>(it) * nhm + ih]); //?
                thrust::complex<FPTYPE> *pvkb = vkb_in + static_cast<std::int64_t>(jkb) * npwx;
                pvkb[ig] = vkb1[static_cast<std::int64_t>(ih) * npw + ig] *
                           sk[static_cast<std::int64_t>(iat) * npw + ig] * pref;
                ++jkb;
            } // end ih
            iat++;
        } // end ia
    } // enddo
}

template <typename FPTYPE>
void cal_vnl_op<FPTYPE, base_device::DEVICE_GPU>::operator()(
    const base_device::DEVICE_GPU *ctx,
    const int &ntype,
    const int &npw,
    const int &npwx,
    const int &nhm,
    const int &tab_2,
    const int &tab_3,
    const int *atom_na,
    const int *atom_nb,
    const int *atom_nh,
    const FPTYPE &DQ,
    const FPTYPE &tpiba,
    const std::complex<FPTYPE> &NEG_IMAG_UNIT,
    const FPTYPE *gk,
    const FPTYPE *ylm,
    const FPTYPE *indv,
    const FPTYPE *nhtol,
    const FPTYPE *nhtolm,
    const FPTYPE *tab,
    const FPTYPE *moments,
    FPTYPE *vkb1,
    const std::complex<FPTYPE> *sk,
    std::complex<FPTYPE> *vkb_in)
{
    int block = npw / THREADS_PER_BLOCK + (npw % THREADS_PER_BLOCK != 0);
    hipLaunchKernelGGL(
        HIP_KERNEL_NAME(cal_vnl<FPTYPE>), dim3(block), dim3(THREADS_PER_BLOCK), 0, 0, ntype, npw, npwx, nhm, tab_2,
        tab_3, atom_na, atom_nb, atom_nh, DQ, tpiba, static_cast<thrust::complex<FPTYPE>>(NEG_IMAG_UNIT), gk, ylm, indv,
        nhtol, nhtolm, tab, moments, vkb1, reinterpret_cast<const thrust::complex<FPTYPE> *>(sk),
        reinterpret_cast<thrust::complex<FPTYPE> *>(vkb_in));

    hipCheckOnDebug();
}

template struct cal_vnl_op<float, base_device::DEVICE_GPU>;
template struct cal_vnl_op<double, base_device::DEVICE_GPU>;

} // namespace hamilt
