#include "source_pw/module_pwdft/kernels/vnl_op.h"
#include "source_pw/module_pwdft/kernels/projector_gradient_op.h"

#include <cmath>
#include <cstdint>
#include <vector>

#include "vnl_tools.hpp"

namespace hamilt
{

template <typename FPTYPE>
struct cal_vnl_op<FPTYPE, base_device::DEVICE_CPU>
{
    void operator()(
        const base_device::DEVICE_CPU *ctx,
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
        (void)ctx;
        (void)NEG_IMAG_UNIT;
        const int imag_pow_period = 4;

        // Precompute |G+k| * tpiba once per plane wave instead of once per (type, beta).
        std::vector<FPTYPE> gnorm_arr(npw);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int ig = 0; ig < npw; ++ig)
        {
            const std::int64_t g_offset = static_cast<std::int64_t>(ig) * 3;
            const FPTYPE gx = gk[g_offset + 0];
            const FPTYPE gy = gk[g_offset + 1];
            const FPTYPE gz = gk[g_offset + 2];
            gnorm_arr[ig] = std::sqrt(gx * gx + gy * gy + gz * gz) * tpiba;
        }

        int jkb_base = 0;
        int iat_base = 0;
        for (int it = 0; it < ntype; ++it)
        {
            const int nh = atom_nh[it];
            const int nbeta = atom_nb[it];
            const int na = atom_na[it];

            // Precompute ih indices belonging to each beta to avoid scanning all nh inside the ig loop.
            std::vector<int> ih_l(nh);
            std::vector<int> ih_lm(nh);
            std::vector<std::vector<int>> beta_to_ih(nbeta);
            for (int ih = 0; ih < nh; ++ih)
            {
                const int nb = static_cast<int>(indv[static_cast<std::int64_t>(it) * nhm + ih]);
                ih_l[ih] = static_cast<int>(nhtol[static_cast<std::int64_t>(it) * nhm + ih]);
                ih_lm[ih] = static_cast<int>(nhtolm[static_cast<std::int64_t>(it) * nhm + ih]);
                if (nb >= 0 && nb < nbeta)
                {
                    beta_to_ih[nb].push_back(ih);
                }
            }

            // Calculate beta in G-space using an interpolation table (single parallel region for all nbeta).
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static)
#endif
            for (int nb = 0; nb < nbeta; ++nb)
            {
                for (int ig = 0; ig < npw; ++ig)
                {
                    const FPTYPE gnorm = gnorm_arr[ig];
                    const FPTYPE vq = _polynomial_interpolation(tab, it, nb, tab_2, tab_3, DQ, gnorm);
                    const std::int64_t im = (static_cast<std::int64_t>(it) * tab_2 + nb) * 6;
                    const bool near_origin = (moments != nullptr && gnorm * moments[im + 5] < FPTYPE(0.05));

                    for (const int ih : beta_to_ih[nb])
                    {
                        const int lm = ih_lm[ih];
                        FPTYPE val = ylm[static_cast<std::int64_t>(lm) * npw + ig] * vq;
                        if (near_origin)
                        {
                            const std::int64_t g_offset = static_cast<std::int64_t>(ig) * 3;
                            const FPTYPE q[3] = {
                                gk[g_offset] * tpiba, gk[g_offset + 1] * tpiba, gk[g_offset + 2] * tpiba};
                            FPTYPE value[1] = {};
                            const FPTYPE *moments_ptr = moments + im;
                            projector_origin<FPTYPE, 0>(ih_l[ih], lm, q, moments_ptr, value);
                            val = value[0];
                        }
                        vkb1[static_cast<std::int64_t>(ih) * npw + ig] = val;
                    }
                }
            }

            // Combine vkb1 with structure factor sk and phase (-i)^l in a single collapsed parallel loop
            // instead of issuing one OpenMP barrier per (ia, ih) pair.
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static)
#endif
            for (int ia = 0; ia < na; ++ia)
            {
                for (int ih = 0; ih < nh; ++ih)
                {
                    const int iat = iat_base + ia;
                    const int jkb = jkb_base + ia * nh + ih;
                    const int phase = ih_l[ih] % imag_pow_period;
                    const FPTYPE *vkb1_row = vkb1 + static_cast<std::int64_t>(ih) * npw;
                    const std::complex<FPTYPE> *sk_row = sk + static_cast<std::int64_t>(iat) * npw;
                    std::complex<FPTYPE> *pvkb = vkb_in + static_cast<std::int64_t>(jkb) * npwx;

                    // Exact multiplication by (-i)^l in {1, -i, -1, +i} avoids redundant complex products.
                    if (phase == 0)
                    {
                        for (int ig = 0; ig < npw; ++ig)
                        {
                            const FPTYPE v = vkb1_row[ig];
                            pvkb[ig] = std::complex<FPTYPE>(v * sk_row[ig].real(), v * sk_row[ig].imag());
                        }
                    }
                    else if (phase == 1)
                    {
                        for (int ig = 0; ig < npw; ++ig)
                        {
                            const FPTYPE v = vkb1_row[ig];
                            pvkb[ig] = std::complex<FPTYPE>(v * sk_row[ig].imag(), -v * sk_row[ig].real());
                        }
                    }
                    else if (phase == 2)
                    {
                        for (int ig = 0; ig < npw; ++ig)
                        {
                            const FPTYPE v = vkb1_row[ig];
                            pvkb[ig] = std::complex<FPTYPE>(-v * sk_row[ig].real(), -v * sk_row[ig].imag());
                        }
                    }
                    else
                    {
                        for (int ig = 0; ig < npw; ++ig)
                        {
                            const FPTYPE v = vkb1_row[ig];
                            pvkb[ig] = std::complex<FPTYPE>(-v * sk_row[ig].imag(), v * sk_row[ig].real());
                        }
                    }
                }
            }

            jkb_base += na * nh;
            iat_base += na;
        }
    }
};

template struct cal_vnl_op<float, base_device::DEVICE_CPU>;
template struct cal_vnl_op<double, base_device::DEVICE_CPU>;

} // namespace hamilt
