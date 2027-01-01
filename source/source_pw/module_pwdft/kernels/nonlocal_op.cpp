#include "source_pw/module_pwdft/kernels/nonlocal_op.h"

#include <cstdint>
#include <vector>

namespace hamilt
{

template <typename FPTYPE>
struct nonlocal_pw_op<FPTYPE, base_device::DEVICE_CPU>
{
    void operator()(
        const base_device::DEVICE_CPU * /*dev*/,
        const int &l1,
        const int &l2,
        const int &l3,
        int &sum,
        int &iat,
        const int &spin,
        const int &nkb,
        const int &deeq_x,
        const int &deeq_y,
        const int &deeq_z,
        const FPTYPE *deeq,
        std::complex<FPTYPE> *ps,
        const std::complex<FPTYPE> *becp)
    {
        const std::int64_t l2_64 = l2;
        const std::int64_t l3_64 = l3;
        const std::int64_t nkb_64 = nkb;
        const std::int64_t deeq_y_64 = deeq_y;
        const std::int64_t deeq_z_64 = deeq_z;
        const std::int64_t spin_iat_base = static_cast<std::int64_t>(spin) * deeq_x + iat;
        const std::int64_t sum_64 = sum;

#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static)
#endif
        for (int ii = 0; ii < l1; ++ii)
        {
            // each atom has nproj, means this is with structure factor;
            // each projector (each atom) must multiply coefficient
            // with all the other projectors.
            for (int kk = 0; kk < l3; ++kk)
            {
                const std::int64_t projector_offset = sum_64 + static_cast<std::int64_t>(ii) * l3_64;
                std::complex<FPTYPE> *ps_row = ps + (projector_offset + kk) * l2_64;
                const FPTYPE *deeq_base = deeq + ((spin_iat_base + ii) * deeq_y_64) * deeq_z_64 + kk;

                // Gather the strided deeq column once per (atom, projector) into a contiguous buffer
                // so the inner contraction over xx streams both deeq_col and becp linearly,
                // and writes to ps_row[jj] with unit stride.
                constexpr int kStackLimit = 64;
                FPTYPE stack_buf[kStackLimit];
                std::vector<FPTYPE> heap_buf;
                FPTYPE *deeq_col = stack_buf;
                if (l3 > kStackLimit)
                {
                    heap_buf.resize(l3);
                    deeq_col = heap_buf.data();
                }
                for (int xx = 0; xx < l3; ++xx)
                {
                    deeq_col[xx] = deeq_base[static_cast<std::int64_t>(xx) * deeq_z_64];
                }

                for (int jj = 0; jj < l2; ++jj)
                {
                    const std::complex<FPTYPE> *becp_row =
                        becp + static_cast<std::int64_t>(jj) * nkb_64 + projector_offset;
                    FPTYPE acc_re = FPTYPE(0);
                    FPTYPE acc_im = FPTYPE(0);
                    for (int xx = 0; xx < l3; ++xx)
                    {
                        const FPTYPE d = deeq_col[xx];
                        acc_re += d * becp_row[xx].real();
                        acc_im += d * becp_row[xx].imag();
                    }
                    ps_row[jj] += std::complex<FPTYPE>(acc_re, acc_im);
                }
            }
        }
        sum += l1 * l3;
        iat += l1;
    }

    void operator()(
        const base_device::DEVICE_CPU * /*dev*/,
        const int &l1,
        const int &l2,
        const int &l3,
        int &sum,
        int &iat,
        const int &nkb,
        const int &deeq_x,
        const int &deeq_y,
        const int &deeq_z,
        const std::complex<FPTYPE> *deeq_nc,
        std::complex<FPTYPE> *ps,
        const std::complex<FPTYPE> *becp)
    {
        const std::int64_t l2_64 = l2;
        const std::int64_t l3_64 = l3;
        const std::int64_t nkb_64 = nkb;
        const std::int64_t deeq_y_64 = deeq_y;
        const std::int64_t deeq_z_64 = deeq_z;
        const std::int64_t spin_stride = static_cast<std::int64_t>(deeq_x) * deeq_y_64 * deeq_z_64;
        const std::int64_t sum_64 = sum;

#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static)
#endif
        for (int ii = 0; ii < l1; ++ii)
        {
            // each atom has nproj, means this is with structure factor;
            // each projector (each atom) must multiply coefficient
            // with all the other projectors.
            for (int kk = 0; kk < l3; ++kk)
            {
                const std::int64_t projector_offset = sum_64 + static_cast<std::int64_t>(ii) * l3_64;
                std::complex<FPTYPE> *ps_row = ps + (projector_offset + kk) * l2_64;
                const std::int64_t deeq_row_offset =
                    ((static_cast<std::int64_t>(iat) + ii) * deeq_y_64 + kk) * deeq_z_64;
                const std::complex<FPTYPE> *d0 = deeq_nc + deeq_row_offset;
                const std::complex<FPTYPE> *d1 = d0 + spin_stride;
                const std::complex<FPTYPE> *d2 = d1 + spin_stride;
                const std::complex<FPTYPE> *d3 = d2 + spin_stride;

                for (int jj = 0; jj < l2; jj += 2)
                {
                    const std::complex<FPTYPE> *becp1_row =
                        becp + static_cast<std::int64_t>(jj) * nkb_64 + projector_offset;
                    const std::complex<FPTYPE> *becp2_row = becp1_row + nkb_64;
                    std::complex<FPTYPE> acc0(0, 0);
                    std::complex<FPTYPE> acc1(0, 0);
                    for (int xx = 0; xx < l3; ++xx)
                    {
                        const std::complex<FPTYPE> b1 = becp1_row[xx];
                        const std::complex<FPTYPE> b2 = becp2_row[xx];
                        acc0 += d0[xx] * b1 + d1[xx] * b2;
                        acc1 += d2[xx] * b1 + d3[xx] * b2;
                    }
                    ps_row[jj] += acc0;
                    ps_row[jj + 1] += acc1;
                }
            }
        }
        iat += l1;
        sum += l1 * l3;
    }
};

template struct nonlocal_pw_op<float, base_device::DEVICE_CPU>;
template struct nonlocal_pw_op<double, base_device::DEVICE_CPU>;

} // namespace hamilt
