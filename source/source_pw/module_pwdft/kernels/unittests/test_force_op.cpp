#include <gtest/gtest.h>

#if __CUDA || __UT_USE_CUDA || __ROCM || __UT_USE_ROCM

#include "source_base/module_device/memory_op.h"
#include "source_pw/module_pwdft/kernels/force_op.h"

#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

namespace
{

template <typename Real>
struct VkbSaveRevertFixture
{
    int nkb = 0;
    int zero_count = 0;
    int npw = 0;
    int ipol = 0;
    int npwx = 0;
    std::size_t sentinel_pad = 300;
    std::vector<int> gcar_zero_ptrs;
    std::vector<int> selected_rows;
    std::vector<bool> is_selected;
    std::vector<std::complex<Real>> vkb_orig;
    std::vector<std::complex<Real>> vkb_masked;
    std::vector<std::complex<Real>> vkb_save_sentinel;

    void init(int nkb_in, int zero_count_in, int npw_in, int ipol_in, int npwx_in)
    {
        nkb = nkb_in;
        zero_count = zero_count_in;
        npw = npw_in;
        ipol = ipol_in;
        npwx = npwx_in;

        const std::size_t gcar_size = static_cast<std::size_t>(ipol + 1) * static_cast<std::size_t>(npwx);
        gcar_zero_ptrs.assign(gcar_size, -1);

        const std::size_t row_offset = static_cast<std::size_t>(ipol) * static_cast<std::size_t>(npwx);
        gcar_zero_ptrs[row_offset] = zero_count;

        selected_rows.resize(static_cast<std::size_t>(zero_count));
        is_selected.assign(static_cast<std::size_t>(npw), false);

        for (int ic = 0; ic < zero_count; ++ic)
        {
            const int row = (ic * 3 + 1) % npw;
            // Pick unique row indices cleanly when zero_count <= npw.
            int unique_row = row;
            while (is_selected[static_cast<std::size_t>(unique_row)])
            {
                unique_row = (unique_row + 1) % npw;
            }
            is_selected[static_cast<std::size_t>(unique_row)] = true;
            selected_rows[static_cast<std::size_t>(ic)] = unique_row;
            gcar_zero_ptrs[row_offset + 1 + static_cast<std::size_t>(ic)] = unique_row;
        }

        const std::size_t vkb_elems = static_cast<std::size_t>(nkb) * static_cast<std::size_t>(npw);
        const std::size_t vkb_total = vkb_elems + sentinel_pad;
        const std::complex<Real> sentinel_val(Real(999.0), Real(-777.0));
        vkb_orig.assign(vkb_total, sentinel_val);
        vkb_masked.assign(vkb_total, sentinel_val);

        for (int ikb = 0; ikb < nkb; ++ikb)
        {
            for (int ig = 0; ig < npw; ++ig)
            {
                const std::size_t flat = static_cast<std::size_t>(ikb) * static_cast<std::size_t>(npw)
                                         + static_cast<std::size_t>(ig);
                const Real re = static_cast<Real>(0.125 + 0.03125 * ((ikb * 17 + ig * 5) % 97));
                const Real im = static_cast<Real>(-0.25 + 0.015625 * ((ikb * 13 + ig * 7) % 89));
                const std::complex<Real> val(re, im);
                vkb_orig[flat] = val;
                if (is_selected[static_cast<std::size_t>(ig)])
                {
                    vkb_masked[flat] = std::complex<Real>(Real(-123.0), Real(456.0));
                }
                else
                {
                    vkb_masked[flat] = val;
                }
            }
        }

        const std::size_t save_elems = static_cast<std::size_t>(nkb) * static_cast<std::size_t>(zero_count);
        const std::size_t save_total = save_elems + sentinel_pad;
        vkb_save_sentinel.assign(save_total, sentinel_val);
    }
};

template <typename Real>
void run_save_revert_round_trip(int nkb,
                                int zero_count,
                                int npw,
                                int ipol,
                                int npwx,
                                const std::complex<Real>& coeff,
                                Real tol)
{
    VkbSaveRevertFixture<Real> fx;
    fx.init(nkb, zero_count, npw, ipol, npwx);

    const std::size_t save_elems = static_cast<std::size_t>(nkb) * static_cast<std::size_t>(zero_count);
    const std::size_t vkb_elems = static_cast<std::size_t>(nkb) * static_cast<std::size_t>(npw);
    const std::size_t gcar_size = fx.gcar_zero_ptrs.size();
    const std::size_t vkb_total = fx.vkb_orig.size();
    const std::size_t save_total = fx.vkb_save_sentinel.size();

    int* d_gcar_zero_ptrs = nullptr;
    std::complex<Real>* d_vkb = nullptr;
    std::complex<Real>* d_vkb_save = nullptr;

    base_device::memory::resize_memory_op<int, base_device::DEVICE_GPU>()(d_gcar_zero_ptrs, gcar_size);
    base_device::memory::resize_memory_op<std::complex<Real>, base_device::DEVICE_GPU>()(d_vkb, vkb_total);
    base_device::memory::resize_memory_op<std::complex<Real>, base_device::DEVICE_GPU>()(d_vkb_save, save_total);

    base_device::memory::synchronize_memory_op<int, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_gcar_zero_ptrs, fx.gcar_zero_ptrs.data(), gcar_size);
    base_device::memory::synchronize_memory_op<std::complex<Real>, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_vkb, fx.vkb_orig.data(), vkb_total);
    base_device::memory::synchronize_memory_op<std::complex<Real>, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_vkb_save, fx.vkb_save_sentinel.data(), save_total);

    hamilt::saveVkbValues<Real>(d_gcar_zero_ptrs, d_vkb, d_vkb_save, nkb, zero_count, npw, ipol, npwx);

    std::vector<std::complex<Real>> save_host(save_total);
    base_device::memory::synchronize_memory_op<std::complex<Real>, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
        save_host.data(), d_vkb_save, save_total);

    std::size_t save_mismatches = 0;
    for (std::size_t idx = 0; idx < save_elems; ++idx)
    {
        const std::size_t ikb = idx / static_cast<std::size_t>(zero_count);
        const std::size_t ic = idx % static_cast<std::size_t>(zero_count);
        const int row = fx.selected_rows[ic];
        const std::size_t vkb_idx = ikb * static_cast<std::size_t>(npw) + static_cast<std::size_t>(row);
        const Real actual_re = save_host[idx].real();
        const Real actual_im = save_host[idx].imag();
        const Real expect_re = fx.vkb_orig[vkb_idx].real();
        const Real expect_im = fx.vkb_orig[vkb_idx].imag();
        const Real diff_re = std::abs(actual_re - expect_re);
        const Real diff_im = std::abs(actual_im - expect_im);
        if (diff_re > tol || diff_im > tol)
        {
            if (save_mismatches == 0)
            {
                EXPECT_NEAR(actual_re, expect_re, tol);
                EXPECT_NEAR(actual_im, expect_im, tol);
            }
            ++save_mismatches;
        }
    }
    EXPECT_EQ(save_mismatches, std::size_t(0));

    const std::complex<Real> sentinel_val(Real(999.0), Real(-777.0));
    const Real sentinel_re = sentinel_val.real();
    const Real sentinel_im = sentinel_val.imag();
    for (std::size_t idx = save_elems; idx < save_total; ++idx)
    {
        const Real actual_re = save_host[idx].real();
        const Real actual_im = save_host[idx].imag();
        EXPECT_EQ(actual_re, sentinel_re);
        EXPECT_EQ(actual_im, sentinel_im);
    }

    // Overwrite selected entries in d_vkb before calling revertVkbValues.
    base_device::memory::synchronize_memory_op<std::complex<Real>, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_vkb, fx.vkb_masked.data(), vkb_total);

    hamilt::revertVkbValues<Real>(d_gcar_zero_ptrs, d_vkb, d_vkb_save, nkb, zero_count, npw, ipol, npwx, coeff);

    std::vector<std::complex<Real>> vkb_host(vkb_total);
    base_device::memory::synchronize_memory_op<std::complex<Real>, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
        vkb_host.data(), d_vkb, vkb_total);

    std::size_t revert_mismatches = 0;
    for (int ikb = 0; ikb < nkb; ++ikb)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            const std::size_t flat = static_cast<std::size_t>(ikb) * static_cast<std::size_t>(npw)
                                     + static_cast<std::size_t>(ig);
            std::complex<Real> expected = fx.vkb_orig[flat];
            if (fx.is_selected[static_cast<std::size_t>(ig)])
            {
                expected = expected * coeff;
            }
            const Real actual_re = vkb_host[flat].real();
            const Real actual_im = vkb_host[flat].imag();
            const Real expect_re = expected.real();
            const Real expect_im = expected.imag();
            const Real diff_re = std::abs(actual_re - expect_re);
            const Real diff_im = std::abs(actual_im - expect_im);
            if (diff_re > tol || diff_im > tol)
            {
                if (revert_mismatches == 0)
                {
                    EXPECT_NEAR(actual_re, expect_re, tol);
                    EXPECT_NEAR(actual_im, expect_im, tol);
                }
                ++revert_mismatches;
            }
        }
    }
    EXPECT_EQ(revert_mismatches, std::size_t(0));

    for (std::size_t idx = vkb_elems; idx < vkb_total; ++idx)
    {
        const Real actual_re = vkb_host[idx].real();
        const Real actual_im = vkb_host[idx].imag();
        EXPECT_EQ(actual_re, sentinel_re);
        EXPECT_EQ(actual_im, sentinel_im);
    }

    base_device::memory::delete_memory_op<int, base_device::DEVICE_GPU>()(d_gcar_zero_ptrs);
    base_device::memory::delete_memory_op<std::complex<Real>, base_device::DEVICE_GPU>()(d_vkb);
    base_device::memory::delete_memory_op<std::complex<Real>, base_device::DEVICE_GPU>()(d_vkb_save);
}

TEST(ForceOpVkbGpuTest, SaveAndRevertRoundTripNonMultipleOf256Double)
{
    // 7 * 79 = 553 entries (2 * 256 + 41): exercises multi-block rounding and tail-thread guard.
    const std::complex<double> coeff_x(0.0, -1.0);
    run_save_revert_round_trip<double>(7, 79, 120, 0, 129, coeff_x, 1e-14);

    const std::complex<double> coeff_z(1.0, 0.0);
    run_save_revert_round_trip<double>(7, 79, 120, 2, 129, coeff_z, 1e-14);
}

TEST(ForceOpVkbGpuTest, SaveAndRevertRoundTripNonMultipleOf256Float)
{
    const std::complex<float> coeff_x(0.0f, -1.0f);
    run_save_revert_round_trip<float>(7, 79, 120, 0, 129, coeff_x, 1e-6f);

    const std::complex<float> coeff_y(1.0f, 0.0f);
    run_save_revert_round_trip<float>(7, 79, 120, 1, 129, coeff_y, 1e-6f);
}

TEST(ForceOpVkbGpuTest, ZeroCountNoOp)
{
    const std::complex<double> sentinel_val(77.0, -33.0);
    const std::size_t buf_len = 32;
    const std::vector<int> gcar_zero_ptrs(16, 0);
    const std::vector<std::complex<double>> vkb_init(buf_len, sentinel_val);
    const std::vector<std::complex<double>> save_init(buf_len, sentinel_val);

    int* d_gcar_zero_ptrs = nullptr;
    std::complex<double>* d_vkb = nullptr;
    std::complex<double>* d_vkb_save = nullptr;

    base_device::memory::resize_memory_op<int, base_device::DEVICE_GPU>()(d_gcar_zero_ptrs, gcar_zero_ptrs.size());
    base_device::memory::resize_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(d_vkb, buf_len);
    base_device::memory::resize_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(d_vkb_save, buf_len);

    base_device::memory::synchronize_memory_op<int, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_gcar_zero_ptrs, gcar_zero_ptrs.data(), gcar_zero_ptrs.size());
    base_device::memory::synchronize_memory_op<std::complex<double>, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_vkb, vkb_init.data(), buf_len);
    base_device::memory::synchronize_memory_op<std::complex<double>, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_vkb_save, save_init.data(), buf_len);

    const std::complex<double> coeff(0.0, -1.0);
    hamilt::saveVkbValues<double>(d_gcar_zero_ptrs, d_vkb, d_vkb_save, 4, 0, 8, 0, 8);
    hamilt::revertVkbValues<double>(d_gcar_zero_ptrs, d_vkb, d_vkb_save, 4, 0, 8, 0, 8, coeff);
    hamilt::saveVkbValues<double>(d_gcar_zero_ptrs, d_vkb, d_vkb_save, 0, 4, 8, 0, 8);
    hamilt::revertVkbValues<double>(d_gcar_zero_ptrs, d_vkb, d_vkb_save, 0, 4, 8, 0, 8, coeff);

    std::vector<std::complex<double>> vkb_host(buf_len);
    std::vector<std::complex<double>> save_host(buf_len);
    base_device::memory::synchronize_memory_op<std::complex<double>, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
        vkb_host.data(), d_vkb, buf_len);
    base_device::memory::synchronize_memory_op<std::complex<double>, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
        save_host.data(), d_vkb_save, buf_len);

    const double sentinel_re = sentinel_val.real();
    const double sentinel_im = sentinel_val.imag();
    for (std::size_t idx = 0; idx < buf_len; ++idx)
    {
        const double vkb_re = vkb_host[idx].real();
        const double vkb_im = vkb_host[idx].imag();
        const double save_re = save_host[idx].real();
        const double save_im = save_host[idx].imag();
        EXPECT_EQ(vkb_re, sentinel_re);
        EXPECT_EQ(vkb_im, sentinel_im);
        EXPECT_EQ(save_re, sentinel_re);
        EXPECT_EQ(save_im, sentinel_im);
    }

    base_device::memory::delete_memory_op<int, base_device::DEVICE_GPU>()(d_gcar_zero_ptrs);
    base_device::memory::delete_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(d_vkb);
    base_device::memory::delete_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(d_vkb_save);
}

TEST(ForceOpVkbGpuTest, LargeCountAboveOldBlockThreadOverflowFloat)
{
    // 1297 * 6493 = 8,421,421 entries (45 mod 256): old 1-block-per-entry launch exceeded INT_MAX threads.
    const std::complex<float> coeff(0.0f, -1.0f);
    run_save_revert_round_trip<float>(1297, 6493, 6495, 0, 6496, coeff, 1e-6f);
}

} // namespace

#endif // __CUDA || __UT_USE_CUDA || __ROCM || __UT_USE_ROCM
