#include "gtest/gtest.h"

#if defined(__CUDA)

#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_device/memory_op.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_hsolver/kernels/fixed_overlap.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cusolverDn.h>
#include <vector>

namespace
{

using Complex = std::complex<double>;

void build_case_matrices(int point,
                         int bands,
                         int rows,
                         std::vector<Complex>& h,
                         std::vector<Complex>& s,
                         std::vector<Complex>& projectors,
                         std::vector<Complex>& delta_proj)
{
    const size_t mat_size = static_cast<size_t>(bands) * bands;
    const size_t proj_size = static_cast<size_t>(rows) * bands;
    const size_t delta_size = static_cast<size_t>(rows) * rows;
    h.assign(mat_size, Complex(0.0, 0.0));
    s.assign(mat_size, Complex(0.0, 0.0));
    projectors.assign(proj_size, Complex(0.0, 0.0));
    delta_proj.assign(delta_size, Complex(0.0, 0.0));

    const double k_shift = 0.35 * (point + 1);
    for (int col = 0; col < bands; ++col)
    {
        for (int row = 0; row <= col; ++row)
        {
            if (row == col)
            {
                const double h_diag = 0.6 * (col + 1) + 0.1 * point;
                const double s_diag = 1.8 + 0.15 * col + 0.05 * point;
                h[row + col * bands] = Complex(h_diag, 0.0);
                s[row + col * bands] = Complex(s_diag, 0.0);
            }
            else
            {
                const double hr = 0.08 * std::cos(k_shift + row + 2 * col);
                const double hi = 0.06 * std::sin(k_shift + 2 * row - col);
                const double sr = 0.05 * std::sin(k_shift + row + col);
                const double si = 0.03 * std::cos(k_shift + row - 2 * col);
                const Complex h_val(hr, hi);
                const Complex s_val(sr, si);
                h[row + col * bands] = h_val;
                h[col + row * bands] = std::conj(h_val);
                s[row + col * bands] = s_val;
                s[col + row * bands] = std::conj(s_val);
            }
        }
    }

    for (int col = 0; col < bands; ++col)
    {
        for (int row = 0; row < rows; ++row)
        {
            const double rr = 0.15 * std::sin(0.5 * (point + 1) + row * 1.1 + col * 0.7);
            const double ri = 0.12 * std::cos(0.4 * (point + 1) + row * 0.6 - col * 0.9);
            projectors[row + col * rows] = Complex(rr, ri);
        }
    }

    for (int col = 0; col < rows; ++col)
    {
        for (int row = 0; row <= col; ++row)
        {
            if (row == col)
            {
                delta_proj[row + col * rows] = Complex(0.25 * (col + 1) - 0.1 * point, 0.0);
            }
            else
            {
                const double dr = 0.04 * std::cos(0.7 * (row + 1) + col + point);
                const double di = 0.05 * std::sin(0.9 * (row + 1) - col + point);
                const Complex d_val(dr, di);
                delta_proj[row + col * rows] = d_val;
                delta_proj[col + row * rows] = std::conj(d_val);
            }
        }
    }
}

void solve_generalized_reference(int bands,
                                 const std::vector<Complex>& h_in,
                                 const std::vector<Complex>& s_in,
                                 std::vector<double>& evals,
                                 std::vector<Complex>& evecs)
{
    evecs = h_in;
    std::vector<Complex> s_work = s_in;
    evals.assign(bands, 0.0);

    const int itype = 1;
    const char jobz = 'V';
    const char uplo = 'U';
    const int lwork_query = -1;
    Complex work_query(0.0, 0.0);
    std::vector<double> rwork(std::max(1, 3 * bands - 2), 0.0);
    int info = 0;
    zhegv_(&itype, &jobz, &uplo, &bands, evecs.data(), &bands, s_work.data(), &bands,
           evals.data(), &work_query, &lwork_query, rwork.data(), &info);
    ASSERT_EQ(info, 0);

    const int lwork = std::max(1, static_cast<int>(work_query.real()));
    std::vector<Complex> work(lwork, Complex(0.0, 0.0));
    zhegv_(&itype, &jobz, &uplo, &bands, evecs.data(), &bands, s_work.data(), &bands,
           evals.data(), work.data(), &lwork, rwork.data(), &info);
    ASSERT_EQ(info, 0);
}

void add_whitened_perturbation_gpu(int bands,
                                   int rows,
                                   const Complex* d_h_base,
                                   const Complex* d_r_white,
                                   const Complex* d_delta,
                                   Complex* d_tmp_rx_b,
                                   Complex* d_h_out)
{
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    const size_t h_bytes = static_cast<size_t>(bands) * bands;
    base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_GPU>()(
        d_h_out, d_h_base, h_bytes);
    // d_tmp_rx_b = D * R_white  (rows x bands)
    ModuleBase::gemm_op<Complex, base_device::DEVICE_GPU>()(
        'N', 'N', rows, bands, rows, &one, d_delta, rows, d_r_white, rows, &zero, d_tmp_rx_b, rows);
    // d_h_out = H_white + R_white^H * d_tmp_rx_b  (bands x bands)
    ModuleBase::gemm_op<Complex, base_device::DEVICE_GPU>()(
        'C', 'N', bands, bands, rows, &one, d_r_white, rows, d_tmp_rx_b, rows, &one, d_h_out, bands);
}

void verify_rotated_outer_products(int bands,
                                   int rows,
                                   const std::vector<Complex>& rotated,
                                   const std::vector<Complex>& reference,
                                   double tol)
{
    // Eigenvectors corresponding to distinct eigenvalues are unique up to column phase;
    // compare per-band outer products r_b * r_b^H to avoid phase sensitivity.
    double max_diff = 0.0;
    for (int band = 0; band < bands; ++band)
    {
        for (int c = 0; c < rows; ++c)
        {
            for (int r = 0; r < rows; ++r)
            {
                const Complex gpu_val = rotated[r + band * rows] * std::conj(rotated[c + band * rows]);
                const Complex ref_val = reference[r + band * rows] * std::conj(reference[c + band * rows]);
                const double diff = std::abs(gpu_val - ref_val);
                if (diff > max_diff)
                {
                    max_diff = diff;
                }
            }
        }
    }
    EXPECT_LT(max_diff, tol);
}

} // namespace

TEST(FixedOverlapSubspaceTest, SerialMatchesGeneralizedEigensolverReference)
{
    const int points = 1;
    const int bands = 5;
    const int rows = 7;
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);

    std::vector<Complex> h;
    std::vector<Complex> s;
    std::vector<Complex> projectors;
    std::vector<Complex> delta_proj;
    build_case_matrices(0, bands, rows, h, s, projectors, delta_proj);

    // CPU reference: H_total = H + R^H * D * R, solve H_total * C = S * C * evals, R_ref = R * C.
    std::vector<Complex> tmp_dr(static_cast<size_t>(rows) * bands, Complex(0.0, 0.0));
    std::vector<Complex> h_total = h;
    ModuleBase::gemm_op<Complex, base_device::DEVICE_CPU>()(
        'N', 'N', rows, bands, rows, &one, delta_proj.data(), rows, projectors.data(), rows, &zero, tmp_dr.data(), rows);
    ModuleBase::gemm_op<Complex, base_device::DEVICE_CPU>()(
        'C', 'N', bands, bands, rows, &one, projectors.data(), rows, tmp_dr.data(), rows, &one, h_total.data(), bands);

    std::vector<double> evals_ref;
    std::vector<Complex> evecs_ref;
    solve_generalized_reference(bands, h_total, s, evals_ref, evecs_ref);

    std::vector<Complex> rot_ref(static_cast<size_t>(rows) * bands, Complex(0.0, 0.0));
    ModuleBase::gemm_op<Complex, base_device::DEVICE_CPU>()(
        'N', 'N', rows, bands, bands, &one, projectors.data(), rows, evecs_ref.data(), bands, &zero, rot_ref.data(), rows);

    ModuleBase::createGpuBlasHandle();
    hsolver::FixedOverlapSubspace fixed_overlap(points, bands, rows);
    ASSERT_TRUE(fixed_overlap.available());
    EXPECT_FALSE(fixed_overlap.prepare_batch());

    Complex* d_h = nullptr;
    Complex* d_s = nullptr;
    Complex* d_r = nullptr;
    Complex* d_delta = nullptr;
    Complex* d_tmp = nullptr;
    Complex* d_h_work = nullptr;
    Complex* d_rot = nullptr;
    const size_t h_count = static_cast<size_t>(bands) * bands;
    const size_t r_count = static_cast<size_t>(rows) * bands;
    const size_t d_count = static_cast<size_t>(rows) * rows;
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_h, h_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_s, h_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_r, r_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_delta, d_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_tmp, r_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_h_work, h_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_rot, r_count);

    base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_h, h.data(), h_count);
    base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_s, s.data(), h_count);
    base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_r, projectors.data(), r_count);
    base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_delta, delta_proj.data(), d_count);

    fixed_overlap.prepare(0, d_h, d_s, d_r);
    const Complex* whitened_h = fixed_overlap.hamiltonian(0);
    const Complex* whitened_r = fixed_overlap.projectors(0);
    add_whitened_perturbation_gpu(bands, rows, whitened_h, whitened_r, d_delta, d_tmp, d_h_work);

    std::vector<double> evals_gpu(bands, 0.0);
    fixed_overlap.diagonalize(d_h_work, whitened_r, d_rot, evals_gpu.data());

    std::vector<Complex> rot_gpu(r_count, Complex(0.0, 0.0));
    base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
        rot_gpu.data(), d_rot, r_count);

    for (int band = 0; band < bands; ++band)
    {
        EXPECT_NEAR(evals_gpu[band], evals_ref[band], 1e-10) << "band=" << band;
    }
    verify_rotated_outer_products(bands, rows, rot_gpu, rot_ref, 1e-10);

    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_h);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_s);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_r);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_delta);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_tmp);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_h_work);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_rot);
    ModuleBase::destoryBLAShandle();
}

TEST(FixedOverlapSubspaceTest, BatchedMatchesSerialAndCpuReference)
{
    const int points = 3;
    const int bands = 6;
    const int rows = 8;
    const int leading = bands + 2;
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);

    ModuleBase::createGpuBlasHandle();
    hsolver::FixedOverlapSubspace fixed_overlap(points, bands, rows);
    ASSERT_TRUE(fixed_overlap.available());
    const bool has_batch = fixed_overlap.prepare_batch();
#if CUSOLVER_VERSION >= 11703
    ASSERT_TRUE(has_batch);
#else
    EXPECT_FALSE(has_batch);
#endif

    Complex* d_h = nullptr;
    Complex* d_s = nullptr;
    Complex* d_r = nullptr;
    Complex* d_delta = nullptr;
    Complex* d_tmp = nullptr;
    Complex* d_h_work = nullptr;
    Complex* d_rot = nullptr;
    const size_t h_count = static_cast<size_t>(bands) * bands;
    const size_t r_count = static_cast<size_t>(rows) * bands;
    const size_t d_count = static_cast<size_t>(rows) * rows;
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_h, h_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_s, h_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_r, r_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_delta, d_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_tmp, r_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_h_work, h_count);
    base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_rot, r_count);

    std::vector<std::vector<double>> cpu_evals(points);
    std::vector<std::vector<Complex>> cpu_rot(points);
    std::vector<std::vector<double>> serial_evals(points, std::vector<double>(bands, 0.0));
    std::vector<std::vector<Complex>> serial_rot(points, std::vector<Complex>(r_count, Complex(0.0, 0.0)));

    for (int point = 0; point < points; ++point)
    {
        std::vector<Complex> h;
        std::vector<Complex> s;
        std::vector<Complex> projectors;
        std::vector<Complex> delta_proj;
        build_case_matrices(point, bands, rows, h, s, projectors, delta_proj);

        std::vector<Complex> tmp_dr(r_count, Complex(0.0, 0.0));
        std::vector<Complex> h_total = h;
        ModuleBase::gemm_op<Complex, base_device::DEVICE_CPU>()(
            'N', 'N', rows, bands, rows, &one, delta_proj.data(), rows, projectors.data(), rows, &zero, tmp_dr.data(), rows);
        ModuleBase::gemm_op<Complex, base_device::DEVICE_CPU>()(
            'C', 'N', bands, bands, rows, &one, projectors.data(), rows, tmp_dr.data(), rows, &one, h_total.data(), bands);

        std::vector<Complex> evecs_ref;
        solve_generalized_reference(bands, h_total, s, cpu_evals[point], evecs_ref);
        cpu_rot[point].assign(r_count, Complex(0.0, 0.0));
        ModuleBase::gemm_op<Complex, base_device::DEVICE_CPU>()(
            'N', 'N', rows, bands, bands, &one, projectors.data(), rows, evecs_ref.data(), bands, &zero, cpu_rot[point].data(), rows);

        base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            d_h, h.data(), h_count);
        base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            d_s, s.data(), h_count);
        base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            d_r, projectors.data(), r_count);
        base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            d_delta, delta_proj.data(), d_count);

        fixed_overlap.prepare(point, d_h, d_s, d_r);
        const Complex* whitened_h = fixed_overlap.hamiltonian(point);
        const Complex* whitened_r = fixed_overlap.projectors(point);
        add_whitened_perturbation_gpu(bands, rows, whitened_h, whitened_r, d_delta, d_tmp, d_h_work);

        // Always verify serial diagonalize per point, and feed the batched solver when enabled.
        fixed_overlap.diagonalize(d_h_work, whitened_r, d_rot, serial_evals[point].data());
        base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
            serial_rot[point].data(), d_rot, r_count);

        if (has_batch)
        {
            fixed_overlap.capture_batch(point, d_h_work);
        }
    }

    if (has_batch)
    {
        const double sentinel = -999.5;
        std::vector<double> batch_evals(static_cast<size_t>(points) * leading, sentinel);
        fixed_overlap.diagonalize_batch(batch_evals.data(), leading);

        for (int point = 0; point < points; ++point)
        {
            for (int band = 0; band < bands; ++band)
            {
                const double batch_e = batch_evals[point * leading + band];
                EXPECT_NEAR(batch_e, cpu_evals[point][band], 1e-10) << "point=" << point << " band=" << band;
                EXPECT_NEAR(batch_e, serial_evals[point][band], 1e-11) << "point=" << point << " band=" << band;
            }
            for (int pad = bands; pad < leading; ++pad)
            {
                EXPECT_DOUBLE_EQ(batch_evals[point * leading + pad], sentinel);
            }

            fixed_overlap.rotate_batch(point, d_rot);
            std::vector<Complex> batch_rot(r_count, Complex(0.0, 0.0));
            base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
                batch_rot.data(), d_rot, r_count);
            verify_rotated_outer_products(bands, rows, batch_rot, cpu_rot[point], 1e-10);
            verify_rotated_outer_products(bands, rows, batch_rot, serial_rot[point], 1e-11);
        }
    }

    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_h);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_s);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_r);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_delta);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_tmp);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_h_work);
    base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_rot);
    ModuleBase::destoryBLAShandle();
}

#endif // __CUDA
