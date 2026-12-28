#include "source_base/kernels/math_ylm_op.h"

#include "source_base/module_device/memory_op.h"

#include <complex>
#include <gtest/gtest.h>
#include <vector>

class TestModuleBaseMathMultiDevice : public ::testing::Test
{
protected:
    // xx = tf.random.uniform([100], minval=-4, maxval=4, dtype = tf.float64)

  const base_device::DEVICE_CPU* cpu_ctx = {};
  const base_device::DEVICE_GPU* gpu_ctx = {};

  int ng = 59, lmax = 1;

  double SQRT2 = 1.4142135623730951, PI = 3.1415926535897931, PI_HALF = 1.5707963267948966,
         FOUR_PI = 12.566370614359172, SQRT_INVERSE_FOUR_PI = 0.28209479177387814;

  std::vector<double> g
      = {2,  -2, -2, 1,  -1, -1, 0,  0,  0,  -1, 1,  1,  -2, 2,  2,  2,  -2, 0,  1,  -1, 1,  0,  0,  2,  -1, 1,
         3,  2,  -2, 2,  1,  -1, 3,  -1, 1,  -3, -2, 2,  -2, 1,  -1, -3, 0,  0,  -2, -1, 1,  -1, -2, 2,  0,  2,
         0,  -2, 1,  1,  -1, 0,  2,  0,  -1, 3,  1,  3,  -1, -1, 2,  0,  0,  1,  1,  1,  0,  2,  2,  3,  -1, 1,
         2,  0,  2,  1,  1,  3,  1,  1,  -3, 0,  2,  -2, -1, 3,  -1, 2,  2,  -2, 1,  3,  -1, 3,  1,  -1, 2,  2,
         0,  1,  3,  1,  3,  1,  1,  2,  2,  2,  -1, -3, 1,  -2, -2, 2,  -2, -2, -2, -3, -1, -1, -1, -3, -1, -2,
         -2, 0,  -3, -1, 1,  1,  -3, -1, 0,  -2, 0,  -1, -1, 1,  -2, 0,  2,  1,  -3, 1,  0,  -2, 2,  -1, -1, 3,
         -1, -1, -3, -2, 0,  -2, -3, 1,  -1, 0,  -2, -2, -1, -1, -1, -2, 0,  0,  -3, 1,  1};
  std::vector<double> expected_ylm = {0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      0.282095,
                                      -0.282095,
                                      -0.282095,
                                      0,
                                      0.282095,
                                      0.282095,
                                      0,
                                      0.282095,
                                      0.488603,
                                      0.441958,
                                      0.282095,
                                      0.441958,
                                      -0.441958,
                                      -0.282095,
                                      -0.441958,
                                      -0.488603,
                                      -0.282095,
                                      0,
                                      -0.345494,
                                      -0.282095,
                                      0,
                                      0.147319,
                                      -0.147319,
                                      0,
                                      0.282095,
                                      0.345494,
                                      0.147319,
                                      0.345494,
                                      0.441958,
                                      -0.441958,
                                      -0.345494,
                                      -0.147319,
                                      -0.282095,
                                      -0.147319,
                                      -0.147319,
                                      0,
                                      0.147319,
                                      0.147319,
                                      0.282095,
                                      0.147319,
                                      0.282095,
                                      -0.282095,
                                      -0.147319,
                                      -0.147319,
                                      0,
                                      0.147319,
                                      -0.147319,
                                      0,
                                      0.282095,
                                      0.345494,
                                      0.147319,
                                      0.345494,
                                      0.441958,
                                      -0.441958,
                                      -0.345494,
                                      -0.147319,
                                      -0.345494,
                                      -0.282095,
                                      0,
                                      0.147319,
                                      -0.282095,
                                      -0.282095,
                                      -2.99183e-17,
                                      0.282095,
                                      0.282095,
                                      -0.345494,
                                      -0.282095,
                                      -0,
                                      0.147319,
                                      -0.282095,
                                      -0.147319,
                                      0.147319,
                                      0.282095,
                                      -0.147319,
                                      -0,
                                      0.282095,
                                      0.345494,
                                      -0.345494,
                                      -0.282095,
                                      -2.99183e-17,
                                      0.147319,
                                      -0.441958,
                                      -0.488603,
                                      -0.282095,
                                      -2.11554e-17,
                                      -0.441958,
                                      -0.345494,
                                      -0.147319,
                                      -0.147319,
                                      -2.11554e-17,
                                      0.147319,
                                      -0.282095,
                                      -0.147319,
                                      -0.441958,
                                      -0.345494,
                                      -0.147319,
                                      -0.441958,
                                      -0.282095,
                                      0.147319,
                                      0.282095,
                                      0.282095,
                                      0.441958,
                                      0.147319,
                                      0.345494,
                                      0.441958,
                                      -0.147319,
                                      -2.99183e-17,
                                      0.282095,
                                      0.345494,
                                      -0.147319,
                                      -2.11554e-17,
                                      0.147319,
                                      0.147319,
                                      0.345494,
                                      0.441958,
                                      -2.11554e-17,
                                      0.282095,
                                      0.488603,
                                      0.441958,
                                      0.282095,
                                      0.282095,
                                      -0.488603,
                                      -0.282095,
                                      -0.282095,
                                      0.345494,
                                      0.282095,
                                      -0,
                                      -0.147319,
                                      0.282095,
                                      0.147319,
                                      -0.147319,
                                      -0.282095,
                                      0.147319,
                                      -0,
                                      -0.282095,
                                      -0.345494,
                                      -0,
                                      -0.282095,
                                      -0.488603,
                                      -0.441958,
                                      0.147319,
                                      -0,
                                      -0.282095,
                                      -0.345494,
                                      0.147319,
                                      -0,
                                      -0.147319,
                                      -0.147319,
                                      -0.345494,
                                      -0.441958,
                                      -0.282095,
                                      -0.441958,
                                      -0.147319,
                                      -0.345494,
                                      -0.441958,
                                      -0.147319,
                                      -0.282095,
                                      0.441958,
                                      0.282095,
                                      0.282095,
                                      0.147319,
                                      0.441958,
                                      0.345494,
                                      0.147319,
                                      0.441958,
                                      0.488603,
                                      0.282095,
                                      -4.23108e-17,
                                      0.441958,
                                      0.345494,
                                      0.147319,
                                      0.147319,
                                      -4.23108e-17,
                                      -0.147319,
                                      0.345494,
                                      0.282095,
                                      -5.98366e-17,
                                      -0.147319};

  using delmem_var_op = base_device::memory::delete_memory_op<double, base_device::DEVICE_GPU>;
  using resmem_var_op = base_device::memory::resize_memory_op<double, base_device::DEVICE_GPU>;
  using syncmem_var_h2d_op
      = base_device::memory::synchronize_memory_op<double, base_device::DEVICE_GPU, base_device::DEVICE_CPU>;
  using syncmem_var_d2h_op
      = base_device::memory::synchronize_memory_op<double, base_device::DEVICE_CPU, base_device::DEVICE_GPU>;

  void SetUp() override
  {
  }
    void TearDown() override {
    }
};

TEST_F(TestModuleBaseMathMultiDevice, cal_ylm_real_op_cpu)
{
    double *unused_scratch = nullptr;
    std::vector<double> ylm(expected_ylm.size(), 0.0);
    ModuleBase::cal_ylm_real_op<double, base_device::DEVICE_CPU>()(cpu_ctx,
                                                                   ng,
                                                                   lmax,
                                                                   SQRT2,
                                                                   PI,
                                                                   PI_HALF,
                                                                   FOUR_PI,
                                                                   SQRT_INVERSE_FOUR_PI,
                                                                   g.data(),
                                                                   unused_scratch,
                                                                   ylm.data());

    for (std::size_t ii = 0; ii < ylm.size(); ii++)
    {
        const double diff = std::abs(ylm[ii] - expected_ylm[ii]);
        EXPECT_LT(diff, 6e-5);
    }
}

TEST_F(TestModuleBaseMathMultiDevice, cal_ylm_real_op_high_l_and_near_pole_cpu)
{
    const int high_lmax = 12;
    const int nylm = (high_lmax + 1) * (high_lmax + 1);
    const std::vector<double> dirs = {
        1.0e-8, -2.0e-8, 1.0,
        0.0, 0.0, -3.5,
        1.3, -2.1, 0.8,
    };
    const int num_dirs = 3;
    std::vector<double> ylm(static_cast<std::size_t>(nylm * num_dirs), 0.0);
    double *unused_scratch = nullptr;

    ModuleBase::cal_ylm_real_op<double, base_device::DEVICE_CPU>()(cpu_ctx,
                                                                   num_dirs,
                                                                   high_lmax,
                                                                   SQRT2,
                                                                   PI,
                                                                   PI_HALF,
                                                                   FOUR_PI,
                                                                   SQRT_INVERSE_FOUR_PI,
                                                                   dirs.data(),
                                                                   unused_scratch,
                                                                   ylm.data());

    // Near-pole Y_{1,+1} and Y_{1,-1} must not underflow to zero.
    const double c1_rad = 3.0 / FOUR_PI;
    const double c1 = std::sqrt(c1_rad);
    const double near_norm = std::sqrt(1.0e-16 + 4.0e-16 + 1.0);
    const double expected_y1p1 = -c1 * (1.0e-8 / near_norm);
    const double expected_y1m1 = -c1 * (-2.0e-8 / near_norm);
    EXPECT_NEAR(ylm[2 * num_dirs + 0], expected_y1p1, 1.0e-22);
    EXPECT_NEAR(ylm[3 * num_dirs + 0], expected_y1m1, 1.0e-22);

    // Addition theorem: sum_{m=-l}^{l} Y_{lm}(u)^2 == (2l + 1) / (4 * pi) for all l <= 12.
    for (int l = 0; l <= high_lmax; ++l)
    {
        const double expected_shell_sum = static_cast<double>(2 * l + 1) / FOUR_PI;
        for (int ig = 0; ig < num_dirs; ++ig)
        {
            double shell_sum = 0.0;
            for (int lm = l * l; lm < (l + 1) * (l + 1); ++lm)
            {
                const double val = ylm[static_cast<std::size_t>(lm * num_dirs + ig)];
                shell_sum += val * val;
            }
            EXPECT_NEAR(shell_sum, expected_shell_sum, 1.0e-13);
        }
    }
}

#if __CUDA || __UT_USE_CUDA || __ROCM || __UT_USE_ROCM
TEST_F(TestModuleBaseMathMultiDevice, cal_ylm_real_op_gpu)
{
    std::vector<double> ylm(expected_ylm.size(), 0.0);
    double *d_ylm = nullptr;
    double *d_g = nullptr;
    double *unused_scratch = nullptr;

    resmem_var_op()(d_g, g.size());
    resmem_var_op()(d_ylm, ylm.size());

    syncmem_var_h2d_op()(d_g, g.data(), g.size());
    syncmem_var_h2d_op()(d_ylm, ylm.data(), ylm.size());

    ModuleBase::cal_ylm_real_op<double, base_device::DEVICE_GPU>()(gpu_ctx,
                                                                   ng,
                                                                   lmax,
                                                                   SQRT2,
                                                                   PI,
                                                                   PI_HALF,
                                                                   FOUR_PI,
                                                                   SQRT_INVERSE_FOUR_PI,
                                                                   d_g,
                                                                   unused_scratch,
                                                                   d_ylm);

    syncmem_var_d2h_op()(ylm.data(), d_ylm, ylm.size());

    for (std::size_t ii = 0; ii < ylm.size(); ii++)
    {
        const double diff = std::abs(ylm[ii] - expected_ylm[ii]);
        EXPECT_LT(diff, 6e-5);
    }

    delmem_var_op()(d_g);
    delmem_var_op()(d_ylm);
}

TEST_F(TestModuleBaseMathMultiDevice, cal_ylm_real_op_high_l_near_pole_and_float_gpu)
{
    const int high_lmax = 12;
    const int nylm = (high_lmax + 1) * (high_lmax + 1);
    const std::vector<double> dirs_d = {
        1.0e-8, -2.0e-8, 1.0,
        0.0, -1.0e-12, 0.0,
        1.3, -2.1, 0.8,
    };
    const int num_dirs = 3;
    const std::size_t out_size = static_cast<std::size_t>(nylm * num_dirs);
    std::vector<double> ylm_cpu_d(out_size, 0.0);
    std::vector<double> ylm_gpu_d(out_size, 0.0);
    double *unused_d = nullptr;

    ModuleBase::cal_ylm_real_op<double, base_device::DEVICE_CPU>()(
        cpu_ctx, num_dirs, high_lmax, SQRT2, PI, PI_HALF, FOUR_PI, SQRT_INVERSE_FOUR_PI,
        dirs_d.data(), unused_d, ylm_cpu_d.data());

    double *d_g = nullptr;
    double *d_ylm = nullptr;
    resmem_var_op()(d_g, dirs_d.size());
    resmem_var_op()(d_ylm, out_size);
    syncmem_var_h2d_op()(d_g, dirs_d.data(), dirs_d.size());
    ModuleBase::cal_ylm_real_op<double, base_device::DEVICE_GPU>()(
        gpu_ctx, num_dirs, high_lmax, SQRT2, PI, PI_HALF, FOUR_PI, SQRT_INVERSE_FOUR_PI,
        d_g, unused_d, d_ylm);
    syncmem_var_d2h_op()(ylm_gpu_d.data(), d_ylm, out_size);
    for (std::size_t i = 0; i < out_size; ++i)
    {
        EXPECT_NEAR(ylm_gpu_d[i], ylm_cpu_d[i], 1.0e-13);
    }

    // Exercise lmax == 0 on GPU.
    std::vector<double> ylm_l0(static_cast<std::size_t>(num_dirs), 0.0);
    ModuleBase::cal_ylm_real_op<double, base_device::DEVICE_GPU>()(
        gpu_ctx, num_dirs, 0, SQRT2, PI, PI_HALF, FOUR_PI, SQRT_INVERSE_FOUR_PI,
        d_g, unused_d, d_ylm);
    syncmem_var_d2h_op()(ylm_l0.data(), d_ylm, static_cast<std::size_t>(num_dirs));
    for (int ig = 0; ig < num_dirs; ++ig)
    {
        const double actual_y00 = ylm_l0[static_cast<std::size_t>(ig)];
        EXPECT_DOUBLE_EQ(actual_y00, SQRT_INVERSE_FOUR_PI);
    }
    delmem_var_op()(d_g);
    delmem_var_op()(d_ylm);

    // Exercise single-precision float kernel on GPU.
    using resmem_f_op = base_device::memory::resize_memory_op<float, base_device::DEVICE_GPU>;
    using delmem_f_op = base_device::memory::delete_memory_op<float, base_device::DEVICE_GPU>;
    using sync_h2d_f_op = base_device::memory::synchronize_memory_op<float, base_device::DEVICE_GPU, base_device::DEVICE_CPU>;
    using sync_d2h_f_op = base_device::memory::synchronize_memory_op<float, base_device::DEVICE_CPU, base_device::DEVICE_GPU>;

    const int float_lmax = 8;
    const int float_nylm = (float_lmax + 1) * (float_lmax + 1);
    const std::size_t float_out_size = static_cast<std::size_t>(float_nylm * num_dirs);
    std::vector<float> dirs_f(dirs_d.size(), 0.0f);
    for (std::size_t i = 0; i < dirs_d.size(); ++i)
    {
        dirs_f[i] = static_cast<float>(dirs_d[i]);
    }
    std::vector<float> ylm_cpu_f(float_out_size, 0.0f);
    std::vector<float> ylm_gpu_f(float_out_size, 0.0f);
    float *unused_f = nullptr;
    const float sqrt2_f = static_cast<float>(SQRT2);
    const float pi_f = static_cast<float>(PI);
    const float pi_half_f = static_cast<float>(PI_HALF);
    const float four_pi_f = static_cast<float>(FOUR_PI);
    const float inv_sqrt_four_pi_f = static_cast<float>(SQRT_INVERSE_FOUR_PI);
    ModuleBase::cal_ylm_real_op<float, base_device::DEVICE_CPU>()(
        cpu_ctx, num_dirs, float_lmax, sqrt2_f, pi_f, pi_half_f, four_pi_f, inv_sqrt_four_pi_f,
        dirs_f.data(), unused_f, ylm_cpu_f.data());

    float *d_gf = nullptr;
    float *d_ylmf = nullptr;
    resmem_f_op()(d_gf, dirs_f.size());
    resmem_f_op()(d_ylmf, float_out_size);
    sync_h2d_f_op()(d_gf, dirs_f.data(), dirs_f.size());
    ModuleBase::cal_ylm_real_op<float, base_device::DEVICE_GPU>()(
        gpu_ctx, num_dirs, float_lmax, sqrt2_f, pi_f, pi_half_f, four_pi_f, inv_sqrt_four_pi_f,
        d_gf, unused_f, d_ylmf);
    sync_d2h_f_op()(ylm_gpu_f.data(), d_ylmf, float_out_size);
    for (std::size_t i = 0; i < float_out_size; ++i)
    {
        EXPECT_NEAR(ylm_gpu_f[i], ylm_cpu_f[i], 2.0e-5f);
    }
    delmem_f_op()(d_gf);
    delmem_f_op()(d_ylmf);
}

#endif // __CUDA || __UT_USE_CUDA || __ROCM || __UT_USE_ROCM
