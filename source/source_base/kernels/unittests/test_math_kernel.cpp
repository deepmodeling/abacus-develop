#include "source_base/constants.h"
#include "source_base/module_device/memory_op.h"
#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_external/blas_connector.h"

#include <complex>
#include <gtest/gtest.h>
#include <iostream>

class TestModuleHsolverMathKernel : public ::testing::Test
{
  protected:
    // xx = tf.random.uniform([100], minval=-4, maxval=4, dtype = tf.float64)
    std::vector<std::complex<double>> psi_L = {{-0.65412617, -0.74208893},
                                          {-2.21731157, 0.42540039},
                                          {3.36373004, -2.51647562},
                                          {-2.985111, -0.53251562},
                                          {0.37908265, 0.81605825},
                                          {1.66281318, 2.71761869},
                                          {2.2010268, 0.65498149},
                                          {1.51153638, 0.71501482},
                                          {0.53546578, 1.4564317},
                                          {-2.36701143, 1.23009056},
                                          {3.41302551, -2.3175205},
                                          {-0.27628221, -1.35701656}};

    std::vector<std::complex<double>> psi_R = {{-1.67837557e-01, -1.70017454e-01},
                                          {-2.92128115e-02, 2.82765887e-01},
                                          {-8.71641062e-02, -1.15934278e-01},
                                          {3.36269232e+00, -1.44692661e-02},
                                          {-3.81342874e-03, -1.58276988e-01},
                                          {2.33504238e-01, -1.93195840e-03},
                                          {2.45520665e-01, 6.46854620e-01},
                                          {1.58255340e+00, 2.70915699e+00},
                                          {-1.66142311e-01, 6.27839507e-02},
                                          {2.17077193e+00, 4.87104731e-01},
                                          {1.41257916e+00, 5.45282609e-01},
                                          {-1.29333636e-01, -5.04228492e-03}};

    const int dim = psi_L.size();

    const double expected_result = -5.0016151713691288;

    const base_device::DEVICE_CPU* cpu_ctx = {};
    const base_device::DEVICE_GPU* gpu_ctx = {};

    void SetUp() override
    {
    }
    void TearDown() override
    {
    }

    using zdot_real_cpu_op = ModuleBase::dot_real_op<std::complex<double>, base_device::DEVICE_CPU>;
    using zdot_real_gpu_op = ModuleBase::dot_real_op<std::complex<double>, base_device::DEVICE_GPU>;

    using resize_memory_op = base_device::memory::resize_memory_op<std::complex<double>, base_device::DEVICE_GPU>;
    using delete_memory_op = base_device::memory::delete_memory_op<std::complex<double>, base_device::DEVICE_GPU>;
    // from CPU to GPU
    using synchronize_memory_op = base_device::memory::
        synchronize_memory_op<std::complex<double>, base_device::DEVICE_GPU, base_device::DEVICE_CPU>;

    // form GPU to CPU by haozhihan
    using synchronize_memory_op_gpu = base_device::memory::
        synchronize_memory_op<std::complex<double>, base_device::DEVICE_CPU, base_device::DEVICE_GPU>;

    // about double operator by haozhihan
    using resize_memory_op_double = base_device::memory::resize_memory_op<double, base_device::DEVICE_GPU>;
    using delete_memory_op_double = base_device::memory::delete_memory_op<double, base_device::DEVICE_GPU>;
    using synchronize_memory_op_double
        = base_device::memory::synchronize_memory_op<double, base_device::DEVICE_GPU, base_device::DEVICE_CPU>;
    using synchronize_memory_op_double_gpu
        = base_device::memory::synchronize_memory_op<double, base_device::DEVICE_CPU, base_device::DEVICE_GPU>;

    // haozhihan add
    // cpu operator
    using vector_mul_real_op_cpu = ModuleBase::vector_mul_real_op<std::complex<double>, base_device::DEVICE_CPU>;
    using vector_mul_vector_op_cpu
        = ModuleBase::vector_mul_vector_op<std::complex<double>, base_device::DEVICE_CPU, double>;
    using vector_div_vector_op_cpu
        = ModuleBase::vector_div_vector_op<std::complex<double>, base_device::DEVICE_CPU, double>;
    using vector_add_vector_op_cpu
        = ModuleBase::vector_add_vector_op<std::complex<double>, base_device::DEVICE_CPU, double>;
    using axpy_op_cpu = ModuleBase::axpy_op<std::complex<double>, base_device::DEVICE_CPU>;
    using scal_op_cpu = ModuleBase::scal_op<double, base_device::DEVICE_CPU>;
    using gemv_op_cpu = ModuleBase::gemv_op<std::complex<double>, base_device::DEVICE_CPU>;
    // gpu operator
    using vector_mul_real_op_gpu = ModuleBase::vector_mul_real_op<std::complex<double>, base_device::DEVICE_GPU>;
    using vector_mul_vector_op_gpu
        = ModuleBase::vector_mul_vector_op<std::complex<double>, base_device::DEVICE_GPU, double>;
    using vector_div_vector_op_gpu
        = ModuleBase::vector_div_vector_op<std::complex<double>, base_device::DEVICE_GPU, double>;
    using vector_add_vector_op_gpu
        = ModuleBase::vector_add_vector_op<std::complex<double>, base_device::DEVICE_GPU, double>;
    using axpy_op_gpu = ModuleBase::axpy_op<std::complex<double>, base_device::DEVICE_GPU>;
    using scal_op_gpu = ModuleBase::scal_op<double, base_device::DEVICE_GPU>;
    using gemv_op_gpu = ModuleBase::gemv_op<std::complex<double>, base_device::DEVICE_GPU>;

    // haozhihan add
    std::vector<std::complex<double>> L = {{-0.65412617, -0.74208893},
                                      {-2.21731157, 0.42540039},
                                      {3.36373004, -2.51647562},
                                      {-2.985111, -0.53251562},
                                      {0.37908265, 0.81605825},
                                      {1.66281318, 2.71761869},
                                      {2.2010268, 0.65498149},
                                      {1.51153638, 0.71501482},
                                      {0.53546578, 1.4564317},
                                      {-2.36701143, 1.23009056},
                                      {3.41302551, -2.3175205},
                                      {-0.27628221, -1.35701656}};

    std::vector<std::complex<double>> R = {{-1.67837557e-01, -1.70017454e-01},
                                      {-2.92128115e-02, 2.82765887e-01},
                                      {-8.71641062e-02, -1.15934278e-01},
                                      {3.36269232e+00, -1.44692661e-02},
                                      {-3.81342874e-03, -1.58276988e-01},
                                      {2.33504238e-01, -1.93195840e-03},
                                      {2.45520665e-01, 6.46854620e-01},
                                      {1.58255340e+00, 2.70915699e+00},
                                      {-1.66142311e-01, 6.27839507e-02},
                                      {2.17077193e+00, 4.87104731e-01},
                                      {1.41257916e+00, 5.45282609e-01},
                                      {-1.29333636e-01, -5.04228492e-03}};

    // (1) for test vector_mul_real_op
    const std::vector<std::complex<double>> input = L;
    const double constant = 5.5;
    const std::vector<std::complex<double>> output_vector_mul_real_op = {{-0.11893203, -0.13492526},
                                                                             {-0.40314756, 0.07734553},
                                                                             {0.61158728, -0.45754102},
                                                                             {-0.54274745, -0.09682102},
                                                                             {0.06892412, 0.14837423},
                                                                             {0.30232967, 0.49411249},
                                                                             {0.40018669, 0.11908754},
                                                                             {0.27482480, 0.13000269},
                                                                             {0.09735741, 0.26480576},
                                                                             {-0.43036571, 0.22365283},
                                                                             {0.62055009, -0.42136736},
                                                                             {-0.05023313, -0.24673028}};

    // (2) for test vector_mul_vector_op & vector_div_vector_op
    const std::vector<double> input_double = {
        -0.65412617,
        -0.74208893,
        -2.21731157,
        0.42540039,
        3.36373004,
        -2.51647562,
        -2.985111,
        -0.53251562,
        0.37908265,
        0.81605825,
        1.66281318,
        2.71761869,
    };
    const std::vector<std::complex<double>> output_vector_mul_vector_op = {{0.42788105, 0.48541979},
                                                                           {1.64544237, -0.31568492},
                                                                           {-7.45843754, 5.57981051},
                                                                           {-1.26986738, -0.22653235},
                                                                           {1.27513170, 2.74499965},
                                                                           {-4.18442883, -6.83882118},
                                                                           {-6.57030931, -1.95519245},
                                                                           {-0.80491673, -0.38075656},
                                                                           {0.20298579, 0.55210799},
                                                                           {-1.93161921, 1.00382555},
                                                                           {5.67522380, -3.85360363},
                                                                           {-0.75082970, -3.68785357}};

    const std::vector<std::complex<double>> output_vector_div_vector_op = {{1.00000000, 1.13447369},
                                                                           {2.98793242, -0.57324718},
                                                                           {-1.51703084, 1.13492197},
                                                                           {-7.01717974, -1.25179862},
                                                                           {0.11269711, 0.24260516},
                                                                           {-0.66077063, -1.07993047},
                                                                           {-0.73733499, -0.21941613},
                                                                           {-2.83848271, -1.34271145},
                                                                           {1.41253043, 3.84198987},
                                                                           {-2.90054225, 1.50735632},
                                                                           {2.05256102, -1.39373474},
                                                                           {-0.10166335, -0.49934031}};

    // (3) for test vector_add_vector_op
    const double constant1 = 6.6;
    const double constant2 = 4.4;
    const std::vector<std::complex<double>> input1 = L;
    const std::vector<std::complex<double>> input2 = R;
    const std::vector<std::complex<double>> output_vector_add_vector_op
        = {{-5.05571797, -5.64586374},
           {-14.76279273, 4.05181248},
           {21.81709620, -17.11884992},
           {-4.90588639, -3.57826786},
           {2.48516640, 4.68956570},
           {12.00198564, 17.92778274},
           {15.60706781, 7.16903816},
           {16.93937507, 16.63938857},
           {2.80304798, 9.88869860},
           {-6.07087895, 10.26185851},
           {28.74131667, -12.89639182},
           {-2.39253058, -8.97849535}};

    // (4) for test axpy_op (compute Y = alpha * X + Y )
    const std::complex<double> alpha_axpy{-1.5, -2.5};
    const std::vector<std::complex<double>> X_axpy = L;
    std::vector<std::complex<double>> Y_axpy = R;

    const std::vector<std::complex<double>> output_axpy_op = {{-1.04187063, 2.57843137},
                                                              {4.36025552, 5.18794423},
                                                              {-11.42394822, -4.75054595},
                                                              {6.50906977, 8.24708166},
                                                              {1.46770822, -2.33007099},
                                                              {4.53333119, -8.23539294},
                                                              {-1.41856581, -5.83818462},
                                                              {1.10278588, -2.14220619},
                                                              {2.67173827, -3.46052805},
                                                              {8.79651547, 4.55949747},
                                                              {-9.50076036, -4.51100042},
                                                              {-3.10745172, 2.72118808}};

    // (5) for test scal_op (x = alpha * x)
    const std::complex<double> alpha_scal{-1.5, -2.5};
    std::vector<std::complex<double>> X_scal = L;

    const std::vector<std::complex<double>> output_scal_op = {{-0.87403307, 2.74844882},
                                                              {4.38946833, 4.90517834},
                                                              {-11.33678411, -4.63461167},
                                                              {3.14637745, 8.26155093},
                                                              {1.47152165, -2.17179400},
                                                              {4.29982696, -8.23346099},
                                                              {-1.66408648, -6.48503924},
                                                              {-0.47976752, -4.85136318},
                                                              {2.83788058, -3.52331200},
                                                              {6.62574354, 4.07239273},
                                                              {-10.91333952, -5.05628302},
                                                              {-2.97811808, 2.72623036}};

    // (6) for test gemv_op ( y = alpha * op(A) * x + beta * y )
    const std::vector<std::complex<double>> A_gemv = {// 2 * 3
                                                      {-0.87403307, 2.74844882},
                                                      {4.38946833, 4.90517834},
                                                      {-11.33678411, -4.63461167},
                                                      {3.14637745, 8.26155093},
                                                      {1.47152165, -2.17179400},
                                                      {4.29982696, -8.23346099}};

    const std::vector<std::complex<double>> X_gemv = {// 2 * 1
                                                      {-0.87403307, 2.74844882},
                                                      {4.38946833, 4.90517834}};

    std::vector<std::complex<double>> Y_gemv = {// 3 * 1
                                                {1.47152165, -2.17179400},
                                                {4.29982696, -8.23346099},
                                                {3.14637745, 8.26155093}};

    std::vector<std::complex<double>> Y_test_gemv = {// 3 * 1
                                                     {1.47152165, -2.17179400},
                                                     {4.29982696, -8.23346099},
                                                     {3.14637745, 8.26155093}};
};

// template<typename FPTYPE>
// FPTYPE zdot_real(const int &dim, const std::complex<FPTYPE>* psi_L, const std::complex<FPTYPE>* psi_R, const
// base_device::AbacusDevice_t device = base_device::CpuDevice, const bool reduce = true);
TEST_F(TestModuleHsolverMathKernel, zdot_real_op_cpu)
{
    double result = zdot_real_cpu_op()(dim, psi_L.data(), psi_R.data(), false);
    EXPECT_LT(fabs(result - expected_result), 1e-12);
}

TEST_F(TestModuleHsolverMathKernel, vector_mul_real_op_cpu)
{
    std::vector<std::complex<double>> output(input.size());
    vector_mul_real_op_cpu()(dim, output.data(), input.data(), 1.0 / constant);
    for (int i = 0; i < input.size(); i++)
    {
        EXPECT_LT(fabs(output[i].imag() - output_vector_mul_real_op[i].imag()), 1e-8);
        EXPECT_LT(fabs(output[i].real() - output_vector_mul_real_op[i].real()), 1e-8);
    }
}

TEST_F(TestModuleHsolverMathKernel, vector_mul_vector_op_cpu)
{
    const std::vector<double> real1 = {1.5, -2.0, 4.0};
    const std::vector<double> real2 = {-3.0, 0.5, 2.0};
    std::vector<double> real_result(real1.size());
    ModuleBase::vector_mul_vector_op<double, base_device::DEVICE_CPU, double>()(
        real1.size(), real_result.data(), real1.data(), real2.data(), false);
    for (std::size_t i = 0; i < real1.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(real_result[i], real1[i] * real2[i]);
    }

    const std::vector<std::complex<double>> complex1 = {{1.0, 2.0}, {-3.0, 0.5}, {2.0, -4.0}};
    const std::vector<double> real_operand = {2.0, -0.5, 1.5};
    std::vector<std::complex<double>> complex_result(complex1.size(), {0.25, -0.75});
    vector_mul_vector_op_cpu()(
        complex1.size(), complex_result.data(), complex1.data(), real_operand.data(), false);
    for (std::size_t i = 0; i < complex1.size(); ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - complex1[i] * real_operand[i]), 1e-12);
    }

    const std::vector<std::complex<double>> initial(complex1.size(), {0.25, -0.75});
    complex_result = initial;
    vector_mul_vector_op_cpu()(
        complex1.size(), complex_result.data(), complex1.data(), real_operand.data(), true);
    for (std::size_t i = 0; i < complex1.size(); ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - (initial[i] + complex1[i] * real_operand[i])), 1e-12);
    }

    const std::vector<std::complex<double>> complex2 = {{0.5, -1.0}, {2.0, 3.0}, {-0.25, 0.75}};
    BlasConnector::vector_mul_vector(complex1.size(),
                                     complex_result.data(),
                                     complex1.data(),
                                     complex2.data(),
                                     base_device::AbacusDevice_t::CpuDevice);
    for (std::size_t i = 0; i < complex1.size(); ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - complex1[i] * complex2[i]), 1e-12);
    }
}

TEST_F(TestModuleHsolverMathKernel, vector_div_vector_op_cpu)
{
    const std::vector<double> real1 = {1.5, -2.0, 4.0};
    const std::vector<double> real2 = {-3.0, 0.5, 2.0};
    std::vector<double> real_result(real1.size());
    ModuleBase::vector_div_vector_op<double, base_device::DEVICE_CPU, double>()(
        real1.size(), real_result.data(), real1.data(), real2.data());
    for (std::size_t i = 0; i < real1.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(real_result[i], real1[i] / real2[i]);
    }

    const std::vector<std::complex<double>> complex1 = {{1.0, 2.0}, {-3.0, 0.5}, {2.0, -4.0}};
    const std::vector<double> real_operand = {2.0, -0.5, 1.5};
    std::vector<std::complex<double>> complex_result(complex1.size());
    vector_div_vector_op_cpu()(complex1.size(), complex_result.data(), complex1.data(), real_operand.data());
    for (std::size_t i = 0; i < complex1.size(); ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - complex1[i] / real_operand[i]), 1e-12);
    }

    const std::vector<std::complex<double>> complex2 = {{0.5, -1.0}, {2.0, 3.0}, {-0.25, 0.75}};
    BlasConnector::vector_div_vector(complex1.size(),
                                     complex_result.data(),
                                     complex1.data(),
                                     complex2.data(),
                                     base_device::AbacusDevice_t::CpuDevice);
    for (std::size_t i = 0; i < complex1.size(); ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - complex1[i] / complex2[i]), 1e-12);
    }
}

TEST_F(TestModuleHsolverMathKernel, vector_add_vector_op_cpu)
{
    const std::vector<double> real1 = {1.5, -2.0, 4.0};
    const std::vector<double> real2 = {-3.0, 0.5, 2.0};
    std::vector<double> real_result(real1.size());
    ModuleBase::vector_add_vector_op<double, base_device::DEVICE_CPU, double>()(
        real1.size(), real_result.data(), real1.data(), 2.0, real2.data(), -0.5);
    for (std::size_t i = 0; i < real1.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(real_result[i], real1[i] * 2.0 + real2[i] * -0.5);
    }

    const std::vector<std::complex<double>> complex1 = {{1.0, 2.0}, {-3.0, 0.5}, {2.0, -4.0}};
    const std::vector<std::complex<double>> complex2 = {{0.5, -1.0}, {2.0, 3.0}, {-0.25, 0.75}};
    std::vector<std::complex<double>> alias_vector1 = complex1;
    vector_add_vector_op_cpu()(alias_vector1.size(),
                               alias_vector1.data(),
                               alias_vector1.data(),
                               1.5,
                               complex2.data(),
                               -0.25);
    for (std::size_t i = 0; i < complex1.size(); ++i)
    {
        EXPECT_LT(std::abs(alias_vector1[i] - (complex1[i] * 1.5 + complex2[i] * -0.25)), 1e-12);
    }

    const std::complex<double> scalar1(1.25, -0.5);
    const std::complex<double> scalar2(-0.75, 2.0);
    std::vector<std::complex<double>> alias_vector2 = complex2;
    ModuleBase::vector_add_vector_op<std::complex<double>,
                                     base_device::DEVICE_CPU,
                                     std::complex<double>>()(
        alias_vector2.size(), alias_vector2.data(), complex1.data(), scalar1, alias_vector2.data(), scalar2);
    for (std::size_t i = 0; i < complex1.size(); ++i)
    {
        EXPECT_LT(std::abs(alias_vector2[i] - (complex1[i] * scalar1 + complex2[i] * scalar2)), 1e-12);
    }

    std::vector<std::complex<double>> connector_result(complex1.size());
    BlasConnector::vector_add_vector(complex1.size(),
                                     connector_result.data(),
                                     complex1.data(),
                                     scalar1,
                                     complex2.data(),
                                     scalar2,
                                     base_device::AbacusDevice_t::CpuDevice);
    for (std::size_t i = 0; i < complex1.size(); ++i)
    {
        EXPECT_LT(std::abs(connector_result[i] - (complex1[i] * scalar1 + complex2[i] * scalar2)), 1e-12);
    }
}

TEST_F(TestModuleHsolverMathKernel, axpy_op_cpu)
{
    axpy_op_cpu()(dim, &alpha_axpy, X_axpy.data(), 1, Y_axpy.data(), 1);
    for (int i = 0; i < input.size(); i++)
    {
        EXPECT_LT(fabs(Y_axpy[i].imag() - output_axpy_op[i].imag()), 1e-8);
        EXPECT_LT(fabs(Y_axpy[i].real() - output_axpy_op[i].real()), 1e-8);
    }
}

TEST_F(TestModuleHsolverMathKernel, scal_op_cpu)
{
    scal_op_cpu()(dim, &alpha_scal, X_scal.data(), 1);
    for (int i = 0; i < input.size(); i++)
    {
        EXPECT_LT(fabs(X_scal[i].imag() - output_scal_op[i].imag()), 1e-8);
        EXPECT_LT(fabs(X_scal[i].real() - output_scal_op[i].real()), 1e-8);
    }
}

TEST_F(TestModuleHsolverMathKernel, gemv_op_cpu)
{
    gemv_op_cpu()('C',
                  2,
                  3,
                  &ModuleBase::ONE,
                  A_gemv.data(),
                  2,
                  X_gemv.data(),
                  1,
                  &ModuleBase::ONE,
                  Y_gemv.data(),
                  1);
    char trans = 'C';
    int inc = 1;
    int row = 2;
    int col = 3;
    zgemv_(&trans,
           &row,
           &col,
           &ModuleBase::ONE,
           A_gemv.data(),
           &row,
           X_gemv.data(),
           &inc,
           &ModuleBase::ONE,
           Y_test_gemv.data(),
           &inc);
    for (int i = 0; i < Y_gemv.size(); i++)
    {
        EXPECT_LT(fabs(Y_gemv[i].imag() - Y_test_gemv[i].imag()), 1e-12);
        EXPECT_LT(fabs(Y_gemv[i].real() - Y_test_gemv[i].real()), 1e-12);
    }
}

#if __UT_USE_CUDA || __UT_USE_ROCM
namespace
{
template<typename T>
void check_real_conjugate_transpose()
{
    // A is 2 x 3 in column-major order. A^T x = (0,2,4),
    // and A A^T = [[35,44],[44,56]], so both GEMM transpose slots are checked.
    const std::vector<T> input{1, 2, 3, 4, 5, 6, 2, -1};
    const T one = 1;
    const T zero = 0;
    T* storage = nullptr;
    base_device::memory::resize_memory_op<T, base_device::DEVICE_GPU>()(storage, 12);
    base_device::memory::synchronize_memory_op<T, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        storage, input.data(), 8);
    T* x = storage + 6;
    T* result = storage + 8;
    std::vector<T> actual(4);
    ModuleBase::createGpuBlasHandle();
    ModuleBase::gemv_op<T, base_device::DEVICE_GPU>()(
        'C', 2, 3, &one, storage, 2, x, 1, &zero, result, 1);
    base_device::memory::synchronize_memory_op<T, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
        actual.data(), result, 3);
    const std::vector<T> expected_vector{0, 2, 4};
    for (int i = 0; i < 3; ++i) { EXPECT_EQ(actual[i], expected_vector[i]); }
    ModuleBase::gemm_op<T, base_device::DEVICE_GPU>()(
        'C', 'N', 3, 1, 2, &one, storage, 2, x, 2, &zero, result, 3);
    base_device::memory::synchronize_memory_op<T, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
        actual.data(), result, 3);
    for (int i = 0; i < 3; ++i) { EXPECT_EQ(actual[i], expected_vector[i]); }
    ModuleBase::gemm_op<T, base_device::DEVICE_GPU>()(
        'N', 'C', 2, 2, 3, &one, storage, 2, storage, 2, &zero, result, 2);
    base_device::memory::synchronize_memory_op<T, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
        actual.data(), result, 4);
    const std::vector<T> expected_matrix{35, 44, 44, 56};
    EXPECT_EQ(actual, expected_matrix);
    ModuleBase::destoryBLAShandle();
    base_device::memory::delete_memory_op<T, base_device::DEVICE_GPU>()(storage);
}
} // namespace
TEST_F(TestModuleHsolverMathKernel, RealConjugateTransposeFloat)
{
    check_real_conjugate_transpose<float>();
}
TEST_F(TestModuleHsolverMathKernel, RealConjugateTransposeDouble)
{
    check_real_conjugate_transpose<double>();
}
#endif

#if __UT_USE_CUDA || __UT_USE_ROCM
TEST_F(TestModuleHsolverMathKernel, zdot_real_op_gpu)
{
    std::complex<double>*psi_L_dev = NULL, *psi_R_dev = NULL;
    resize_memory_op()(psi_L_dev, psi_L.size());
    resize_memory_op()(psi_R_dev, psi_R.size());
    synchronize_memory_op()(psi_L_dev, psi_L.data(), psi_L.size());
    synchronize_memory_op()(psi_R_dev, psi_R.data(), psi_R.size());
    ModuleBase::createGpuBlasHandle();
    double result = zdot_real_gpu_op()(dim, psi_L_dev, psi_R_dev, false);
    ModuleBase::destoryBLAShandle();
    EXPECT_LT(fabs(result - expected_result), 1e-12);
    delete_memory_op()(psi_L_dev);
    delete_memory_op()(psi_R_dev);
}

TEST_F(TestModuleHsolverMathKernel, vector_mul_real_op_gpu)
{
    // in CPU
    std::vector<std::complex<double>> output(input.size());
    // in GPU
    std::complex<double>* input_dev = NULL;
    std::complex<double>* output_dev = NULL;
    resize_memory_op()(input_dev, input.size());
    resize_memory_op()(output_dev, input.size());
    // syn the input data in CPU to GPU
    synchronize_memory_op()(input_dev, input.data(), input.size());
    // run
    vector_mul_real_op_gpu()(dim, output_dev, input_dev, 1.0 / constant);
    // syn the output data in GPU to CPU
    synchronize_memory_op_gpu()(output.data(), output_dev, output.size());

    for (int i = 0; i < input.size(); i++)
    {
        EXPECT_LT(fabs(output[i].imag() - output_vector_mul_real_op[i].imag()), 1e-8);
        EXPECT_LT(fabs(output[i].real() - output_vector_mul_real_op[i].real()), 1e-8);
    }
    delete_memory_op()(input_dev);
    delete_memory_op()(output_dev);
}

TEST_F(TestModuleHsolverMathKernel, vector_mul_vector_op_gpu)
{
    const int size = 1025;
    std::vector<double> real1(size);
    std::vector<double> real2(size);
    std::vector<double> real_result(size);
    std::vector<std::complex<double>> complex1(size);
    std::vector<std::complex<double>> complex2(size);
    std::vector<std::complex<double>> complex_result(size);
    for (int i = 0; i < size; ++i)
    {
        real1[i] = 0.25 * i - 3.0;
        real2[i] = 1.0 + 0.01 * i;
        complex1[i] = {real1[i], 0.5 - 0.02 * i};
        complex2[i] = {0.75 + 0.01 * i, -0.25 + 0.005 * i};
    }

    double* real1_dev = nullptr;
    double* real2_dev = nullptr;
    double* real_result_dev = nullptr;
    std::complex<double>* complex1_dev = nullptr;
    std::complex<double>* complex2_dev = nullptr;
    std::complex<double>* complex_result_dev = nullptr;
    resize_memory_op_double()(real1_dev, size);
    resize_memory_op_double()(real2_dev, size);
    resize_memory_op_double()(real_result_dev, size);
    resize_memory_op()(complex1_dev, size);
    resize_memory_op()(complex2_dev, size);
    resize_memory_op()(complex_result_dev, size);
    synchronize_memory_op_double()(real1_dev, real1.data(), size);
    synchronize_memory_op_double()(real2_dev, real2.data(), size);
    synchronize_memory_op()(complex1_dev, complex1.data(), size);
    synchronize_memory_op()(complex2_dev, complex2.data(), size);

    ModuleBase::vector_mul_vector_op<double, base_device::DEVICE_GPU, double>()(
        0, nullptr, nullptr, nullptr, false);
    ModuleBase::vector_mul_vector_op<double, base_device::DEVICE_GPU, double>()(
        size, real_result_dev, real1_dev, real2_dev, false);
    synchronize_memory_op_double_gpu()(real_result.data(), real_result_dev, size);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_LT(std::abs(real_result[i] - real1[i] * real2[i]), 1e-12);
    }

    vector_mul_vector_op_gpu()(size, complex_result_dev, complex1_dev, real2_dev, false);
    synchronize_memory_op_gpu()(complex_result.data(), complex_result_dev, size);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - complex1[i] * real2[i]), 1e-12);
    }

    synchronize_memory_op()(complex_result_dev, complex2.data(), size);
    vector_mul_vector_op_gpu()(size, complex_result_dev, complex1_dev, real2_dev, true);
    synchronize_memory_op_gpu()(complex_result.data(), complex_result_dev, size);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - (complex2[i] + complex1[i] * real2[i])), 1e-12);
    }

    BlasConnector::vector_mul_vector(size,
                                     complex_result_dev,
                                     complex1_dev,
                                     complex2_dev,
                                     base_device::AbacusDevice_t::GpuDevice);
    synchronize_memory_op_gpu()(complex_result.data(), complex_result_dev, size);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - complex1[i] * complex2[i]), 1e-12);
    }

    delete_memory_op_double()(real1_dev);
    delete_memory_op_double()(real2_dev);
    delete_memory_op_double()(real_result_dev);
    delete_memory_op()(complex1_dev);
    delete_memory_op()(complex2_dev);
    delete_memory_op()(complex_result_dev);
}

TEST_F(TestModuleHsolverMathKernel, vector_div_vector_op_gpu)
{
    const int size = 1025;
    std::vector<double> real1(size);
    std::vector<double> real2(size);
    std::vector<double> real_result(size);
    std::vector<std::complex<double>> complex1(size);
    std::vector<std::complex<double>> complex2(size);
    std::vector<std::complex<double>> complex_result(size);
    for (int i = 0; i < size; ++i)
    {
        real1[i] = 0.25 * i - 3.0;
        real2[i] = 1.0 + 0.01 * i;
        complex1[i] = {real1[i], 0.5 - 0.02 * i};
        complex2[i] = {0.75 + 0.01 * i, -0.25 + 0.005 * i};
    }

    double* real1_dev = nullptr;
    double* real2_dev = nullptr;
    double* real_result_dev = nullptr;
    std::complex<double>* complex1_dev = nullptr;
    std::complex<double>* complex2_dev = nullptr;
    std::complex<double>* complex_result_dev = nullptr;
    resize_memory_op_double()(real1_dev, size);
    resize_memory_op_double()(real2_dev, size);
    resize_memory_op_double()(real_result_dev, size);
    resize_memory_op()(complex1_dev, size);
    resize_memory_op()(complex2_dev, size);
    resize_memory_op()(complex_result_dev, size);
    synchronize_memory_op_double()(real1_dev, real1.data(), size);
    synchronize_memory_op_double()(real2_dev, real2.data(), size);
    synchronize_memory_op()(complex1_dev, complex1.data(), size);
    synchronize_memory_op()(complex2_dev, complex2.data(), size);

    ModuleBase::vector_div_vector_op<double, base_device::DEVICE_GPU, double>()(0, nullptr, nullptr, nullptr);
    ModuleBase::vector_div_vector_op<double, base_device::DEVICE_GPU, double>()(
        size, real_result_dev, real1_dev, real2_dev);
    synchronize_memory_op_double_gpu()(real_result.data(), real_result_dev, size);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_LT(std::abs(real_result[i] - real1[i] / real2[i]), 1e-12);
    }

    vector_div_vector_op_gpu()(size, complex_result_dev, complex1_dev, real2_dev);
    synchronize_memory_op_gpu()(complex_result.data(), complex_result_dev, size);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - complex1[i] / real2[i]), 1e-12);
    }

    BlasConnector::vector_div_vector(size,
                                     complex_result_dev,
                                     complex1_dev,
                                     complex2_dev,
                                     base_device::AbacusDevice_t::GpuDevice);
    synchronize_memory_op_gpu()(complex_result.data(), complex_result_dev, size);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - complex1[i] / complex2[i]), 1e-12);
    }

    delete_memory_op_double()(real1_dev);
    delete_memory_op_double()(real2_dev);
    delete_memory_op_double()(real_result_dev);
    delete_memory_op()(complex1_dev);
    delete_memory_op()(complex2_dev);
    delete_memory_op()(complex_result_dev);
}

TEST_F(TestModuleHsolverMathKernel, vector_add_vector_op_gpu)
{
    const int size = 1025;
    std::vector<double> real1(size);
    std::vector<double> real2(size);
    std::vector<double> real_result(size);
    std::vector<std::complex<double>> complex1(size);
    std::vector<std::complex<double>> complex2(size);
    std::vector<std::complex<double>> complex_result(size);
    for (int i = 0; i < size; ++i)
    {
        real1[i] = 0.25 * i - 3.0;
        real2[i] = 1.0 + 0.01 * i;
        complex1[i] = {real1[i], 0.5 - 0.02 * i};
        complex2[i] = {0.75 + 0.01 * i, -0.25 + 0.005 * i};
    }

    double* real1_dev = nullptr;
    double* real2_dev = nullptr;
    double* real_result_dev = nullptr;
    std::complex<double>* complex1_dev = nullptr;
    std::complex<double>* complex2_dev = nullptr;
    resize_memory_op_double()(real1_dev, size);
    resize_memory_op_double()(real2_dev, size);
    resize_memory_op_double()(real_result_dev, size);
    resize_memory_op()(complex1_dev, size);
    resize_memory_op()(complex2_dev, size);
    synchronize_memory_op_double()(real1_dev, real1.data(), size);
    synchronize_memory_op_double()(real2_dev, real2.data(), size);
    synchronize_memory_op()(complex1_dev, complex1.data(), size);
    synchronize_memory_op()(complex2_dev, complex2.data(), size);

    ModuleBase::vector_add_vector_op<double, base_device::DEVICE_GPU, double>()(
        0, nullptr, nullptr, 1.0, nullptr, 1.0);
    ModuleBase::vector_add_vector_op<double, base_device::DEVICE_GPU, double>()(
        size, real_result_dev, real1_dev, 2.0, real2_dev, -0.5);
    synchronize_memory_op_double_gpu()(real_result.data(), real_result_dev, size);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_LT(std::abs(real_result[i] - (real1[i] * 2.0 + real2[i] * -0.5)), 1e-12);
    }

    vector_add_vector_op_gpu()(size, complex1_dev, complex1_dev, 1.5, complex2_dev, -0.25);
    synchronize_memory_op_gpu()(complex_result.data(), complex1_dev, size);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - (complex1[i] * 1.5 + complex2[i] * -0.25)), 1e-12);
    }

    synchronize_memory_op()(complex1_dev, complex1.data(), size);
    synchronize_memory_op()(complex2_dev, complex2.data(), size);
    const std::complex<double> scalar1(1.25, -0.5);
    const std::complex<double> scalar2(-0.75, 2.0);
    BlasConnector::vector_add_vector(size,
                                     complex2_dev,
                                     complex1_dev,
                                     scalar1,
                                     complex2_dev,
                                     scalar2,
                                     base_device::AbacusDevice_t::GpuDevice);
    synchronize_memory_op_gpu()(complex_result.data(), complex2_dev, size);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_LT(std::abs(complex_result[i] - (complex1[i] * scalar1 + complex2[i] * scalar2)), 1e-12);
    }

    delete_memory_op_double()(real1_dev);
    delete_memory_op_double()(real2_dev);
    delete_memory_op_double()(real_result_dev);
    delete_memory_op()(complex1_dev);
    delete_memory_op()(complex2_dev);
}

TEST_F(TestModuleHsolverMathKernel, axpy_op_gpu)
{
    // in GPU
    std::complex<double>* X_axpy_dev = NULL;
    std::complex<double>* Y_axpy_dev = NULL;

    // resize memory for values in GPU
    resize_memory_op()(X_axpy_dev, X_axpy.size());
    resize_memory_op()(Y_axpy_dev, Y_axpy.size());

    // syn the input data in CPU to GPU
    synchronize_memory_op()(X_axpy_dev, X_axpy.data(), X_axpy.size());
    synchronize_memory_op()(Y_axpy_dev, Y_axpy.data(), Y_axpy.size());

    // run
    ModuleBase::createGpuBlasHandle();
    axpy_op_gpu()(dim, &alpha_axpy, X_axpy_dev, 1, Y_axpy_dev, 1);
    ModuleBase::destoryBLAShandle();

    // syn the output data in GPU to CPU
    synchronize_memory_op_gpu()(Y_axpy.data(), Y_axpy_dev, Y_axpy.size());

    for (int i = 0; i < input.size(); i++)
    {
        EXPECT_LT(fabs(Y_axpy[i].imag() - output_axpy_op[i].imag()), 1e-8);
        EXPECT_LT(fabs(Y_axpy[i].real() - output_axpy_op[i].real()), 1e-8);
    }

    delete_memory_op()(X_axpy_dev);
    delete_memory_op()(Y_axpy_dev);
}

TEST_F(TestModuleHsolverMathKernel, scal_op_gpu)
{
    // in GPU
    std::complex<double>* X_scal_dev = NULL;

    // resize memory for values in GPU
    resize_memory_op()(X_scal_dev, X_scal.size());

    // syn the input data in CPU to GPU
    synchronize_memory_op()(X_scal_dev, X_scal.data(), X_scal.size());

    // run
    ModuleBase::createGpuBlasHandle();
    scal_op_gpu()(dim, &alpha_scal, X_scal_dev, 1);
    ModuleBase::destoryBLAShandle();

    // syn the output data in GPU to CPU
    synchronize_memory_op_gpu()(X_scal.data(), X_scal_dev, X_scal.size());

    for (int i = 0; i < input.size(); i++)
    {
        EXPECT_LT(fabs(X_scal[i].imag() - output_scal_op[i].imag()), 1e-8);
        EXPECT_LT(fabs(X_scal[i].real() - output_scal_op[i].real()), 1e-8);
    }
    delete_memory_op()(X_scal_dev);
}

TEST_F(TestModuleHsolverMathKernel, gemv_op_gpu)
{
    // in GPU
    std::complex<double>* A_gemv_dev = NULL;
    std::complex<double>* X_gemv_dev = NULL;
    std::complex<double>* Y_gemv_dev = NULL;

    // resize memory for values in GPU
    resize_memory_op()(A_gemv_dev, A_gemv.size());
    resize_memory_op()(X_gemv_dev, X_gemv.size());
    resize_memory_op()(Y_gemv_dev, Y_gemv.size());

    // syn the input data in CPU to GPU
    synchronize_memory_op()(A_gemv_dev, A_gemv.data(), A_gemv.size());
    synchronize_memory_op()(X_gemv_dev, X_gemv.data(), X_gemv.size());
    synchronize_memory_op()(Y_gemv_dev, Y_gemv.data(), Y_gemv.size());

    // run
    ModuleBase::createGpuBlasHandle();
    gemv_op_gpu()('C', 2, 3, &ModuleBase::ONE, A_gemv_dev, 2, X_gemv_dev, 1, &ModuleBase::ONE, Y_gemv_dev, 1);
    ModuleBase::destoryBLAShandle();
    // syn the output data in GPU to CPU
    synchronize_memory_op_gpu()(Y_gemv.data(), Y_gemv_dev, Y_gemv.size());

    // cal right answer: Y_test_gemv
    char trans = 'C';
    int inc = 1;
    int row = 2;
    int col = 3;
    zgemv_(&trans,
           &row,
           &col,
           &ModuleBase::ONE,
           A_gemv.data(),
           &row,
           X_gemv.data(),
           &inc,
           &ModuleBase::ONE,
           Y_test_gemv.data(),
           &inc);

    for (int i = 0; i < Y_gemv.size(); i++)
    {
        EXPECT_LT(fabs(Y_gemv[i].imag() - Y_test_gemv[i].imag()), 1e-12);
        EXPECT_LT(fabs(Y_gemv[i].real() - Y_test_gemv[i].real()), 1e-12);
    }

    delete_memory_op()(A_gemv_dev);
    delete_memory_op()(X_gemv_dev);
    delete_memory_op()(Y_gemv_dev);
}

TEST_F(TestModuleHsolverMathKernel, matrixCopy_op_gpu)
{
    // const std::vector<std::complex<double> > expect_result = {
    //   {-0.11893203,-0.13492526}, {-0.40314756, 0.07734553}, {0.06892412, 0.14837423}, {0.0,  0.0},
    //   {0.61158728, -0.45754102}, {-0.54274745,-0.09682102}, {0.30232967, 0.49411249}, {0.0,  0.0}
    // };

    const std::vector<std::complex<double>> A = {{-0.11893203, -0.13492526},
                                                 {-0.40314756, 0.07734553},
                                                 {0.06892412, 0.14837423},
                                                 {0.61158728, -0.45754102},
                                                 {-0.54274745, -0.09682102},
                                                 {0.30232967, 0.49411249}};

    const std::vector<std::complex<double>> B(8);

    int n = 2;
    int LDA = 3;
    int LDB = 4;

    std::complex<double>* device_A = nullptr;
    base_device::memory::resize_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(device_A, A.size());
    base_device::memory::
        synchronize_memory_op<std::complex<double>, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(device_A,
                                                                                                        A.data(),
                                                                                                        A.size());

    std::complex<double>* device_B = nullptr;
    base_device::memory::resize_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(device_B, B.size());
    base_device::memory::
        synchronize_memory_op<std::complex<double>, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(device_B,
                                                                                                        B.data(),
                                                                                                        B.size());

    // run
    ModuleBase::matrixCopy<std::complex<double>, base_device::DEVICE_GPU>()(n, LDA, device_A, LDA, device_B, LDB);

    std::vector<std::complex<double>> B_gpu2cpu(8);
    base_device::memory::synchronize_memory_op<std::complex<double>,
                                               base_device::DEVICE_CPU,
                                               base_device::DEVICE_GPU>()(B_gpu2cpu.data(), device_B, B_gpu2cpu.size());

    std::vector<std::complex<double>> B_cpu(8);
    ModuleBase::matrixCopy<std::complex<double>, base_device::DEVICE_CPU>()(n, LDA, A.data(), LDA, B_cpu.data(), LDB);

    // for (int i = 0; i < 4; i++)
    // {
    //   for (int j = 0; j < 2; j++)
    //   {
    //     std::cout << B_gpu2cpu[i * 2 + j];
    //   }
    //   std::cout << std::endl;
    // }
    // std::cout << std::endl;

    // for (int i = 0; i < 4; i++)
    // {
    //   for (int j = 0; j < 2; j++)
    //   {
    //     std::cout << B_cpu[i * 2 + j];
    //   }
    //   std::cout << std::endl;
    // }

    for (int i = 0; i < B_cpu.size(); i++)
    {
        EXPECT_LT(fabs(B_gpu2cpu[i].imag() - B_cpu[i].imag()), 1e-12);
        EXPECT_LT(fabs(B_gpu2cpu[i].real() - B_cpu[i].real()), 1e-12);
    }

    delete_memory_op()(device_A);
    delete_memory_op()(device_B);
}


#if __UT_USE_CUDA
TEST_F(TestModuleHsolverMathKernel, gemm_op_cgemm_blocked_gpu)
{
    using Cf = std::complex<float>;
    using Zd = std::complex<double>;

    struct Case
    {
        int m;
        int n;
        int k;
        int lda;
        int ldb;
        int ldc;
        Cf alpha;
        Cf beta;
    };

    const std::vector<Case> cases = {
        // k > 2048, one full block plus a short tail; padded leading dimensions.
        {3, 2, 2050, 2057, 2053, 8, Cf(1.3f, -0.2f), Cf(0.5f, 0.25f)},
        // Two full 2048 blocks plus a 5-column tail.
        {4, 3, 4101, 4106, 4103, 7, Cf(-0.7f, 0.4f), Cf(-0.3f, 0.7f)},
    };

    ModuleBase::createGpuBlasHandle();
    for (const Case& c : cases)
    {
        std::vector<Cf> A(static_cast<size_t>(c.lda) * c.m, Cf(0.0f, 0.0f));
        std::vector<Cf> B(static_cast<size_t>(c.ldb) * c.n, Cf(0.0f, 0.0f));
        std::vector<Cf> C(static_cast<size_t>(c.ldc) * c.n, Cf(0.0f, 0.0f));
        std::vector<Cf> C0(static_cast<size_t>(c.ldc) * c.n, Cf(0.0f, 0.0f));

        for (int i = 0; i < c.m; ++i)
        {
            for (int l = 0; l < c.k; ++l)
            {
                A[l + static_cast<size_t>(i) * c.lda]
                    = Cf(0.001f * (l % 37) - 0.02f, 0.0005f * (l % 23) - 0.01f);
            }
        }
        for (int j = 0; j < c.n; ++j)
        {
            for (int l = 0; l < c.k; ++l)
            {
                B[l + static_cast<size_t>(j) * c.ldb]
                    = Cf(0.002f * (l % 29) - 0.03f, 0.0007f * (l % 19) + 0.01f);
            }
        }
        for (int j = 0; j < c.n; ++j)
        {
            for (int i = 0; i < c.m; ++i)
            {
                C0[i + static_cast<size_t>(j) * c.ldc] = Cf(0.1f * i - 0.2f, 0.05f * j + 0.1f);
                C[i + static_cast<size_t>(j) * c.ldc] = C0[i + static_cast<size_t>(j) * c.ldc];
            }
        }

        std::vector<Zd> ref(static_cast<size_t>(c.ldc) * c.n, Zd(0.0, 0.0));
        for (int j = 0; j < c.n; ++j)
        {
            for (int i = 0; i < c.m; ++i)
            {
                Zd sum(0.0, 0.0);
                for (int l = 0; l < c.k; ++l)
                {
                    sum += std::conj(Zd(A[l + static_cast<size_t>(i) * c.lda]))
                           * Zd(B[l + static_cast<size_t>(j) * c.ldb]);
                }
                ref[i + static_cast<size_t>(j) * c.ldc]
                    = Zd(c.alpha) * sum + Zd(c.beta) * Zd(C0[i + static_cast<size_t>(j) * c.ldc]);
            }
        }

        Cf* dA = nullptr;
        Cf* dB = nullptr;
        Cf* dC = nullptr;
        base_device::memory::resize_memory_op<Cf, base_device::DEVICE_GPU>()(dA, A.size());
        base_device::memory::resize_memory_op<Cf, base_device::DEVICE_GPU>()(dB, B.size());
        base_device::memory::resize_memory_op<Cf, base_device::DEVICE_GPU>()(dC, C.size());
        base_device::memory::synchronize_memory_op<Cf, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            dA, A.data(), A.size());
        base_device::memory::synchronize_memory_op<Cf, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            dB, B.data(), B.size());
        base_device::memory::synchronize_memory_op<Cf, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            dC, C.data(), C.size());

        ModuleBase::gemm_op<Cf, base_device::DEVICE_GPU>()(
            'C', 'N', c.m, c.n, c.k, &c.alpha, dA, c.lda, dB, c.ldb, &c.beta, dC, c.ldc);

        base_device::memory::synchronize_memory_op<Cf, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
            C.data(), dC, C.size());

        for (int j = 0; j < c.n; ++j)
        {
            for (int i = 0; i < c.m; ++i)
            {
                const Zd diff = Zd(C[i + static_cast<size_t>(j) * c.ldc])
                                - ref[i + static_cast<size_t>(j) * c.ldc];
                SCOPED_TRACE(::testing::Message() << "m=" << c.m << " n=" << c.n << " k=" << c.k
                                                  << " i=" << i << " j=" << j);
                EXPECT_LT(std::abs(diff), 1e-3);
            }
        }

        base_device::memory::delete_memory_op<Cf, base_device::DEVICE_GPU>()(dA);
        base_device::memory::delete_memory_op<Cf, base_device::DEVICE_GPU>()(dB);
        base_device::memory::delete_memory_op<Cf, base_device::DEVICE_GPU>()(dC);
    }
    ModuleBase::destoryBLAShandle();
}

TEST_F(TestModuleHsolverMathKernel, gemm_op_host_scalar_alignment_gpu)
{
    using T = std::complex<double>;
    struct alignas(16) HostScalar
    {
        double padding;
        T value;
    };

    // std::complex<double> is only 8-byte aligned inside this 16-byte struct,
    // while cuDoubleComplex requires 16-byte alignment. A single-column
    // product exercises the cuBLAS scalar-read path used by the production
    // DeltaSpin solver.
    HostScalar alpha{0.0, T(1.0, 0.0)};
    HostScalar beta{0.0, T(0.0, 0.0)};

    const int m = 257;
    const int n = 1;
    const int k = 64;
    const int lda = 264;
    const int ldb = 72;
    const int ldc = 264;

    std::vector<T> A(static_cast<size_t>(lda) * m, T(0.0, 0.0));
    std::vector<T> B(static_cast<size_t>(ldb) * n, T(0.0, 0.0));
    std::vector<T> C0(static_cast<size_t>(ldc) * n, T(0.0, 0.0));
    std::vector<T> C(static_cast<size_t>(ldc) * n, T(0.0, 0.0));
    A[0] = T(2.0, 1.0);
    A[1] = T(-0.5, 0.75);
    B[0] = T(3.0, -1.0);
    for (int row = 0; row < m; ++row)
    {
        C0[row] = T(0.1 * row - 0.2, 0.05);
    }

    T* dA = nullptr;
    T* dB = nullptr;
    T* dC = nullptr;
    base_device::memory::resize_memory_op<T, base_device::DEVICE_GPU>()(dA, A.size());
    base_device::memory::resize_memory_op<T, base_device::DEVICE_GPU>()(dB, B.size());
    base_device::memory::resize_memory_op<T, base_device::DEVICE_GPU>()(dC, C.size());
    base_device::memory::synchronize_memory_op<T, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        dA, A.data(), A.size());
    base_device::memory::synchronize_memory_op<T, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        dB, B.data(), B.size());

    ModuleBase::createGpuBlasHandle();
    for (int repetition = 0; repetition < 2; ++repetition)
    {
        if (repetition == 1)
        {
            alpha.value = T(2.0, -0.5);
            beta.value = T(0.25, 0.75);
        }
        base_device::memory::synchronize_memory_op<T, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            dC, C0.data(), C0.size());
        ModuleBase::gemm_op<T, base_device::DEVICE_GPU>()(
            'N', 'N', m, n, k, &alpha.value, dA, lda, dB, ldb, &beta.value, dC, ldc);
        base_device::memory::synchronize_memory_op<T, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
            C.data(), dC, C.size());
        for (int row = 0; row < m; ++row)
        {
            const T product = (row == 0 ? A[0] : (row == 1 ? A[1] : T(0.0, 0.0))) * B[0];
            const T expected = alpha.value * product + beta.value * C0[row];
            SCOPED_TRACE(::testing::Message() << "repetition=" << repetition << " row=" << row);
            EXPECT_LT(std::abs(C[row] - expected), 1e-12);
        }
    }
    ModuleBase::destoryBLAShandle();

    base_device::memory::delete_memory_op<T, base_device::DEVICE_GPU>()(dA);
    base_device::memory::delete_memory_op<T, base_device::DEVICE_GPU>()(dB);
    base_device::memory::delete_memory_op<T, base_device::DEVICE_GPU>()(dC);
}

TEST_F(TestModuleHsolverMathKernel, gemm_op_zgemm3m_dispatch_gpu)
{
    using T = std::complex<double>;
    struct Zgemm3mCase
    {
        char transa;
        char transb;
        int m;
        int n;
        int k;
        int lda;
        int ldb;
        int ldc;
        T alpha;
        T beta;
    };

    // Exercises both the wide (m >= 4096, n >= 128, k >= 64) and tall 'C'/'N'
    // (m >= 128, n >= 64, k >= 4096) ZGEMM3M dispatch branches in math_kernel_op.cu.
    const std::vector<Zgemm3mCase> cases = {
        {'N', 'N', 4096, 128, 64, 4104, 72, 4104, T(0.85, -0.35), T(-0.4, 0.25)},
        {'C', 'N', 128, 64, 4096, 4104, 4112, 136, T(1.15, 0.2), T(0.3, -0.5)},
    };

    ModuleBase::createGpuBlasHandle();
    for (const Zgemm3mCase& c : cases)
    {
        const int a_rows = (c.transa == 'N') ? c.m : c.k;
        const int a_cols = (c.transa == 'N') ? c.k : c.m;
        const size_t a_size = static_cast<size_t>(c.lda) * a_cols;
        const size_t b_size = static_cast<size_t>(c.ldb) * c.n;
        const size_t c_size = static_cast<size_t>(c.ldc) * c.n;

        std::vector<T> A(a_size, T(0.0, 0.0));
        std::vector<T> B(b_size, T(0.0, 0.0));
        std::vector<T> C_gpu(c_size, T(0.0, 0.0));
        std::vector<T> C_ref(c_size, T(0.0, 0.0));

        for (int col = 0; col < a_cols; ++col)
        {
            for (int row = 0; row < a_rows; ++row)
            {
                const double re = 0.01 * ((row + 3 * col) % 29) - 0.14;
                const double im = 0.007 * ((2 * row + col) % 23) - 0.08;
                A[row + static_cast<size_t>(col) * c.lda] = T(re, im);
            }
        }
        for (int col = 0; col < c.n; ++col)
        {
            for (int row = 0; row < c.k; ++row)
            {
                const double re = 0.008 * ((row + 5 * col) % 31) - 0.12;
                const double im = 0.009 * ((3 * row + col) % 19) - 0.09;
                B[row + static_cast<size_t>(col) * c.ldb] = T(re, im);
            }
        }
        for (int col = 0; col < c.n; ++col)
        {
            for (int row = 0; row < c.m; ++row)
            {
                const double re = 0.02 * ((row + col) % 17) - 0.15;
                const double im = 0.015 * ((row + 2 * col) % 13) - 0.1;
                const T init_val(re, im);
                C_gpu[row + static_cast<size_t>(col) * c.ldc] = init_val;
                C_ref[row + static_cast<size_t>(col) * c.ldc] = init_val;
            }
        }

        ModuleBase::gemm_op<T, base_device::DEVICE_CPU>()(
            c.transa, c.transb, c.m, c.n, c.k, &c.alpha, A.data(), c.lda, B.data(), c.ldb, &c.beta, C_ref.data(), c.ldc);

        T* dA = nullptr;
        T* dB = nullptr;
        T* dC = nullptr;
        base_device::memory::resize_memory_op<T, base_device::DEVICE_GPU>()(dA, a_size);
        base_device::memory::resize_memory_op<T, base_device::DEVICE_GPU>()(dB, b_size);
        base_device::memory::resize_memory_op<T, base_device::DEVICE_GPU>()(dC, c_size);
        base_device::memory::synchronize_memory_op<T, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            dA, A.data(), a_size);
        base_device::memory::synchronize_memory_op<T, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            dB, B.data(), b_size);
        base_device::memory::synchronize_memory_op<T, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            dC, C_gpu.data(), c_size);

        ModuleBase::gemm_op<T, base_device::DEVICE_GPU>()(
            c.transa, c.transb, c.m, c.n, c.k, &c.alpha, dA, c.lda, dB, c.ldb, &c.beta, dC, c.ldc);

        base_device::memory::synchronize_memory_op<T, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
            C_gpu.data(), dC, c_size);

        double max_abs_diff = 0.0;
        for (int col = 0; col < c.n; ++col)
        {
            for (int row = 0; row < c.m; ++row)
            {
                const size_t idx = row + static_cast<size_t>(col) * c.ldc;
                const double abs_diff = std::abs(C_gpu[idx] - C_ref[idx]);
                if (abs_diff > max_abs_diff)
                {
                    max_abs_diff = abs_diff;
                }
            }
        }
        EXPECT_LT(max_abs_diff, 1e-10)
            << "transa=" << c.transa << " m=" << c.m << " n=" << c.n << " k=" << c.k;

        base_device::memory::delete_memory_op<T, base_device::DEVICE_GPU>()(dA);
        base_device::memory::delete_memory_op<T, base_device::DEVICE_GPU>()(dB);
        base_device::memory::delete_memory_op<T, base_device::DEVICE_GPU>()(dC);
    }
    ModuleBase::destoryBLAShandle();
}
#endif // __UT_USE_CUDA

#endif // __UT_USE_CUDA || __UT_USE_ROCM

/*
#if __UT_USE_ROCM
TEST_F(TestGelu, gelu_gpu_rocm)
{
  std::vector<double> gelu(nloc, 0.0);

  double * gelu_dev = NULL, * xx_dev = NULL;
  deepmd::malloc_device_memory_sync(gelu_dev, gelu);
  deepmd::malloc_device_memory_sync(xx_dev, xx);
  deepmd::gelu_gpu_rocm<double> (gelu_dev, xx_dev, nloc);
  deepmd::memcpy_device_to_host(gelu_dev, gelu);
  deepmd::delete_device_memory(gelu_dev);
  deepmd::delete_device_memory(xx_dev);

  EXPECT_EQ(gelu.size(), nloc);
  EXPECT_EQ(gelu.size(), expected_gelu.size());
  for (int jj = 0; jj < gelu.size(); ++jj){
    EXPECT_LT(fabs(gelu[jj] - expected_gelu[jj]) , 1e-5);
  }
}
#endif // TENSORFLOW_USE_ROCM
*/
