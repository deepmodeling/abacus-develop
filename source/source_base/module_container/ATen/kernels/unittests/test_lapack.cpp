#include <ATen/core/tensor.h>
#include <ATen/kernels/lapack.h>
#include <base/utils/gtest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <tuple>
#include <type_traits>
#include <vector>

namespace container
{
namespace kernels
{
namespace
{
template <typename T>
T scalar(const std::complex<double>& value)
{
    return static_cast<T>(value.real());
}

template <>
std::complex<float> scalar(const std::complex<double>& value)
{
    return static_cast<std::complex<float>>(value);
}

template <>
std::complex<double> scalar(const std::complex<double>& value)
{
    return value;
}

template <typename T>
class HegvdOutputTest : public testing::Test
{
  protected:
    void SetUp() override
    {
        base::utils::init_cusolver_handle();
    }

    void TearDown() override
    {
        base::utils::delete_cusolver_handle();
    }
};

TYPED_TEST_SUITE(HegvdOutputTest, base::utils::Types);

TYPED_TEST(HegvdOutputTest, ReturnedVectorsSatisfyGeneralizedProblem)
{
    using T = typename std::tuple_element<0, TypeParam>::type;
    using Device = typename std::tuple_element<1, TypeParam>::type;
    using Real = typename GetTypeReal<T>::type;
    using Complex = std::complex<double>;
    const int n = 3;
    const int matrix_size = n * n;
    const double tolerance = std::is_same<Real, float>::value ? 2e-5 : 2e-12;
    const Complex a_values[] = {Complex(4), Complex(1, -0.5), Complex(0.3, 0.2),
                                Complex(1, 0.5), Complex(5), Complex(-0.4, -0.3),
                                Complex(0.3, -0.2), Complex(-0.4, 0.3), Complex(7)};
    const Complex u[] = {Complex(0.2, 0.1), Complex(-0.3, 0.2), Complex(0.4, -0.1)};
    const TensorShape eigenvalue_shape({n});

    for (int lda = n; lda <= n + 2; lda += 2)
    {
        const int storage = lda * n;
        const TensorShape matrix_shape({storage});
        for (bool alias : {false, true})
        {
            SCOPED_TRACE(lda);
            SCOPED_TRACE(alias);
            Tensor host_a(DataTypeToEnum<T>::value, matrix_shape);
            Tensor host_b(DataTypeToEnum<T>::value, matrix_shape);
            T* a_data = host_a.data<T>();
            T* b_data = host_b.data<T>();
            T* a_end = a_data + storage;
            T* b_end = b_data + storage;
            const T padding = T(19);
            std::fill(a_data, a_end, padding);
            std::fill(b_data, b_end, padding);
            std::vector<Complex> original_a(matrix_size);
            std::vector<Complex> original_b(matrix_size);
            double norm_a_squared = 0;
            double norm_b_squared = 0;
            for (int col = 0; col < n; ++col)
            {
                for (int row = 0; row < n; ++row)
                {
                    const int index = col * n + row;
                    const double diagonal = row == col ? 1 : 0;
                    const Complex u_row = u[row];
                    const Complex u_col = u[col];
                    const Complex b_value = u_row * std::conj(u_col) + diagonal;
                    const Complex& a_value = a_values[index];
                    a_data[col * lda + row] = scalar<T>(a_value);
                    b_data[col * lda + row] = scalar<T>(b_value);
                    original_a[index] = static_cast<Complex>(a_data[col * lda + row]);
                    original_b[index] = static_cast<Complex>(b_data[col * lda + row]);
                    const Complex saved_a = original_a[index];
                    const Complex saved_b = original_b[index];
                    norm_a_squared += std::norm(saved_a);
                    norm_b_squared += std::norm(saved_b);
                }
            }
            const std::vector<T> saved_a(a_data, a_end);
            const std::vector<T> saved_b(b_data, b_end);
            Tensor a = host_a.to_device<Device>();
            Tensor b = host_b.to_device<Device>();
            Tensor eigenvalues(DataTypeToEnum<Real>::value, eigenvalue_shape);
            eigenvalues.zero();
            Tensor device_eigenvalues = eigenvalues.to_device<Device>();
            Tensor vectors(DataTypeToEnum<T>::value, matrix_shape);
            vectors.zero();
            Tensor device_vectors = vectors.to_device<Device>();
            T* output = alias ? a.data<T>() : device_vectors.data<T>();
            T* a_work = a.data<T>();
            T* b_work = b.data<T>();
            Real* eigenvalue_work = device_eigenvalues.data<Real>();
            lapack_hegvd<T, Device> solve;
            solve(n, lda, a_work, b_work, eigenvalue_work, output);
            if (!alias)
            {
                const Tensor after_a = a.to_device<DEVICE_CPU>();
                const T* actual_a = after_a.data<T>();
                EXPECT_TRUE(std::equal(saved_a.begin(), saved_a.end(), actual_a)) << "hegvd modified A";
            }
            const Tensor after_b = b.to_device<DEVICE_CPU>();
            const T* actual_b = after_b.data<T>();
            EXPECT_TRUE(std::equal(saved_b.begin(), saved_b.end(), actual_b)) << "hegvd modified B";
            const Tensor returned = alias ? a.to_device<DEVICE_CPU>() : device_vectors.to_device<DEVICE_CPU>();
            const Tensor values = device_eigenvalues.to_device<DEVICE_CPU>();
            const T* v = returned.data<T>();
            const Real* w = values.data<Real>();
            const double norm_a = std::sqrt(norm_a_squared);
            const double norm_b = std::sqrt(norm_b_squared);
            for (int col = 0; col < n; ++col)
            {
                const double eigenvalue = w[col];
                double residual_squared = 0;
                double vector_squared = 0;
                for (int row = 0; row < n; ++row)
                {
                    Complex av = 0;
                    Complex bv = 0;
                    for (int k = 0; k < n; ++k)
                    {
                        const Complex vk = static_cast<Complex>(v[col * lda + k]);
                        av += original_a[k * n + row] * vk;
                        bv += original_b[k * n + row] * vk;
                    }
                    const Complex residual = av - eigenvalue * bv;
                    residual_squared += std::norm(residual);
                    const Complex vr = static_cast<Complex>(v[col * lda + row]);
                    vector_squared += std::norm(vr);
                }
                const double scale = (norm_a + std::abs(eigenvalue) * norm_b) * std::sqrt(vector_squared);
                ASSERT_GT(scale, 0);
                const double relative_residual = std::sqrt(residual_squared) / scale;
                EXPECT_LT(relative_residual, tolerance);
                for (int other = 0; other < n; ++other)
                {
                    Complex overlap = 0;
                    for (int row = 0; row < n; ++row)
                    {
                        Complex bv = 0;
                        for (int k = 0; k < n; ++k)
                        {
                            const Complex vk = static_cast<Complex>(v[other * lda + k]);
                            bv += original_b[k * n + row] * vk;
                        }
                        const Complex vr = static_cast<Complex>(v[col * lda + row]);
                        overlap += std::conj(vr) * bv;
                    }
                    const Complex expected = col == other ? Complex(1) : Complex(0);
                    const Complex difference = overlap - expected;
                    const double orthogonality_error = std::abs(difference);
                    EXPECT_LT(orthogonality_error, tolerance);
                }
            }
        }
    }
}
} // namespace
} // namespace kernels
} // namespace container
