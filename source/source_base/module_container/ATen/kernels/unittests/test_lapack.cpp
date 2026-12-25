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

template <typename T, typename Real>
void check_standard_eigenpairs(const std::vector<std::complex<double>>& original_a,
                               const int n,
                               const int lda,
                               const int neig,
                               const Real* eigenvalues,
                               const T* eigenvectors,
                               const double norm_a,
                               const double tolerance)
{
    using Complex = std::complex<double>;
    for (int col = 0; col < neig; ++col)
    {
        const double eigenvalue = eigenvalues[col];
        if (col > 0)
        {
            EXPECT_LE(eigenvalues[col - 1], eigenvalue);
        }
        double residual_squared = 0;
        double vector_squared = 0;
        for (int row = 0; row < n; ++row)
        {
            Complex av = 0;
            for (int k = 0; k < n; ++k)
            {
                const Complex vk = static_cast<Complex>(eigenvectors[col * lda + k]);
                av += original_a[k * n + row] * vk;
            }
            const Complex vr = static_cast<Complex>(eigenvectors[col * lda + row]);
            const Complex residual = av - eigenvalue * vr;
            residual_squared += std::norm(residual);
            vector_squared += std::norm(vr);
        }
        const double scale = (norm_a + std::abs(eigenvalue)) * std::sqrt(vector_squared);
        ASSERT_GT(scale, 0);
        const double relative_residual = std::sqrt(residual_squared) / scale;
        EXPECT_LT(relative_residual, tolerance);
        for (int other = 0; other < neig; ++other)
        {
            Complex overlap = 0;
            for (int row = 0; row < n; ++row)
            {
                const Complex vc = static_cast<Complex>(eigenvectors[col * lda + row]);
                const Complex vo = static_cast<Complex>(eigenvectors[other * lda + row]);
                overlap += std::conj(vc) * vo;
            }
            const Complex expected = col == other ? Complex(1) : Complex(0);
            const Complex difference = overlap - expected;
            const double orthogonality_error = std::abs(difference);
            EXPECT_LT(orthogonality_error, tolerance);
        }
    }
}

TYPED_TEST(HegvdOutputTest, StandardHeevdAndHeevxMatchProblem)
{
    using T = typename std::tuple_element<0, TypeParam>::type;
    using Device = typename std::tuple_element<1, TypeParam>::type;
    using Real = typename GetTypeReal<T>::type;
    using Complex = std::complex<double>;
    const int n = 4;
    const int neig = 2;
    const int matrix_size = n * n;
    const double tolerance = std::is_same<Real, float>::value ? 2e-5 : 2e-12;
    const Complex a_values[] = {Complex(4), Complex(1, -0.5), Complex(0.3, 0.2), Complex(-0.2, 0.1),
                                Complex(1, 0.5), Complex(5), Complex(-0.4, -0.3), Complex(0.25, -0.15),
                                Complex(0.3, -0.2), Complex(-0.4, 0.3), Complex(7), Complex(0.6, 0.2),
                                Complex(-0.2, -0.1), Complex(0.25, 0.15), Complex(0.6, -0.2), Complex(6)};
    const TensorShape full_eigenvalue_shape({n});

    for (int lda = n; lda <= n + 2; lda += 2)
    {
        const int storage = lda * n;
        const TensorShape matrix_shape({storage});
        SCOPED_TRACE(lda);
        Tensor host_a(DataTypeToEnum<T>::value, matrix_shape);
        T* a_data = host_a.data<T>();
        T* a_end = a_data + storage;
        const T padding = T(23);
        std::fill(a_data, a_end, padding);
        std::vector<Complex> original_a(matrix_size);
        double norm_a_squared = 0;
        for (int col = 0; col < n; ++col)
        {
            for (int row = 0; row < n; ++row)
            {
                const int index = col * n + row;
                const Complex& a_value = a_values[index];
                a_data[col * lda + row] = scalar<T>(a_value);
                original_a[index] = static_cast<Complex>(a_data[col * lda + row]);
                norm_a_squared += std::norm(original_a[index]);
            }
        }
        const std::vector<T> saved_a(a_data, a_end);
        const double norm_a = std::sqrt(norm_a_squared);

        // Full heevd solve (in-place).
        Tensor a_heevd = host_a.to_device<Device>();
        Tensor w_heevd(DataTypeToEnum<Real>::value, full_eigenvalue_shape);
        w_heevd.zero();
        Tensor dev_w_heevd = w_heevd.to_device<Device>();
        lapack_heevd<T, Device> heevd_solve;
        heevd_solve(n, a_heevd.data<T>(), lda, dev_w_heevd.data<Real>());
        const Tensor host_v_heevd = a_heevd.to_device<DEVICE_CPU>();
        const Tensor host_w_heevd = dev_w_heevd.to_device<DEVICE_CPU>();
        check_standard_eigenpairs(
            original_a, n, lda, n, host_w_heevd.data<Real>(), host_v_heevd.data<T>(), norm_a, tolerance);

        // Partial heevx solve (preserves input A).
        Tensor a_heevx = host_a.to_device<Device>();
        Tensor w_heevx(DataTypeToEnum<Real>::value, full_eigenvalue_shape);
        w_heevx.zero();
        Tensor dev_w_heevx = w_heevx.to_device<Device>();
        Tensor v_heevx(DataTypeToEnum<T>::value, matrix_shape);
        v_heevx.zero();
        Tensor dev_v_heevx = v_heevx.to_device<Device>();
        lapack_heevx<T, Device> heevx_solve;
        heevx_solve(n, lda, a_heevx.data<T>(), neig, dev_w_heevx.data<Real>(), dev_v_heevx.data<T>());
        const Tensor after_a = a_heevx.to_device<DEVICE_CPU>();
        EXPECT_TRUE(std::equal(saved_a.begin(), saved_a.end(), after_a.data<T>())) << "heevx modified A";
        const Tensor host_v_heevx = dev_v_heevx.to_device<DEVICE_CPU>();
        const Tensor host_w_heevx = dev_w_heevx.to_device<DEVICE_CPU>();
        check_standard_eigenpairs(
            original_a, n, lda, neig, host_w_heevx.data<Real>(), host_v_heevx.data<T>(), norm_a, tolerance);
        for (int i = 0; i < neig; ++i)
        {
            const double diff = std::abs(static_cast<double>(host_w_heevx.data<Real>()[i])
                                         - static_cast<double>(host_w_heevd.data<Real>()[i]));
            EXPECT_LT(diff, tolerance * (norm_a + 1.0));
        }

#ifdef __ROCM
        // ROCm stages into n-sized buffers internally so compact neig outputs cannot overflow.
        if (std::is_same<Device, DEVICE_GPU>::value)
        {
            Tensor compact_w(DataTypeToEnum<Real>::value, TensorShape({neig}));
            compact_w.zero();
            Tensor dev_compact_w = compact_w.to_device<Device>();
            Tensor compact_v(DataTypeToEnum<T>::value, TensorShape({lda * neig}));
            compact_v.zero();
            Tensor dev_compact_v = compact_v.to_device<Device>();
            heevx_solve(n, lda, a_heevx.data<T>(), neig, dev_compact_w.data<Real>(), dev_compact_v.data<T>());
            const Tensor host_compact_w = dev_compact_w.to_device<DEVICE_CPU>();
            const Tensor host_compact_v = dev_compact_v.to_device<DEVICE_CPU>();
            check_standard_eigenpairs(
                original_a, n, lda, neig, host_compact_w.data<Real>(), host_compact_v.data<T>(), norm_a, tolerance);
        }
#endif
    }
}
} // namespace
} // namespace kernels
} // namespace container
