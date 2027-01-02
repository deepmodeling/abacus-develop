#include "source_base/module_math/module_ylm/unittests/ylm_pole.h"
#include "source_base/module_math/module_ylm/ylm.h"
#include "source_base/module_math/module_ylm/ylm_channel.h"

#include <cmath>
#include <cuda_runtime.h>
#include <gtest/gtest.h>
#include <limits>
#include <vector>

namespace
{
namespace sh = ModuleBase::harmonics;

// One thread per channel, with the same output layout as the PW kernels.
template <typename Real, int Order, bool Angular>
__global__ void channels(
    int count,
    Real x,
    Real y,
    Real z,
    bool normalized,
    Real *out)
{
    const int lm = blockIdx.x * blockDim.x + threadIdx.x;
    if (lm < count)
    {
        const int l = static_cast<int>(sqrt(static_cast<double>(lm)));
        const Real q[3] = {x, y, z};
        if (normalized)
        {
            // PW projectors share the radius and direction with radial interpolation.
            const Real r = sqrt(x * x + y * y + z * z);
            const Real inv = Real(1) / r;
            const Real u[3] = {x * inv, y * inv, z * inv};
            sh::at_point<Real, Order, true>(l, lm, u, r, out + lm * sh::width<Order>());
            return;
        }
        sh::channel<Real, Order, Angular>(l, lm, q, out + lm * sh::width<Order>());
    }
}

template <typename Real, int Order, bool Angular>
void evaluate(
    int count,
    Real x,
    Real y,
    Real z,
    bool normalized,
    Real *out)
{
    const std::size_t bytes = count * sh::width<Order>() * sizeof(Real);
    Real *device = nullptr;
    ASSERT_EQ(cudaMalloc(&device, bytes), cudaSuccess);
    channels<Real, Order, Angular><<<(count + 127) / 128, 128>>>(count, x, y, z, normalized, device);
    EXPECT_EQ(cudaGetLastError(), cudaSuccess);
    EXPECT_EQ(cudaMemcpy(out, device, bytes, cudaMemcpyDeviceToHost), cudaSuccess);
    EXPECT_EQ(cudaFree(device), cudaSuccess);
}

template <typename Real, int Order, bool Angular>
void check_channels(
    Real x,
    Real y,
    Real z,
    bool normalized)
{
    constexpr int limit = 65;
    constexpr int count = (limit + 1) * (limit + 1);
    constexpr int width = sh::width<Order>();
    constexpr double tol = sizeof(Real) == sizeof(float) ? 1e-3 : 1e-11;
    std::vector<Real> out(count * width);
    evaluate<Real, Order, Angular>(count, x, y, z, normalized, out.data());

    // Use the CPU all-channel recurrence and its sparse Cartesian lowering operators.
    std::vector<double> v(count);
    std::vector<double> g(3 * count);
    std::vector<double> h(6 * count);
    const double q[3] = {x, y, z};
    if (Angular)
    {
        ModuleBase::Ylm::hes_sph_harm(limit, x, y, z, v.data(), g.data(), h.data());
    }
    else
    {
        ModuleBase::Ylm::solid_harmonics(limit, q[0], q[1], q[2], v.data(), g.data(), h.data());
    }
    // Compare angular derivatives at unit radial scale, including for tiny momenta.
    const double r = Angular ? std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]) : 1.0;
    for (int l = 0; l <= limit; ++l)
    {
        for (int j = 0; j <= 2 * l; ++j)
        {
            const int lm = l * l + j;
            const int m = j % 2 ? (j + 1) / 2 : -j / 2;
            for (int d = 0; d < width; ++d)
            {
                const double ref = d == 0 ? v[lm] : d < 4 ? g[3 * lm + d - 1] : h[6 * lm + d - 4];
                const double scale = d == 0 ? 1.0 : d < 4 ? r : r * r;
                const double error = std::abs(out[width * lm + d] - ref) * scale;
                EXPECT_LE(error, tol * (1 + std::abs(ref) * scale))
                    << "angular=" << Angular << " order=" << Order << " l=" << l << " m=" << m << " q=(" << x << ","
                    << y << "," << z << ") component=" << d;
            }
        }
    }
}

template <typename Real, bool Angular>
void check_orders()
{
    const Real points[][3] = {{0.5, -0.75, 0.25}, {1, 0, 0}, {0, 0, -1}, {Real(1e-8), Real(-2e-8), 1},
        {Real(1e-12), Real(-2e-12), Real(3e-12)}, {0, 0, 0}};
    for (const Real(&q)[3] : points)
    {
        if (Angular && q[0] == 0 && q[1] == 0 && q[2] == 0)
        {
            continue;
        }
        check_channels<Real, 0, Angular>(q[0], q[1], q[2], false);
        check_channels<Real, 1, Angular>(q[0], q[1], q[2], false);
        check_channels<Real, 2, Angular>(q[0], q[1], q[2], false);
    }
}

TEST(SphericalHarmonicsCuda, DoubleChannels)
{
    check_orders<double, true>();
    check_orders<double, false>();
}

TEST(SphericalHarmonicsCuda, FloatChannels)
{
    check_orders<float, true>();
    check_orders<float, false>();
}

__global__ void pole_kernel(
    int l,
    int lm,
    float x,
    float *out)
{
    ylm_ref::pole_channels(l, lm, x, out);
}

void evaluate_pole(
    int l,
    int lm,
    float x,
    float *out)
{
    constexpr std::size_t bytes = ylm_ref::pole_size * sizeof(float);
    float *device = nullptr;
    ASSERT_EQ(cudaMalloc(&device, bytes), cudaSuccess);
    pole_kernel<<<1, 1>>>(l, lm, x, device);
    EXPECT_EQ(cudaGetLastError(), cudaSuccess);
    EXPECT_EQ(cudaMemcpy(out, device, bytes, cudaMemcpyDeviceToHost), cudaSuccess);
    EXPECT_EQ(cudaFree(device), cudaSuccess);
}

TEST(SphericalHarmonicsCuda, NearPoleFloat) { ylm_ref::check_pole_channels(evaluate_pole); }

TEST(SphericalHarmonicsCuda, LowDegreeFloatScaling)
{
    // Hxx of R(4,2) is (9/2) sqrt(5/pi) (z^2 - x^2), independent of y.
    const float tiny = std::ldexp(1.0f, -65);
    const double hxx = 4.5 * std::sqrt(5.0 / std::acos(-1.0)) * tiny * tiny;
    constexpr int width = sh::width<2>();
    float out[37 * width] = {};
    for (int sign : {-1, 0, 1})
    {
        const float x = sign < 0 ? tiny : 0.0f;
        const float z = sign > 0 ? tiny : 0.0f;
        evaluate<float, 2, false>(20, x, 1024.0f, z, false, out);
        const float actual = out[19 * width + 4];
        if (sign == 0)
        {
            EXPECT_EQ(actual, 0.0f);
        }
        else
        {
            EXPECT_GT(sign * actual, 0.0f);
            EXPECT_FLOAT_EQ(actual, static_cast<float>(sign * hxx));
        }
    }

    // On the positive z axis, R(6,0) = sqrt(13/(4*pi)) z^6.
    const double c = std::sqrt(13.0 / (4.0 * std::acos(-1.0)));
    for (float bound : {std::ldexp(1.0f, -20), std::ldexp(1.0f, -16), 1024.0f})
    {
        for (float z : {std::nextafter(bound, 0.0f), bound, std::nextafter(bound, 2.0f * bound)})
        {
            evaluate<float, 2, false>(37, 0.0f, 0.0f, z, false, out);
            const float *f = out + 36 * width;
            const double z4 = std::pow(static_cast<double>(z), 4);
            EXPECT_FLOAT_EQ(f[0], static_cast<float>(c * z4 * z * z));
            EXPECT_FLOAT_EQ(f[3], static_cast<float>(6 * c * z4 * z));
            EXPECT_FLOAT_EQ(f[9], static_cast<float>(30 * c * z4));
        }
    }
}

TEST(SphericalHarmonicsCuda, LowDegreeDoubleScaling)
{
    double out[49 * 10] = {};
    for (int exponent : {65, 160, 161})
    {
        const double large = std::ldexp(1.0, exponent);
        for (int axis : {0, 1})
        {
            for (double x : {0.0, 0.25, 1.0})
            {
                const double z = 1 - x;
                double q[3] = {large, large, z};
                q[axis] = x;
                evaluate<double, 2, false>(49, q[0], q[1], z, false, out);
                for (int l : {4, 5, 6})
                {
                    const int lm = l * l + 3;
                    const double *grad = out + 10 * lm + 1;
                    const double *hess = out + 10 * lm + 4;
                    ylm_ref::check_reduced(l, axis, q, grad, hess);
                }
            }
        }
    }
}

TEST(SphericalHarmonicsCuda, NearOriginRecurrence)
{
    const float q[3] = {1.33e-6f, -0.006f, 0.008f};
    float v[64] = {};
    float g[64 * 4] = {};
    float h[64 * 10] = {};
    evaluate<float, 0, false>(64, q[0], q[1], q[2], false, v);
    evaluate<float, 1, false>(64, q[0], q[1], q[2], false, g);
    evaluate<float, 2, false>(64, q[0], q[1], q[2], false, h);
    for (int lm = 49; lm < 64; ++lm)
    {
        ylm_ref::check_seventh(lm, q, v + lm, g + 4 * lm, h + 10 * lm);
    }
}

TEST(SphericalHarmonicsCuda, ProjectorDirections)
{
    check_channels<float, 2, true>(0.5f, -0.75f, 0.25f, true);
    check_channels<float, 2, true>(0, 0, -1, true);
    check_channels<float, 2, true>(1, 0, 0, true);
}

template <typename Real>
void extreme_gradients(Real tiny, Real large)
{
    const long double c = std::sqrt(3.0L / (4 * std::acos(-1.0L)));
    Real grad[16] = {};
    evaluate<Real, 1, true>(4, tiny, 0, 0, false, grad);
    EXPECT_EQ(grad[3], 0);
    EXPECT_NEAR(grad[7] * tiny, Real(c), 4 * std::numeric_limits<Real>::epsilon());
    evaluate<Real, 1, true>(4, large, large, 0, false, grad);
    EXPECT_EQ(grad[3], 0);
    EXPECT_NEAR(grad[7] * large, Real(c / std::sqrt(2.0L)), 4 * std::numeric_limits<Real>::epsilon());

    // For Y_10 = c*z/r, d_x d_z Y_10 = -c/x^2 on the positive x axis.
    const Real x = std::ldexp(Real(1), std::numeric_limits<Real>::max_exponent / 2 + 2);
    Real hess[40] = {};
    evaluate<Real, 2, true>(4, x, 0, 0, false, hess);
    EXPECT_NEAR(hess[16] * x * x, Real(-c), 32 * std::numeric_limits<Real>::epsilon());
}

TEST(SphericalHarmonicsCuda, ExtremeCoordinates)
{
    extreme_gradients<double>(4e-309, 1.5e308);
    extreme_gradients<float>(2e-39f, 3e38f);
}

// Evaluate only the requested high-degree channel, including the PW direction entry point.
template <typename Real>
__global__ void selected_channel(
    int l,
    int m,
    Real x,
    Real *out)
{
    const int lm = l * l + 2 * m - 1;
    const Real p[3] = {x, 0, 1};
    const Real r = sqrt(1 + x * x);
    const Real u[3] = {x / r, 0, 1 / r};
    sh::channel<Real, 0, true>(l, lm, p, out);
    sh::channel<Real, 1, true>(l, lm, p, out + 1);
    sh::channel<Real, 2, true>(l, lm, p, out + 5);
    sh::at_point<Real, 2, true>(l, lm, u, r, out + 15);
}

template <typename Real>
void check_selected(
    int l,
    int m,
    Real x,
    double value,
    double dxx)
{
    Real host[25] = {};
    Real *device = nullptr;
    ASSERT_EQ(cudaMalloc(&device, sizeof(host)), cudaSuccess);
    selected_channel<Real><<<1, 1>>>(l, m, x, device);
    EXPECT_EQ(cudaGetLastError(), cudaSuccess);
    EXPECT_EQ(cudaMemcpy(host, device, sizeof(host), cudaMemcpyDeviceToHost), cudaSuccess);
    EXPECT_EQ(cudaFree(device), cudaSuccess);
    const double tol = sizeof(Real) == sizeof(float) ? 5e-5 : 2e-10;
    for (int j : {0, 1, 5, 15})
    {
        EXPECT_NEAR(host[j], value, tol * std::abs(value));
    }
    for (int j : {9, 19})
    {
        EXPECT_NEAR(host[j], dxx, tol * std::abs(dxx));
    }
    if (x == 0)
    {
        for (Real component : host)
        {
            EXPECT_EQ(component, 0);
        }
    }
}

TEST(SphericalHarmonicsCuda, CudaHighDegreeScaling)
{
    check_selected(192, 96, 0.0f, 0, 0);
    check_selected(256, 128, 0.5f, 0.003890857942940957, 39.18433922026623);
    check_selected(1536, 768, 0.0, 0, 0);
    check_selected(1536, 768, 0.5, 7.900067406537057e-14, 2.962715595839158e-8);
}

__global__ void extreme_channels(double *out)
{
    const double q[3] = {.25, ldexp(1., -1000), 63. / 16};
    sh::channel<double, 2, false>(513, 513 * 513 + 100, q, out);
    const double axis[3] = {0, 0, ldexp(1., -511)};
    sh::channel<double, 2, true>(7, 50, axis, out + 10);
    const float p[3] = {.125f, ldexpf(1.f, -80), 8};
    float f[10] = {};
    sh::channel<float, 0, false>(64, 4154, p, f);
    out[20] = f[0];
    sh::channel<float, 1, false>(64, 4154, p, f);
    out[21] = f[0];
    sh::channel<float, 2, false>(64, 4154, p, f);
    out[22] = f[0];
    const float near_pole[3] = {ldexpf(1.f, -24), 0, 8};
    sh::channel<float, 0, false>(64, 4103, near_pole, f);
    out[23] = f[0];
}

TEST(YlmChannelGPU, IndependentExponents)
{
    double host[24] = {};
    double *device = nullptr;
    ASSERT_EQ(cudaMalloc(&device, sizeof(host)), cudaSuccess);
    extreme_channels<<<1, 1>>>(device);
    ASSERT_EQ(cudaGetLastError(), cudaSuccess);
    EXPECT_EQ(cudaMemcpy(host, device, sizeof(host), cudaMemcpyDeviceToHost), cudaSuccess);
    EXPECT_EQ(cudaFree(device), cudaSuccess);
    EXPECT_NEAR(host[0], 72.32475350138175, 1e-9);
    EXPECT_NEAR(host[4], 1715348.694188217, 1e-5);
    EXPECT_EQ(host[19], 0);
    EXPECT_NEAR(host[23] / 1e30, 3.940350549600266, 1e-4);
    for (int i = 20; i < 23; ++i)
    {
        EXPECT_NEAR(host[i], -0.0005068512265979883, 1e-10);
    }
}

} // namespace
