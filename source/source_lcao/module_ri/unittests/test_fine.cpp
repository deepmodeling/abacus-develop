#include "../ri_rs/gpu.h"
#include "../ri_rs/kernels.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cuda_runtime.h>
#include <vector>

namespace
{
using rirs::Buffer;
using rirs::DeviceBuffer;
using Values = std::vector<double>;

// Phi = sqrt(3/4pi) (z, -x, -y), psi = (1+r^2)/sqrt(4pi).
// Both bases have an unmapped leading s shell to exercise column selection.
const Values knots = {0.0, 1.0, 2.0, 1.0, 1.0, 0.0, 5.0, 4.0,
                      2.0, 2.0, 0.0, 4.0, 0.0,
                      2.0, 2.0, 0.0, 4.0, -1.0,
                      2.0, 2.0, 1.0, 0.0, 1.0,
                      2.0, 2.0, 0.0, 4.0, -2.0};
const std::vector<int> ao_columns = {-1, 0, 1, 2};
const std::vector<int> aux_columns = {-1, 0};
const Values xd = {0.4, -0.8, 0.3};
const Values coeff = {-0.7};
const Values samples = {0.3, 0.2, -0.1, 0.7,
                        0.0, 0.0, 0.0, -0.2,
                        2.0, 0.0, 0.0, 0.8,
                        -0.5, 0.6, 0.4, 0.3};
constexpr double s_norm = 0.28209479177387814;
constexpr double p_norm = 0.48860251190291992;
constexpr double tol = 2.e-13;

void download(const Buffer& buffer, Values& values)
{
    const size_t bytes = values.size() * sizeof(double);
    ASSERT_EQ(cudaSuccess, cudaMemcpy(values.data(), buffer.data, bytes, cudaMemcpyDeviceToHost));
}

// Independent derivative of 2 w (XD phi)^2 C psi, evaluated in Cartesian
// coordinates without harmonics, interpolation or a second CUDA pass.
void reference_tile(const double* points, int rows, double& y, Values& back, Values& grad)
{
    const double do_dr[3] = {-p_norm * xd[1], -p_norm * xd[2], p_norm * xd[0]};
    for (int i = 0; i < rows; ++i)
    {
        const double* q = points + 4 * i;
        const double rr = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
        if (rr >= 4.0) continue;
        const double phi[3] = {p_norm * q[2], -p_norm * q[0], -p_norm * q[1]};
        const double o = xd[0] * phi[0] + xd[1] * phi[1] + xd[2] * phi[2];
        const double psi = s_norm * (1.0 + rr);
        const double a = coeff[0] * psi;
        const double w = q[3];
        y += w * o * o * psi;
        grad[i] = 2.0 * o * o * a;
        for (int j = 0; j < 3; ++j)
        {
            back[j] += w * o * a * phi[j];
            const double dpsi = 2.0 * s_norm * q[j];
            grad[rows + j] += 4.0 * w * o * a * do_dr[j] + 2.0 * w * o * o * coeff[0] * dpsi;
        }
    }
}

TEST(LinearQuad, RecoversTheSameBackBeforeOverwritingSampledOrbitals)
{
    rirs::BlasHandle workspace;
    const Values image = {0.0, 0.0, 0.0, 8.0, 4.0, 1.0, 2.0};
    const int one = 1;
    const int zero = 0;
    const size_t offset = 0;
    Buffer q;
    Buffer images;
    Buffer tables;
    Buffer phi;
    Buffer psi;
    Buffer density;
    Buffer o;
    Buffer a;
    Buffer c;
    Buffer y;
    Buffer back;
    Buffer grad;
    DeviceBuffer<int> ao_map;
    DeviceBuffer<int> aux_map;
    q.load(samples);
    images.load(image);
    tables.load(knots);
    ao_map.load(ao_columns);
    aux_map.load(aux_columns);
    density.load(xd);
    c.load(coeff);
    phi.reserve(12);
    psi.reserve(4);
    o.reserve(4);
    a.reserve(4);
    grad.reserve(7);
    const Values initial_back = {0.01, -0.02, 0.03};
    const Values initial_y = {0.0};
    for (const int limit : {4, 3})
    {
        for (const bool ionic : {false, true})
        {
            double expected_y = 0.0;
            Values expected_back = initial_back;
            y.load(initial_y);
            back.load(initial_back);
            for (int first = 0; first < 4; first += limit)
            {
                const int remaining = 4 - first;
                const int s = std::min(limit, remaining);
                const double* points = q.data + 4 * first;
                const double* host_points = samples.data() + 4 * first;
                const int components = s + 3;
                Values expected_grad(components);
                reference_tile(host_points, s, expected_y, expected_back, expected_grad);
                linear_quad_batch(workspace.handle, 1, 3, 1, s, 1, points, images.data, tables.data,
                                  ao_map.data, aux_map.data, phi.data, psi.data, density.data, o.data, nullptr,
                                  1, &one, &one, &zero, &zero, &offset, nullptr, y.data, nullptr, nullptr,
                                  false, false);
                double* gradient = ionic ? grad.data : nullptr;
                linear_quad_batch(workspace.handle, 1, 3, 1, s, 1, points, images.data, tables.data,
                                  ao_map.data, aux_map.data, phi.data, psi.data, density.data, o.data, a.data,
                                  1, &one, &one, &zero, &zero, &offset, c.data, nullptr, back.data, gradient,
                                  true, ionic);
                if (ionic)
                {
                    Values actual(components);
                    download(grad, actual);
                    for (int i = 0; i < components; ++i) EXPECT_NEAR(expected_grad[i], actual[i], tol);
                }
            }
            Values actual_y(1);
            Values actual_back(3);
            download(y, actual_y);
            download(back, actual_back);
            EXPECT_NEAR(expected_y, actual_y[0], tol);
            for (int j = 0; j < 3; ++j) EXPECT_NEAR(expected_back[j], actual_back[j], tol);
        }
    }
}

TEST(LinearQuad, PointResponseKeepsImageVirialWhenForcesCancel)
{
    const Values image = {1.5, 0.5, -0.1, 8.0, 4.0, 1.0, 2.0, 1.0};
    const double gradient[3] = {-p_norm * xd[1], -p_norm * xd[2], p_norm * xd[0]};
    Buffer images;
    Buffer tables;
    Buffer bars;
    Buffer q;
    Buffer force;
    DeviceBuffer<int> map;
    images.load(image);
    tables.load(knots);
    bars.load(xd);
    map.load(ao_columns);
    for (const int owner : {0, 1})
    {
        const Values point = {1.6, 0.7, 0.3, double(owner), -0.2, 0.1, -0.3};
        q.load(point);
        Values actual(15);
        force.load(actual);
        linear_point_response(1, 1, 6, q.data, images.data, tables.data, map.data, bars.data, force.data);
        download(force, actual);
        for (int i = 0; i < 3; ++i)
        {
            const double expected = owner == 1 ? 0.0 : gradient[i];
            EXPECT_NEAR(-expected, actual[i], tol);
            EXPECT_NEAR(expected, actual[3 + i], tol);
            for (int j = 0; j < 3; ++j)
            {
                const double moment = gradient[i] * (image[j] - point[4 + j]);
                EXPECT_NEAR(moment, actual[6 + 3 * i + j], tol);
            }
        }
    }
}
} // namespace
