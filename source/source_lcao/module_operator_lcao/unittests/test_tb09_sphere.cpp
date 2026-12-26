#include "../tb09_sphere.h"
#include "source_hamilt/module_xc/libxc_host.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>
#include <xc.h>
#include <xc_funcs.h>

namespace
{
using hamilt::tb09::Sample;
using hamilt::tb09::Sphere;

constexpr int nproj = 2;
constexpr int matrix_size = nproj * nproj;
constexpr double fixed_c = 1.27;
constexpr double hartree_to_ry = 2.0;
const std::array<double, 3> direction = {{2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0}};
const std::array<double, matrix_size> up = {{0.72, 0.14, 0.14, 0.37}};
const std::array<double, matrix_size> down = {{0.29, -0.06, -0.06, 0.22}};

Sphere sampled_sphere(double wave_scale, double core_scale)
{
    Sphere sphere;
    const double x[] = {0.2, 0.6};
    const double weight[] = {0.4, 0.6};
    for (int i = 0; i < 2; ++i)
    {
        const double r = x[i];
        // Two polynomial partial waves and an unpolarized frozen core.
        const double core_rho = core_scale * (1.0 + 0.1 * r + 0.05 * r * r);
        const double core_grad = core_scale * (0.1 + 0.1 * r);
        const double core_lapl = 0.1 * core_scale;
        const double core_tau = core_scale * (0.7 + 0.2 * r);
        sphere.core.push_back({weight[i], core_rho, {core_grad, 0.0, 0.0}, core_lapl, core_tau});
        sphere.phi.push_back(wave_scale * (1.0 + 0.25 * r));
        sphere.phi.push_back(wave_scale * (0.5 - 0.2 * r + 0.2 * r * r));
        sphere.grad.push_back({0.25 * wave_scale, 0.0, 0.0});
        sphere.grad.push_back({wave_scale * (-0.2 + 0.4 * r), 0.0, 0.0});
        sphere.lapl.push_back(0.0);
        sphere.lapl.push_back(0.4 * wave_scale);
    }
    return sphere;
}

std::vector<double> occupation(int nspin)
{
    std::vector<double> data(nspin * matrix_size);
    for (int i = 0; i < matrix_size; ++i)
    {
        if (nspin == 2)
        {
            data[i] = up[i];
            data[matrix_size + i] = down[i];
        }
        else
        {
            data[i] = up[i] + down[i];
            for (int a = 1; a < nspin; ++a)
            {
                data[a * matrix_size + i] = direction[a - 1] * (up[i] - down[i]);
            }
        }
    }
    return data;
}

class Functional
{
  public:
    Functional(int id, int polarization)
    {
        if (XC_Functional_Libxc::init_func_host(&value, id, polarization) != 0)
        {
            throw std::runtime_error("Libxc could not initialize the sphere test reference");
        }
    }
    Functional(const Functional &) = delete;
    Functional &operator=(const Functional &) = delete;
    ~Functional() { xc_func_end(&value); }
    xc_func_type value{};
};

struct Density
{
    std::array<double, 2> rho;
    std::array<double, 2> dx;
    std::array<double, 2> lapl;
    std::array<double, 2> tau;

    std::array<double, 3> sigma() const { return {{dx[0] * dx[0], dx[0] * dx[1], dx[1] * dx[1]}}; }
};

Density reconstruct(
    const Sphere &sphere,
    std::size_t point,
    const std::vector<double> &dm,
    int channels)
{
    Density density{};
    const Sample &core = sphere.core[point];
    const std::size_t offset = point * nproj;
    const double *phi = sphere.phi.data() + offset;
    for (int s = 0; s < channels; ++s)
    {
        density.rho[s] = core.rho / channels;
        density.dx[s] = core.grad.x / channels;
        density.lapl[s] = core.lapl / channels;
        density.tau[s] = core.tau / channels;
        for (int p = 0; p < nproj; ++p)
        {
            for (int q = 0; q < nproj; ++q)
            {
                const double d = dm[s * matrix_size + p * nproj + q];
                const double dp = sphere.grad[offset + p].x;
                const double dq = sphere.grad[offset + q].x;
                density.rho[s] += d * phi[p] * phi[q];
                density.dx[s] += d * (dp * phi[q] + phi[p] * dq);
                density.lapl[s] +=
                    d * (sphere.lapl[offset + p] * phi[q] + 2.0 * dp * dq + phi[p] * sphere.lapl[offset + q]);
                density.tau[s] += 0.5 * d * dp * dq;
            }
        }
    }
    return density;
}

double pbe_energy_density(const Functional &exchange, const Functional &correlation, const Density &density)
{
    const std::array<double, 3> sigma = density.sigma();
    double ex = 0.0;
    double ec = 0.0;
    xc_gga_exc(&exchange.value, 1, density.rho.data(), sigma.data(), &ex);
    xc_gga_exc(&correlation.value, 1, density.rho.data(), sigma.data(), &ec);
    return (density.rho[0] + density.rho[1]) * (ex + ec);
}

std::vector<double> reference_matrix(const Sphere &sphere, int channels)
{
    const int polarization = channels == 1 ? XC_UNPOLARIZED : XC_POLARIZED;
    Functional tb09(XC_MGGA_X_TB09, polarization);
    Functional pw92(XC_LDA_C_PW, polarization);
    Functional pbe_x(XC_GGA_X_PBE, polarization);
    Functional pbe_c(XC_GGA_C_PBE, polarization);
    xc_func_set_ext_params_name(&tb09.value, "c", fixed_c);

    const std::vector<double> dm = occupation(channels);
    constexpr double step = 1e-5;
    std::vector<double> reference(channels * matrix_size, 0.0);
    for (std::size_t point = 0; point < sphere.core.size(); ++point)
    {
        const Density density = reconstruct(sphere, point, dm, channels);
        const std::array<double, 3> sigma = density.sigma();
        for (int s = 0; s < channels; ++s)
        {
            EXPECT_GT(density.rho[s], 0.0);
            EXPECT_GT(density.tau[s], sigma[2 * s] / (8.0 * density.rho[s]));
        }
        double vx[2] = {};
        double vc[2] = {};
        double vsigma[3] = {};
        double vlapl[2] = {};
        double vtau[2] = {};
        xc_mgga_vxc(
            &tb09.value, 1, density.rho.data(), sigma.data(), density.lapl.data(), density.tau.data(), vx, vsigma,
            vlapl, vtau);
        xc_lda_vxc(&pw92.value, 1, density.rho.data(), vc);

        // Differentiate the PBE energy along the density variation from one
        // projector-matrix element, independently of the production contraction.
        const std::size_t offset = point * nproj;
        for (int s = 0; s < channels; ++s)
        {
            for (int p = 0; p < nproj; ++p)
            {
                for (int q = 0; q < nproj; ++q)
                {
                    const double phi_p = sphere.phi[offset + p];
                    const double phi_q = sphere.phi[offset + q];
                    const double product = phi_p * phi_q;
                    const double product_dx = sphere.grad[offset + p].x * phi_q + phi_p * sphere.grad[offset + q].x;
                    Density plus = density;
                    Density minus = density;
                    plus.rho[s] += step * product;
                    plus.dx[s] += step * product_dx;
                    minus.rho[s] -= step * product;
                    minus.dx[s] -= step * product_dx;
                    const double pbe_plus = pbe_energy_density(pbe_x, pbe_c, plus);
                    const double pbe_minus = pbe_energy_density(pbe_x, pbe_c, minus);
                    const double pbe_derivative = (pbe_plus - pbe_minus) / (2.0 * step);
                    reference[s * matrix_size + p * nproj + q] +=
                        hartree_to_ry * sphere.core[point].weight * ((vx[s] + vc[s]) * product - pbe_derivative);
                }
            }
        }
    }
    return reference;
}

class TB09Sphere : public testing::TestWithParam<int>
{
};

TEST_P(TB09Sphere, RejectsInvalidProjectorTablesBeforeUpdatingTheMatrix)
{
    const int nspin = GetParam();
    const Sphere ae = sampled_sphere(1.0, 0.36);
    Sphere ps = sampled_sphere(0.9, 0.3);
    const std::vector<double> dm = occupation(nspin);
    const std::vector<double> initial(dm.size(), 0.25);
    std::vector<double> matrix = initial;
    using hamilt::tb09::add_sphere_correction;
    EXPECT_THROW(add_sphere_correction(ae, ps, dm, 0, nspin, fixed_c, matrix), std::invalid_argument);
    const int excessive = std::numeric_limits<int>::max();
    EXPECT_THROW(add_sphere_correction(ae, ps, dm, excessive, nspin, fixed_c, matrix), std::invalid_argument);
    ps.grad.pop_back();
    EXPECT_THROW(add_sphere_correction(ae, ps, dm, nproj, nspin, fixed_c, matrix), std::invalid_argument);
    EXPECT_EQ(matrix, initial);
}

TEST_P(TB09Sphere, IdenticalAEAndPSCancel)
{
    const int nspin = GetParam();
    const Sphere ae = sampled_sphere(1.0, 0.36);
    const Sphere ps = ae;
    const std::vector<double> dm = occupation(nspin);
    std::vector<double> correction(dm.size(), 0.0);
    hamilt::tb09::add_sphere_correction(ae, ps, dm, nproj, nspin, fixed_c, correction);
    for (double value : correction)
    {
        EXPECT_DOUBLE_EQ(value, 0.0);
    }
}

TEST_P(TB09Sphere, DifferentAEAndPSMatchIndependentReference)
{
    const int nspin = GetParam();
    const Sphere ae = sampled_sphere(1.0, 0.36);
    const Sphere ps = sampled_sphere(0.78, 0.27);
    const std::vector<double> dm = occupation(nspin);
    const int channels = nspin == 1 ? 1 : 2;
    const std::vector<double> ae_reference = reference_matrix(ae, channels);
    const std::vector<double> ps_reference = reference_matrix(ps, channels);
    std::vector<double> expected(dm.size());
    for (std::size_t i = 0; i < ae_reference.size(); ++i)
    {
        expected[i] = ae_reference[i] - ps_reference[i];
    }
    if (nspin == 4)
    {
        // A spatially constant spin direction lets the two-channel reference
        // be rotated directly into the four Pauli components.
        for (int i = 0; i < matrix_size; ++i)
        {
            const double first = expected[i];
            const double second = expected[matrix_size + i];
            expected[i] = 0.5 * (first + second);
            for (int a = 1; a < nspin; ++a)
            {
                expected[a * matrix_size + i] = 0.5 * (first - second) * direction[a - 1];
            }
        }
        ASSERT_GT(std::abs(expected[2 * matrix_size + 1]), 1e-4);
    }
    ASSERT_GT(std::abs(expected[1]), 1e-3);

    std::vector<double> correction(dm.size(), 0.0);
    hamilt::tb09::add_sphere_correction(ae, ps, dm, nproj, nspin, fixed_c, correction);
    double max_error = 0.0;
    for (std::size_t i = 0; i < correction.size(); ++i)
    {
        EXPECT_NEAR(correction[i], expected[i], 2e-9) << "matrix entry " << i;
        max_error = std::max(max_error, std::abs(correction[i] - expected[i]));
    }
    RecordProperty(
        "off_diagonal_reference_Ry", (testing::Message() << std::setprecision(16) << expected[1]).GetString());
    RecordProperty("max_reference_error_Ry", (testing::Message() << std::setprecision(6) << max_error).GetString());
}

INSTANTIATE_TEST_SUITE_P(SpinRepresentations, TB09Sphere, testing::Values(1, 2, 4));
} // namespace
