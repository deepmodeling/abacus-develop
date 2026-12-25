#include "source_pw/module_pwdft/kernels/stress_op.h"

#include "source_base/constants.h"

#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <vector>

namespace
{

double exact_type1_constant_rhoc(const double g, const double rmax, const double omega)
{
    // \int_0^{rmax} r^2 * sin(g r) / (g r) dr = (sin(g rmax) - g rmax cos(g rmax)) / g^3
    const double gr = g * rmax;
    const double integral = (std::sin(gr) - gr * std::cos(gr)) / (g * g * g);
    return ModuleBase::FOUR_PI * integral / omega;
}

double exact_type0_constant_rhoc(const double g, const double rmax, const double omega)
{
    // d/dg of \int_0^{rmax} r^2 * sin(g r) / (g r) dr:
    // \int_0^{rmax} r * (r cos(g r) / g - sin(g r) / g^2) dr
    const double gr = g * rmax;
    const double g2 = g * g;
    const double g4 = g2 * g2;
    const double numer = 3.0 * gr * std::cos(gr) + (gr * gr - 3.0) * std::sin(gr);
    const double integral = numer / g4;
    return ModuleBase::FOUR_PI * integral / omega;
}

} // namespace

TEST(StressOpRadialIntegralTest, DrhocAuxMatchesAnalyticIntegralsDoubleAndFloat)
{
    const int mesh = 401;
    const double rmax = 2.0;
    const double dr = rmax / static_cast<double>(mesh - 1);
    const double omega = 16.0;
    const int ngg = 2;

    std::vector<double> r_d(static_cast<std::size_t>(mesh), 0.0);
    std::vector<double> rhoc_d(static_cast<std::size_t>(mesh), 1.0);
    std::vector<double> rab_d(static_cast<std::size_t>(mesh), dr);
    for (int ir = 0; ir < mesh; ++ir)
    {
        r_d[static_cast<std::size_t>(ir)] = static_cast<double>(ir) * dr;
    }

    // Extra element gx_arr[ngg] is read by the type == 3 branch (zv charge).
    std::vector<double> gx_d = {1.2, 2.5, 4.0};
    std::vector<double> out_d(static_cast<std::size_t>(ngg), 0.0);

    hamilt::cal_stress_drhoc_aux_op<double, base_device::DEVICE_CPU> op_d;

    op_d(r_d.data(), rhoc_d.data(), gx_d.data(), rab_d.data(), out_d.data(), mesh, 0, ngg, omega, 1);
    for (int igl = 0; igl < ngg; ++igl)
    {
        const double expected = exact_type1_constant_rhoc(gx_d[static_cast<std::size_t>(igl)], rmax, omega);
        EXPECT_NEAR(out_d[static_cast<std::size_t>(igl)], expected, 1.0e-9);
    }

    op_d(r_d.data(), rhoc_d.data(), gx_d.data(), rab_d.data(), out_d.data(), mesh, 0, ngg, omega, 0);
    for (int igl = 0; igl < ngg; ++igl)
    {
        const double expected = exact_type0_constant_rhoc(gx_d[static_cast<std::size_t>(igl)], rmax, omega);
        EXPECT_NEAR(out_d[static_cast<std::size_t>(igl)], expected, 1.0e-9);
    }

    // Float specialization consistency across types 2 and 3.
    std::vector<float> r_f(static_cast<std::size_t>(mesh), 0.0f);
    std::vector<float> rhoc_f(static_cast<std::size_t>(mesh), 1.0f);
    std::vector<float> rab_f(static_cast<std::size_t>(mesh), static_cast<float>(dr));
    for (int ir = 0; ir < mesh; ++ir)
    {
        r_f[static_cast<std::size_t>(ir)] = static_cast<float>(r_d[static_cast<std::size_t>(ir)]);
    }
    std::vector<float> gx_f = {1.2f, 2.5f, 4.0f};
    std::vector<float> out_f(static_cast<std::size_t>(ngg), 0.0f);

    hamilt::cal_stress_drhoc_aux_op<float, base_device::DEVICE_CPU> op_f;

    op_d(r_d.data(), rhoc_d.data(), gx_d.data(), rab_d.data(), out_d.data(), mesh, 0, ngg, omega, 2);
    op_f(r_f.data(), rhoc_f.data(), gx_f.data(), rab_f.data(), out_f.data(), mesh, 0, ngg, omega, 2);
    for (int igl = 0; igl < ngg; ++igl)
    {
        const std::size_t idx = static_cast<std::size_t>(igl);
        EXPECT_NEAR(static_cast<double>(out_f[idx]), out_d[idx], 1.0e-5);
    }

    op_d(r_d.data(), rhoc_d.data(), gx_d.data(), rab_d.data(), out_d.data(), mesh, 0, ngg, omega, 3);
    op_f(r_f.data(), rhoc_f.data(), gx_f.data(), rab_f.data(), out_f.data(), mesh, 0, ngg, omega, 3);
    for (int igl = 0; igl < ngg; ++igl)
    {
        const std::size_t idx = static_cast<std::size_t>(igl);
        EXPECT_NEAR(static_cast<double>(out_f[idx]), out_d[idx], 1.0e-5);
    }
}

TEST(StressOpRadialIntegralTest, SinglePointMeshReturnsZeroIntegral)
{
    const double r = 1.25;
    const double rhoc = 2.0;
    const double rab = 0.1;
    const double gx[2] = {1.5, 0.0};

    hamilt::cal_stress_drhoc_aux_op<double, base_device::DEVICE_CPU> op_d;

    double drhocg_type1 = -1.0;
    op_d(&r, &rhoc, gx, &rab, &drhocg_type1, 1, 0, 1, 10.0, 1);
    EXPECT_DOUBLE_EQ(drhocg_type1, 0.0);

    double drhocg_type2 = -1.0;
    op_d(&r, &rhoc, gx, &rab, &drhocg_type2, 1, 0, 1, 10.0, 2);
    EXPECT_DOUBLE_EQ(drhocg_type2, 0.0);
}
