#include "../libxc_abacus.h"
#include "../xc_functional.h"
#include "source_estate/module_charge/charge.h"
#include "source_base/module_device/device.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <tuple>
#include <vector>

#if defined(__CUDA) && defined(ABACUS_LIBXC_CUDA)
namespace
{
class LibxcCudaPotential : public testing::TestWithParam<std::tuple<int, int, int>>
{
  protected:
    std::vector<xc_func_type> host;
    std::vector<xc_func_type> device;

    void TearDown() override
    {
        XC_Functional_Libxc::finish_func(host);
        XC_Functional_Libxc::finish_func(device);
    }
};

TEST_P(LibxcCudaPotential, MatchesHostAcrossBatchBoundaries)
{
    if (!base_device::information::probe_gpu_availability())
    {
        GTEST_SKIP() << "CUDA-enabled ABACUS and Libxc are required.";
    }
    const std::tuple<int, int, int> parameters = GetParam();
    const int id = std::get<0>(parameters);
    const int spin = std::get<1>(parameters);
    const int points = std::get<2>(parameters);
    const int nsigma = spin == 1 ? 1 : 3;
    const std::vector<int> ids = {id};
    host = XC_Functional_Libxc::init_func(ids, spin, 0.31, 0.09);
    device = XC_Functional_Libxc::init_func(ids, spin, 0.31, 0.09, true);
    const bool is_lda = host[0].info->family == XC_FAMILY_LDA;
    const std::size_t rho_size = static_cast<std::size_t>(points) * spin;
    const std::size_t sigma_size = static_cast<std::size_t>(points) * nsigma;
    std::vector<double> rho(rho_size);
    std::vector<double> sigma(sigma_size);
    for (int i = 0; i < points; ++i)
    {
        // Include vacuum, threshold, ordinary and strongly polarized densities.
        const double density = i % 17 == 0 ? 0.0 : (i % 19 == 0 ? 1.0e-12 : 0.05 + 0.001 * (i % 997));
        rho[i * spin] = density;
        if (spin == 2)
        {
            rho[i * spin + 1] = density * (i % 23 == 0 ? 1.0e-8 : 0.4);
        }
        for (int j = 0; j < nsigma; ++j)
        {
            sigma[i * nsigma + j] = density * density * (j == 1 ? 0.1 : 0.3);
        }
    }
    if (id == XC_HYB_GGA_XC_HSE06 && points >= 2)
    {
        // Exercise the WPBEH small-gradient limit above the density cutoff.
        if (spin == XC_UNPOLARIZED)
        {
            rho[0] = 0.1;
            rho[1] = 0.1;
            sigma[0] = 0.0;
            sigma[1] = 1.0e-16;
        }
        else
        {
            // Parallel spin gradients split 60:40 give a total sigma of 1e-6.
            rho[0] = 0.03;
            rho[1] = 0.02;
            sigma[0] = 0.36e-6;
            sigma[1] = 0.24e-6;
            sigma[2] = 0.16e-6;
        }
    }
    std::vector<double> exc_host(points, 23.0);
    std::vector<double> vrho_host(rho_size, 23.0);
    std::vector<double> vsigma_host(sigma_size, 23.0);
    std::vector<double> exc_device(points, 23.0);
    std::vector<double> vrho_device(rho_size, 23.0);
    std::vector<double> vsigma_device(sigma_size, 23.0);
    const double* rho_data = rho.data();
    const double* sigma_data = sigma.data();
    double* exc_host_data = exc_host.data();
    double* vrho_host_data = vrho_host.data();
    double* vsigma_host_data = vsigma_host.data();
    double* exc_device_data = exc_device.data();
    double* vrho_device_data = vrho_device.data();
    double* vsigma_device_data = vsigma_device.data();
    xc_func_set_dens_threshold(&host[0], 1.0e-10);
    xc_func_set_dens_threshold(&device[0], 1.0e-10);
    if (is_lda)
    {
        xc_lda_exc_vxc(&host[0], points, rho_data, exc_host_data, vrho_host_data);
    }
    else
    {
        xc_gga_exc_vxc(&host[0], points, rho_data, sigma_data, exc_host_data, vrho_host_data, vsigma_host_data);
    }
    XC_Functional_Libxc::xc_cuda_exc_vxc(device[0], points, rho_data, sigma_data,
                                        exc_device_data, vrho_device_data, vsigma_device_data);
    for (std::size_t i = 0; i < exc_host.size(); ++i)
    {
        ASSERT_TRUE(std::isfinite(exc_host[i])) << i;
        ASSERT_TRUE(std::isfinite(exc_device[i])) << i;
        const double tolerance = 2.0e-11 * std::max(1.0, std::abs(exc_host[i]));
        ASSERT_NEAR(exc_device[i], exc_host[i], tolerance) << i;
    }
    for (std::size_t i = 0; i < vrho_host.size(); ++i)
    {
        ASSERT_TRUE(std::isfinite(vrho_host[i])) << i;
        ASSERT_TRUE(std::isfinite(vrho_device[i])) << i;
        const double tolerance = 2.0e-10 * std::max(1.0, std::abs(vrho_host[i]));
        ASSERT_NEAR(vrho_device[i], vrho_host[i], tolerance) << i;
    }
    if (!is_lda)
    {
        for (std::size_t i = 0; i < vsigma_host.size(); ++i)
        {
            ASSERT_TRUE(std::isfinite(vsigma_host[i])) << i;
            ASSERT_TRUE(std::isfinite(vsigma_device[i])) << i;
            const double tolerance = 2.0e-10 * std::max(1.0, std::abs(vsigma_host[i]));
            ASSERT_NEAR(vsigma_device[i], vsigma_host[i], tolerance) << i;
        }
    }
}

INSTANTIATE_TEST_SUITE_P(LdaGgaHse,
                        LibxcCudaPotential,
                        testing::Combine(testing::Values(XC_LDA_X, XC_GGA_C_PBE, XC_HYB_GGA_XC_HSE06),
                                         testing::Values(XC_UNPOLARIZED, XC_POLARIZED),
                                         testing::Values(1, 65536, 65537, 131075)));
} // namespace
#endif

#ifdef __LIBXC
TEST(LibxcMeta, FourComponentSpinProjectionAcrossBatches)
{
    constexpr int points = 1025;
    ModulePW::PW_Basis basis;
    basis.nrxx = points;
    basis.npw = points;
    basis.nmaxgr = points;
    basis.nxyz = points;
    std::vector<ModuleBase::Vector3<double>> gcar(points, ModuleBase::Vector3<double>(1, 0, 0));
    basis.gcar = gcar.data();
    std::vector<double> core(points, 0.02);
    double density[4][points] = {};
    double kinetic[4][points] = {};
    double *rho[] = {density[0], density[1], density[2], density[3]};
    double *tau[] = {kinetic[0], kinetic[1], kinetic[2], kinetic[3]};
    Charge charge;
    charge.rhopw = &basis;
    charge.rho_core = core.data();
    charge.rho = rho;
    charge.kin_r = tau;
    XC_Functional::set_xc_type("SCAN");
    const std::vector<int> ids = XC_Functional::get_func_id();
    typedef std::tuple<double, double, ModuleBase::matrix, ModuleBase::matrix> Result;
    for (int i = 0; i < points; ++i)
    {
        rho[0][i] = 0.4 + i * 0.0001;
        rho[1][i] = 0.2;
        tau[0][i] = 0.6;
        tau[1][i] = 0.3;
    }
    const Result collinear = XC_Functional_Libxc::v_xc_meta(ids, points, 1.0, 1.0, &charge, 2, 0.0, 0.0);
    for (int i = 0; i < points; ++i)
    {
        rho[3][i] = rho[0][i] - rho[1][i];
        rho[0][i] += rho[1][i];
        rho[1][i] = 0.0;
        tau[3][i] = tau[0][i] - tau[1][i];
        tau[0][i] += tau[1][i];
        tau[1][i] = 0.0;
    }
    const Result spinor = XC_Functional_Libxc::v_xc_meta(ids, points, 1.0, 1.0, &charge, 4, 0.0, 0.0);
    EXPECT_NEAR(std::get<0>(spinor), std::get<0>(collinear), 1e-12);
    EXPECT_NEAR(std::get<1>(spinor), std::get<1>(collinear), 1e-12);
    const ModuleBase::matrix *reference[] = {&std::get<2>(collinear), &std::get<3>(collinear)};
    const ModuleBase::matrix *actual[] = {&std::get<2>(spinor), &std::get<3>(spinor)};
    for (int field = 0; field < 2; ++field)
    {
        const ModuleBase::matrix &v = *actual[field];
        const ModuleBase::matrix &ref = *reference[field];
        ASSERT_EQ(v.nr, 4);
        for (int i = 0; i < points; ++i)
        {
            EXPECT_NEAR(v(0, i) + v(3, i), ref(0, i), 1e-12);
            EXPECT_NEAR(v(0, i) - v(3, i), ref(1, i), 1e-12);
        }
    }

    // Vary the local axis while keeping a transverse kinetic component.
    const int last = points - 1;
    tau[1][last] = 0.15;
    const std::function<Result()> evaluate = [&]()
    {
        return XC_Functional_Libxc::v_xc_meta(ids, points, 1.0, 1.0, &charge, 4, 0.0, 0.0);
    };
    const Result tilted = evaluate();
    constexpr double step = 1e-5;
    double *variables[] = {&rho[1][last], &tau[3][last]};
    const double derivatives[] = {std::get<2>(tilted)(1, last), std::get<3>(tilted)(3, last)};
    for (int field = 0; field < 2; ++field)
    {
        double &value = *variables[field];
        const double original = value;
        value = original + step;
        const double plus = std::get<0>(evaluate());
        value = original - step;
        const double minus = std::get<0>(evaluate());
        value = original;
        EXPECT_NEAR(derivatives[field], points * (plus - minus) / (2 * step), 1e-7);
    }

    rho[3][last] = 0.0;
    const Result unpolarized = evaluate();
    for (int is = 1; is < 4; ++is)
    {
        EXPECT_DOUBLE_EQ(std::get<2>(unpolarized)(is, last), 0.0);
        EXPECT_DOUBLE_EQ(std::get<3>(unpolarized)(is, last), 0.0);
    }
}
#endif
