#include "source_pw/module_dfpt/dfpt_xc_response.h"

#include "source_base/constants.h"
#include "source_base/matrix3.h"

#include <complex>
#include <vector>

#include <gtest/gtest.h>

namespace
{
const double lat0 = 8.0; // bohr
const double cutoff_ry = 1.0;
const int lda = 1;
const int gga = 2;
const double local_xc = -0.75;
const double grad_xc = 0.5;
const ModuleBase::Vector3<double> grad_rho(0.4, -0.3, 0.2);
const ModuleBase::Vector3<double> miller(3, -2, 1);
const ModuleBase::Vector3<double> finite_q(0.23, 0.19, -0.11);
const ModuleBase::Vector3<double> gamma;

void setup_fft(ModulePW::PW_Basis &basis, bool full_pw)
{
    const ModuleBase::Matrix3 cubic;
    const int side = 10;
    const bool gamma_only = false;
    const int fft_mode = 0;
    basis.setfullpw(full_pw);
    basis.initgrids(lat0, cubic, side, side, side);
    basis.initparameters(gamma_only, cutoff_ry);
    basis.fft_bundle.initfftmode(fft_mode);
    basis.setuptransform();
    basis.collect_local_pw();
}

TEST(DFPTXcResponse, LocalKernel)
{
    ModulePW::PW_Basis ground;
    const bool full_pw = false;
    setup_fft(ground, full_pw);
    ModuleDFPT::XC_First_Order kernel;
    kernel.ground_basis = &ground;
    kernel.func_type = lda;
    kernel.k_rr.assign(ground.nrxx, local_xc);
    const std::complex<double> drho(0.3, -0.1);
    const std::vector<std::complex<double>> drho_r(ground.nrxx, drho);
    std::vector<std::complex<double>> dvxc_r(ground.nrxx, drho);
    const bool computed = ModuleDFPT::compute_dvxc(kernel, ground, finite_q, drho_r, dvxc_r);
    ASSERT_TRUE(computed);
    const std::complex<double> expected = local_xc * drho;
    for (const std::complex<double> &dvxc : dvxc_r)
    {
        EXPECT_EQ(dvxc, expected);
    }
}

void check_harmonic(
    const ModuleDFPT::XC_First_Order &kernel,
    const ModulePW::PW_Basis &response,
    const ModuleBase::Vector3<double> &q_cart,
    double sigma_xc)
{
    // The cubic cell gives K = 2 pi (hkl + q) / lat0 without consulting PW_Basis::gcar.
    const double tpiba = ModuleBase::TWO_PI / lat0;
    const ModuleBase::Vector3<double> gq = (miller + q_cart) * tpiba;
    const double projection = grad_rho * gq;
    const double multiplier = local_xc + grad_xc * gq.norm2() + sigma_xc * projection * projection;
    const double amplitude = 0.3;
    std::vector<std::complex<double>> drho_r(response.nrxx);
    for (int ir = 0; ir < response.nrxx; ++ir)
    {
        const int ix = ir / response.nz / response.ny;
        const int iy = ir / response.nz % response.ny;
        const int iz = ir % response.nz;
        const double turns = miller.x * ix / response.nx + miller.y * iy / response.ny + miller.z * iz / response.nz;
        const double phase = ModuleBase::TWO_PI * turns;
        drho_r[ir] = std::polar(amplitude, phase);
    }
    std::vector<std::complex<double>> dvxc_r(response.nrxx);
    const bool computed = ModuleDFPT::compute_dvxc(kernel, response, q_cart, drho_r, dvxc_r);
    ASSERT_TRUE(computed);
    const double tolerance = 1e-12;
    for (int ir = 0; ir < response.nrxx; ++ir)
    {
        const std::complex<double> error = dvxc_r[ir] - multiplier * drho_r[ir];
        ASSERT_LT(std::abs(error), tolerance) << ir;
    }
}

TEST(DFPTXcResponse, FullGridAtQ)
{
    ModulePW::PW_Basis ground;
    ModulePW::PW_Basis response;
    const bool full_pw = true;
    const bool cutoff_pw = false;
    setup_fft(ground, cutoff_pw);
    setup_fft(response, full_pw);
    const double g2_ry = ModuleBase::TWO_PI * ModuleBase::TWO_PI * miller.norm2() / (lat0 * lat0);
    ASSERT_GT(g2_ry, cutoff_ry);
    ASSERT_GT(response.npw, ground.npw);

    ModuleDFPT::XC_First_Order kernel;
    kernel.ground_basis = &ground;
    kernel.func_type = gga;
    const double no_coupling = 0.0;
    kernel.k_rr.assign(ground.nrxx, local_xc);
    kernel.k_s.assign(ground.nrxx, grad_xc);
    kernel.k_sr.assign(ground.nrxx, no_coupling);
    kernel.k_ss.assign(ground.nrxx, no_coupling);
    const int ncart = 3;
    kernel.grho_r.resize(ncart);
    for (int axis = 0; axis < ncart; ++axis)
    {
        kernel.grho_r[axis].assign(ground.nrxx, grad_rho[axis]);
    }
    check_harmonic(kernel, response, finite_q, no_coupling);
    const double sigma_xc = 0.9;
    kernel.k_ss.assign(ground.nrxx, sigma_xc);
    check_harmonic(kernel, response, gamma, sigma_xc);
    check_harmonic(kernel, response, finite_q, sigma_xc);
    check_harmonic(kernel, response, gamma, sigma_xc);

    kernel.func_type = 0;
    EXPECT_FALSE(ModuleDFPT::valid_xc_kernel(kernel, response));
    kernel.func_type = gga;
    kernel.grho_r.back().pop_back();
    EXPECT_FALSE(ModuleDFPT::valid_xc_kernel(kernel, response));
}

TEST(DFPTXcResponse, InvalidFields)
{
    ModulePW::PW_Basis ground;
    ModulePW::PW_Basis response;
    const bool full_pw = false;
    setup_fft(ground, full_pw);
    setup_fft(response, full_pw);
    ModuleDFPT::XC_First_Order kernel;
    kernel.func_type = lda;
    kernel.k_rr.assign(ground.nrxx, local_xc);
    EXPECT_FALSE(ModuleDFPT::valid_xc_kernel(kernel, response));
    kernel.ground_basis = &ground;
    ASSERT_TRUE(ModuleDFPT::valid_xc_kernel(kernel, response));

    const std::complex<double> amplitude(0.3, -0.1);
    std::vector<std::complex<double>> drho_r(ground.nrxx, amplitude);
    std::vector<std::complex<double>> dvxc_r;
    EXPECT_FALSE(ModuleDFPT::compute_dvxc(kernel, response, gamma, drho_r, drho_r));
    EXPECT_FALSE(ModuleDFPT::compute_dvxc(kernel, response, gamma, drho_r, dvxc_r));
    EXPECT_FALSE(ModuleDFPT::compute_dvxc(kernel, response, gamma, dvxc_r, drho_r));

    dvxc_r = drho_r;
    ++response.startz_current;
    EXPECT_FALSE(ModuleDFPT::compute_dvxc(kernel, response, gamma, drho_r, dvxc_r));
    EXPECT_EQ(dvxc_r, drho_r);
    --response.startz_current;
    ++response.nx;
    EXPECT_FALSE(ModuleDFPT::valid_xc_kernel(kernel, response));
    --response.nx;
    kernel.func_type = gga;
    EXPECT_FALSE(ModuleDFPT::valid_xc_kernel(kernel, response));
    kernel.func_type = lda;
    kernel.k_rr.pop_back();
    EXPECT_FALSE(ModuleDFPT::valid_xc_kernel(kernel, response));
}
} // namespace
