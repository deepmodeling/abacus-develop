#include <gtest/gtest.h>

#ifdef __LIBXC

#include "source_pw/module_dfpt/dfpt_xc_analytic.h"

#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"
#include "source_basis/module_pw/pw_basis.h"

#include "source_hamilt/module_xc/libxc_host.h"
#include <xc_funcs.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <memory>
#include <vector>

namespace
{
using ModuleDFPT::compute_dvxc;
using ModuleDFPT::make_xc_kernel;
using ModuleDFPT::XC_First_Order;

const int lda_type = 1;
const int gga_type = 2;
const double imag_ratio = 0.3;
const double lda_eta = 1.0e-5;
const double gga_eta = 2.0e-6;
const double rho_mean = 0.1;
const std::vector<int> pbe = {XC_GGA_X_PBE, XC_GGA_C_PBE};
const std::vector<int> pz = {XC_LDA_X, XC_LDA_C_PZ};
const ModuleBase::Vector3<double> gamma_q(0.0, 0.0, 0.0);
const double lat0 = 1.8897261255; // bohr
const ModuleBase::Matrix3 cubic{6, 0, 0, 0, 6, 0, 0, 0, 6};

void setup_fft(ModulePW::PW_Basis &pw, double ecut_ry)
{
    const bool gamma_only = false;
    const int fft_mode = 0;
    pw.initparameters(gamma_only, ecut_ry);
    pw.fft_bundle.initfftmode(fft_mode);
    pw.setuptransform();
    pw.collect_local_pw();
}

void make_basis(ModulePW::PW_Basis &pw)
{
    const double ecut_ry = 20.0;
    pw.initgrids(lat0, cubic, ecut_ry);
    setup_fft(pw, ecut_ry);
}

// Positive Gaussian centered in the cell, with width in fractional coordinates.
std::vector<double> gaussian_rho(const ModulePW::PW_Basis &pw)
{
    const double peak_rho = 0.3;
    const double width2 = 0.08;
    std::vector<double> rho(pw.nrxx);
    for (int ir = 0; ir < pw.nrxx; ++ir)
    {
        const double x = static_cast<double>(ir / pw.nz / pw.ny) / pw.nx - 0.5;
        const double y = static_cast<double>(ir / pw.nz % pw.ny) / pw.ny - 0.5;
        const double z = static_cast<double>(ir % pw.nz) / pw.nz - 0.5;
        const double exponent = -(x * x + y * y + z * z) / width2;
        rho[ir] = peak_rho * std::exp(exponent);
    }
    return rho;
}

// Smooth amplitude with nonzero gradients in two directions.
std::vector<std::complex<double>> cosine_drho(const ModulePW::PW_Basis &pw, const double imag_fraction)
{
    std::vector<std::complex<double>> drho_r(pw.nrxx);
    for (int ir = 0; ir < pw.nrxx; ++ir)
    {
        const double x = ModuleBase::TWO_PI * (ir / pw.nz / pw.ny) / pw.nx;
        const double y = ModuleBase::TWO_PI * (ir / pw.nz % pw.ny) / pw.ny;
        const double amplitude = 0.02 * (std::cos(x) + 0.5 * std::cos(y) + 0.3 * std::cos(x + y) * std::cos(2.0 * x));
        const double imaginary = imag_fraction * amplitude;
        drho_r[ir] = std::complex<double>(amplitude, imaginary);
    }
    return drho_r;
}

// The derivatives of real fields use physical wave vectors in bohr^-1.
void fft_gradient(
    const ModulePW::PW_Basis &pw, const std::vector<double> &rho_r, std::array<std::vector<double>, 3> &grad_r)
{
    std::vector<std::complex<double>> rho_g(pw.npw);
    pw.real2recip(rho_r.data(), rho_g.data());
    std::vector<std::complex<double>> grad_g(pw.npw);
    for (int axis = 0; axis < 3; ++axis)
    {
        for (int ig = 0; ig < pw.npw; ++ig)
        {
            const double g_axis = pw.tpiba * pw.gcar[ig][axis];
            grad_g[ig] = std::complex<double>(0.0, g_axis) * rho_g[ig];
        }
        grad_r[axis].resize(pw.nrxx);
        pw.recip2real(grad_g.data(), grad_r[axis].data());
    }
}

double grad_norm2(const std::array<std::vector<double>, 3> &gradient, int ir)
{
    const ModuleBase::Vector3<double> grad_r(gradient[0][ir], gradient[1][ir], gradient[2][ir]);
    return grad_r.norm2();
}

// Reference potential in Hartree. GGA adds -div(2 vsigma grad rho).
void libxc_potential(
    const ModulePW::PW_Basis &pw,
    const std::vector<int> &ids,
    const std::vector<double> &rho,
    bool gga,
    std::vector<double> &potential)
{
    const int n = pw.nrxx;
    std::array<std::vector<double>, 3> gradient;
    std::vector<double> sigma(n);
    if (gga)
    {
        fft_gradient(pw, rho, gradient);
        for (int ir = 0; ir < n; ++ir)
        {
            sigma[ir] = grad_norm2(gradient, ir);
        }
    }
    potential.assign(n, 0.0);
    std::vector<double> vsigma(n, 0.0);
    for (int id : ids)
    {
        xc_func_type func;
        ASSERT_EQ(XC_Functional_Libxc::init_func_host(&func, id, XC_UNPOLARIZED), 0);
        std::vector<double> vr(n);
        std::vector<double> vs(n);
        std::vector<double> zk(n);
        if (gga)
        {
            xc_gga_exc_vxc(&func, n, rho.data(), sigma.data(), zk.data(), vr.data(), vs.data());
        }
        else
        {
            xc_lda_exc_vxc(&func, n, rho.data(), zk.data(), vr.data());
        }
        for (int ir = 0; ir < n; ++ir)
        {
            potential[ir] += vr[ir];
            vsigma[ir] += vs[ir];
        }
        xc_func_end(&func);
    }
    if (!gga)
    {
        return;
    }

    std::vector<std::complex<double>> div_g(pw.npw);
    std::vector<std::complex<double>> flux_g(pw.npw);
    std::vector<double> flux_r(n);
    for (int axis = 0; axis < 3; ++axis)
    {
        for (int ir = 0; ir < n; ++ir)
        {
            flux_r[ir] = 2.0 * vsigma[ir] * gradient[axis][ir];
        }
        const double *flux_real = flux_r.data();
        std::complex<double> *flux_recip = flux_g.data();
        pw.real2recip(flux_real, flux_recip);
        for (int ig = 0; ig < pw.npw; ++ig)
        {
            const double g_axis = pw.tpiba * pw.gcar[ig][axis];
            div_g[ig] += std::complex<double>(0.0, g_axis) * flux_g[ig];
        }
    }
    std::vector<double> div_r(n);
    const std::complex<double> *div_recip = div_g.data();
    double *div_real = div_r.data();
    pw.recip2real(div_recip, div_real);
    for (int ir = 0; ir < n; ++ir)
    {
        potential[ir] -= div_r[ir];
    }
}

void check_fd(const std::vector<int> &functionals, int func_type, double eta)
{
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0 = gaussian_rho(pw);
    const bool gga = func_type == gga_type;
    const double real_only = 0.0;
    const std::vector<std::complex<double>> amplitude =
        gga ? cosine_drho(pw, real_only) : std::vector<std::complex<double>>(pw.nrxx, 1.0);
    const std::unique_ptr<XC_First_Order> kernel = make_xc_kernel(functionals, func_type, rho0, pw, {}, {});
    ASSERT_TRUE(kernel);
    std::vector<std::complex<double>> dvxc(pw.nrxx);
    ASSERT_TRUE(compute_dvxc(*kernel, pw, gamma_q, amplitude, dvxc));
    ASSERT_EQ(dvxc.size(), amplitude.size());

    std::vector<double> rho_p(pw.nrxx);
    std::vector<double> rho_m(pw.nrxx);
    for (int ir = 0; ir < pw.nrxx; ++ir)
    {
        rho_p[ir] = rho0[ir] + eta * amplitude[ir].real();
        rho_m[ir] = rho0[ir] - eta * amplitude[ir].real();
    }
    std::vector<double> v_p;
    std::vector<double> v_m;
    ASSERT_NO_FATAL_FAILURE(libxc_potential(pw, functionals, rho_p, gga, v_p));
    ASSERT_NO_FATAL_FAILURE(libxc_potential(pw, functionals, rho_m, gga, v_m));
    std::array<std::vector<double>, 3> grad;
    fft_gradient(pw, rho0, grad);
    double max_abs = 0.0;
    double max_err = 0.0;
    double l2_num = 0.0;
    double l2_den = 0.0;
    int n_checked = 0;
    for (int ir = 0; ir < pw.nrxx; ++ir)
    {
        // Keep the active region away from the low-density tail.
        const double grad2 = grad_norm2(grad, ir);
        const bool in_tail = rho0[ir] < 0.01 || grad2 < 1e-8;
        if (in_tail)
        {
            continue;
        }
        const double ref = ModuleBase::e2 * (v_p[ir] - v_m[ir]) / (2.0 * eta); // Ry
        const double err = ref - dvxc[ir].real();
        const double value = std::abs(ref);
        const double difference = std::abs(err);
        ASSERT_TRUE(std::isfinite(difference)) << "FFT slot " << ir;
        max_abs = std::max(max_abs, value);
        max_err = std::max(max_err, difference);
        l2_num += err * err;
        l2_den += ref * ref;
        ++n_checked;
    }
    EXPECT_GT(n_checked, pw.nrxx / 10);
    if (gga)
    {
        EXPECT_GT(max_abs, 1e-3);
        EXPECT_LT(std::sqrt(l2_num / l2_den), 1e-5);
    }
    else
    {
        EXPECT_GT(max_abs, 1.0);
        EXPECT_LT(max_err / max_abs, 1e-6);
    }
}

double max_difference(
    const std::vector<std::complex<double>> &dvxc_r, const std::vector<std::complex<double>> &reference)
{
    double error = 0.0;
    EXPECT_EQ(dvxc_r.size(), reference.size());
    const size_t n_grid = std::min(dvxc_r.size(), reference.size());
    for (size_t ir = 0; ir < n_grid; ++ir)
    {
        const std::complex<double> diff = dvxc_r[ir] - reference[ir];
        const double difference = std::abs(diff);
        EXPECT_TRUE(std::isfinite(difference)) << "FFT slot " << ir;
        error = std::max(error, difference);
    }
    return error;
}

// Uniform-density references in Ry, evaluated directly for each test component.
double uniform_fxc(int id)
{
    xc_func_type func;
    const int status = XC_Functional_Libxc::init_func_host(&func, id, XC_UNPOLARIZED);
    EXPECT_EQ(status, 0);
    if (status != 0)
    {
        return 0.0;
    }
    const size_t one_point = 1;
    double v2rho2 = 0.0;
    if (id == XC_LDA_C_PZ || id == XC_LDA_XC_KSDT)
    {
        if (id == XC_LDA_XC_KSDT)
        {
            const double theta = 0.007;
            xc_func_set_ext_params(&func, &theta);
        }
        xc_lda_fxc(&func, one_point, &rho_mean, &v2rho2);
    }
    else
    {
        const double sigma = 0.0;
        double v2rhosigma = 0.0;
        double v2sigma2 = 0.0;
        xc_gga_fxc(&func, one_point, &rho_mean, &sigma, &v2rho2, &v2rhosigma, &v2sigma2);
    }
    xc_func_end(&func);
    return ModuleBase::e2 * v2rho2;
}

void check_uniform(
    const std::unique_ptr<XC_First_Order> &kernel,
    const ModulePW::PW_Basis &pw,
    const std::vector<std::complex<double>> &amplitude,
    double k_rr,
    double tolerance)
{
    ASSERT_TRUE(kernel);
    std::vector<std::complex<double>> dvxc(pw.nrxx);
    ASSERT_TRUE(compute_dvxc(*kernel, pw, gamma_q, amplitude, dvxc));
    ASSERT_EQ(dvxc.size(), amplitude.size());
    std::vector<std::complex<double>> expected = amplitude;
    for (std::complex<double> &value : expected)
    {
        value *= k_rr;
    }
    const double error = max_difference(dvxc, expected);
    EXPECT_LT(error / std::abs(k_rr), tolerance);
}
} // namespace

TEST(DFPTXcAnalytic, LdaKernelMatchesVrhofiniteDifference) { check_fd(pz, lda_type, lda_eta); }

TEST(DFPTXcAnalytic, GgaQ0MatchesFieldPerturbationFiniteDifference) { check_fd(pbe, gga_type, gga_eta); }

TEST(DFPTXcAnalytic, CarrierTermAppearsAtFiniteQOnlyForGga)
{
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0 = gaussian_rho(pw);
    const std::vector<std::complex<double>> drho_r = cosine_drho(pw, imag_ratio);
    const std::unique_ptr<XC_First_Order> gga = make_xc_kernel(pbe, gga_type, rho0, pw, {}, {});
    ASSERT_TRUE(gga);
    const ModuleBase::Vector3<double> qx(0.25, 0.0, 0.0);
    std::vector<std::complex<double>> dvxc_gga_q0(pw.nrxx);
    std::vector<std::complex<double>> dvxc_gga_q(pw.nrxx);
    ASSERT_TRUE(compute_dvxc(*gga, pw, gamma_q, drho_r, dvxc_gga_q0));
    ASSERT_TRUE(compute_dvxc(*gga, pw, qx, drho_r, dvxc_gga_q));
    ASSERT_EQ(dvxc_gga_q.size(), drho_r.size());
    ASSERT_EQ(dvxc_gga_q0.size(), drho_r.size());
    const double diff = max_difference(dvxc_gga_q, dvxc_gga_q0);
    const std::vector<std::complex<double>> zero(pw.nrxx);
    const double scale = max_difference(dvxc_gga_q0, zero);
    EXPECT_GT(diff / scale, 1.0e-3);

    const std::unique_ptr<XC_First_Order> lda = make_xc_kernel(pz, lda_type, rho0, pw, {}, {});
    ASSERT_TRUE(lda);
    EXPECT_TRUE(lda->grho_r.empty());
    EXPECT_TRUE(lda->k_s.empty() && lda->k_sr.empty() && lda->k_ss.empty());
    std::vector<std::complex<double>> dvxc_lda_q0(pw.nrxx);
    std::vector<std::complex<double>> dvxc_lda_q(pw.nrxx);
    ASSERT_TRUE(compute_dvxc(*lda, pw, gamma_q, drho_r, dvxc_lda_q0));
    ASSERT_TRUE(compute_dvxc(*lda, pw, qx, drho_r, dvxc_lda_q));
    ASSERT_EQ(dvxc_lda_q0.size(), drho_r.size());
    EXPECT_EQ(dvxc_lda_q0, dvxc_lda_q);
}

TEST(DFPTXcAnalytic, UniformDensityKeepsLocalGgaResponse)
{
    // At zero gradient the local GGA kernel must remain nonzero.
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0(pw.nrxx, rho_mean);
    const std::vector<std::complex<double>> drho_r = cosine_drho(pw, imag_ratio);
    const std::unique_ptr<XC_First_Order> kernel = make_xc_kernel(pbe, gga_type, rho0, pw, {}, {});
    const double k_rr = uniform_fxc(XC_GGA_X_PBE) + uniform_fxc(XC_GGA_C_PBE);
    ASSERT_GT(std::abs(k_rr), 1.0e-3);
    check_uniform(kernel, pw, drho_r, k_rr, 1e-10);
}

TEST(DFPTXcAnalytic, ResponseBasisRetainsHarmonicsOutsideTheGroundStateSphere)
{
    const int side = 16;
    const double ecut_ry = 2.0;
    ModulePW::PW_Basis ground;
    ground.initgrids(lat0, cubic, side, side, side);
    setup_fft(ground, ecut_ry);
    ModulePW::PW_Basis response;
    const bool full_pw = true;
    const int grid_parity = 0;
    response.setfullpw(full_pw, grid_parity);
    response.initgrids(lat0, cubic, side, side, side);
    setup_fft(response, ecut_ry);
    ASSERT_GT(response.npw, ground.npw);
    std::vector<double> rho0(ground.nrxx);
    std::vector<std::complex<double>> amplitude(ground.nrxx);
    for (int ir = 0; ir < ground.nrxx; ++ir)
    {
        const int x = ir / ground.nz / ground.ny;
        const double angle = ModuleBase::TWO_PI * x / ground.nx;
        const double phase = 6.0 * angle;
        rho0[ir] = 0.15 + 0.02 * std::cos(angle);
        amplitude[ir] = std::polar(0.01, phase);
    }
    // The GS density has only G=0,+-1, so its kernel fields are the
    // same in either basis. The G=6 response is outside the GS sphere.
    const std::unique_ptr<XC_First_Order> kernel = make_xc_kernel(pbe, gga_type, rho0, ground, {}, {});
    const std::unique_ptr<XC_First_Order> full_kernel = make_xc_kernel(pbe, gga_type, rho0, response, {}, {});
    ASSERT_TRUE(kernel);
    ASSERT_TRUE(full_kernel);
    const ModuleBase::Vector3<double> q(0.17, 0.11, 0.03);
    std::vector<std::complex<double>> actual(ground.nrxx);
    std::vector<std::complex<double>> expected(ground.nrxx);
    std::vector<std::complex<double>> truncated(ground.nrxx);
    ASSERT_TRUE(compute_dvxc(*kernel, response, q, amplitude, actual));
    ASSERT_TRUE(compute_dvxc(*full_kernel, response, q, amplitude, expected));
    ASSERT_TRUE(compute_dvxc(*kernel, ground, q, amplitude, truncated));
    ASSERT_EQ(actual.size(), amplitude.size());
    EXPECT_LT(max_difference(actual, expected), 1e-10);
    EXPECT_GT(max_difference(actual, truncated), 1e-5);
}

TEST(DFPTXcAnalytic, ConfiguredExtParamsDifferentiateTheConfiguredFunctional)
{
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0(pw.nrxx, rho_mean);
    const std::vector<int> func_id = {XC_LDA_XC_KSDT};
    const std::vector<std::vector<double>> ext_params = {{0.007}};
    const std::vector<double> weights = {1.0};
    const std::unique_ptr<XC_First_Order> kernel = make_xc_kernel(func_id, lda_type, rho0, pw, ext_params, weights);

    const std::vector<std::complex<double>> drho_r(pw.nrxx, 0.05);

    const double k_rr = uniform_fxc(XC_LDA_XC_KSDT);
    ASSERT_GT(std::abs(k_rr), 1.0e-6);
    check_uniform(kernel, pw, drho_r, k_rr, 1e-12);
}

TEST(DFPTXcAnalytic, SignedComponentWeightsEnterEveryKernelField)
{
    // Check the signed weighted sum of local derivatives at uniform density.
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0(pw.nrxx, rho_mean);
    const std::vector<int> func_id = {XC_GGA_X_PBE, XC_LDA_C_PZ};
    const std::vector<std::vector<double>> ext_params = {{}, {}};
    const std::vector<double> weights = {-2.0, 3.0};
    const std::unique_ptr<XC_First_Order> kernel = make_xc_kernel(func_id, gga_type, rho0, pw, ext_params, weights);
    const std::vector<std::complex<double>> drho_r(pw.nrxx, 0.05);
    const double k_rr = -2.0 * uniform_fxc(XC_GGA_X_PBE) + 3.0 * uniform_fxc(XC_LDA_C_PZ);
    ASSERT_GT(std::abs(k_rr), 1.0e-6);
    check_uniform(kernel, pw, drho_r, k_rr, 1e-12);

    // Only PBE exchange contributes to the gradient terms of this mixture.
    const std::vector<double> rho_r = gaussian_rho(pw);
    const std::vector<int> exchange = {XC_GGA_X_PBE};
    const std::unique_ptr<XC_First_Order> pbe_x = make_xc_kernel(exchange, gga_type, rho_r, pw, {}, {});
    const std::unique_ptr<XC_First_Order> mixed = make_xc_kernel(func_id, gga_type, rho_r, pw, ext_params, weights);
    ASSERT_TRUE(pbe_x);
    ASSERT_TRUE(mixed);
    ASSERT_TRUE(ModuleDFPT::valid_xc_kernel(*pbe_x, pw));
    ASSERT_TRUE(ModuleDFPT::valid_xc_kernel(*mixed, pw));
    for (int ir = 0; ir < pw.nrxx; ++ir)
    {
        EXPECT_DOUBLE_EQ(-2.0 * pbe_x->k_sr[ir], mixed->k_sr[ir]);
        EXPECT_DOUBLE_EQ(-2.0 * pbe_x->k_ss[ir], mixed->k_ss[ir]);
        EXPECT_DOUBLE_EQ(-2.0 * pbe_x->k_s[ir], mixed->k_s[ir]);
    }

    // Neutral parameters must reproduce the default kernel bit for bit.
    const std::vector<double> unit_weights = {1.0, 1.0};
    const std::unique_ptr<XC_First_Order> plain = make_xc_kernel(pbe, gga_type, rho_r, pw, {}, {});
    const std::unique_ptr<XC_First_Order> configured =
        make_xc_kernel(pbe, gga_type, rho_r, pw, ext_params, unit_weights);
    ASSERT_TRUE(plain);
    ASSERT_TRUE(configured);
    const std::vector<std::complex<double>> drho_cos = cosine_drho(pw, imag_ratio);
    std::vector<std::complex<double>> dvxc_plain(pw.nrxx);
    std::vector<std::complex<double>> dvxc_config(pw.nrxx);
    ASSERT_TRUE(compute_dvxc(*plain, pw, gamma_q, drho_cos, dvxc_plain));
    ASSERT_TRUE(compute_dvxc(*configured, pw, gamma_q, drho_cos, dvxc_config));
    ASSERT_EQ(dvxc_plain.size(), drho_cos.size());
    EXPECT_EQ(dvxc_plain, dvxc_config);
}

TEST(DFPTXcAnalytic, InvalidComponents)
{
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0(pw.nrxx, rho_mean);
    const std::vector<int> mgga = {XC_LDA_X, XC_MGGA_X_TPSS};
    EXPECT_FALSE(make_xc_kernel(mgga, gga_type, rho0, pw, {}, {}));
    EXPECT_FALSE(make_xc_kernel(pbe, lda_type, rho0, pw, {}, {}));
    const std::vector<int> ksdt = {XC_LDA_XC_KSDT};
    const std::vector<std::vector<double>> bad_params = {{0.007, 0.007}};
    const std::vector<double> weight = {1.0};
    EXPECT_FALSE(make_xc_kernel(ksdt, lda_type, rho0, pw, bad_params, weight));
    const std::vector<std::vector<double>> default_params = {{}, {}};
    EXPECT_FALSE(make_xc_kernel(pbe, gga_type, rho0, pw, default_params, weight));
    const std::vector<double> no_density;
    EXPECT_FALSE(make_xc_kernel(pbe, gga_type, no_density, pw, {}, {}));
}

#endif // __LIBXC
