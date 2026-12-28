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
#include <vector>

namespace
{
using ComplexField = std::vector<std::complex<double>>;
using Gradient = std::array<std::vector<double>, 3>;
using Kernel = ModuleDFPT::XC_First_Order_Analytic;

const std::vector<int> pbe = {XC_GGA_X_PBE, XC_GGA_C_PBE};

constexpr double lat0 = 1.8897261255; // bohr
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
std::vector<double> gaussian_rho(const ModulePW::PW_Basis &pw, double peak_rho)
{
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
ComplexField cosine_drho(const ModulePW::PW_Basis &pw, const double imag_fraction)
{
    ComplexField field(pw.nrxx);
    for (int ir = 0; ir < pw.nrxx; ++ir)
    {
        const double x = ModuleBase::TWO_PI * (ir / pw.nz / pw.ny) / pw.nx;
        const double y = ModuleBase::TWO_PI * (ir / pw.nz % pw.ny) / pw.ny;
        const double amplitude = 0.02 * (std::cos(x) + 0.5 * std::cos(y) + 0.3 * std::cos(x + y) * std::cos(2.0 * x));
        const double imaginary = imag_fraction * amplitude;
        field[ir] = std::complex<double>(amplitude, imaginary);
    }
    return field;
}

// The derivatives of real fields use physical wave vectors in bohr^-1.
void fft_gradient(const ModulePW::PW_Basis &pw, const std::vector<double> &rho_r, Gradient &grad_r)
{
    ComplexField rho_g(pw.npw);
    pw.real2recip(rho_r.data(), rho_g.data());
    ComplexField grad_g(pw.npw);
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

void fft_divergence(const ModulePW::PW_Basis &pw, const Gradient &flux_r, std::vector<double> &div_r)
{
    ComplexField div_g(pw.npw);
    ComplexField flux_g(pw.npw);
    for (int axis = 0; axis < 3; ++axis)
    {
        pw.real2recip(flux_r[axis].data(), flux_g.data());
        for (int ig = 0; ig < pw.npw; ++ig)
        {
            const double g_axis = pw.tpiba * pw.gcar[ig][axis];
            div_g[ig] += std::complex<double>(0.0, g_axis) * flux_g[ig];
        }
    }
    div_r.resize(pw.nrxx);
    pw.recip2real(div_g.data(), div_r.data());
}

double grad_norm2(const Gradient &gradient, int ir)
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
    Gradient gradient;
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
    if (gga)
    {
        for (std::vector<double> &component : gradient)
        {
            for (int ir = 0; ir < n; ++ir)
            {
                component[ir] *= 2.0 * vsigma[ir];
            }
        }
        std::vector<double> div;
        fft_divergence(pw, gradient, div);
        for (int ir = 0; ir < n; ++ir)
        {
            potential[ir] -= div[ir];
        }
    }
}

void check_finite_difference(const std::vector<int> &functionals, bool gga, double eta)
{
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0 = gaussian_rho(pw, 0.3);
    const ComplexField amplitude = gga ? cosine_drho(pw, 0.0) : ComplexField(pw.nrxx, 1.0);
    const int type = gga ? 2 : 1;
    Kernel kernel(functionals, type, rho0, &pw);
    const ModuleBase::Vector3<double> gamma(0.0, 0.0, 0.0);
    kernel.set_context(gamma);
    ComplexField dvxc;
    kernel.compute_dvxc(pw, amplitude, dvxc);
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
    Gradient grad;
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
        const double ref = 2.0 * (v_p[ir] - v_m[ir]) / (2.0 * eta); // Ry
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

double max_difference(const ComplexField &dvxc_r, const ComplexField &reference)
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

void check_uniform(
    const Kernel &kernel,
    const ModulePW::PW_Basis &pw,
    const ComplexField &amplitude,
    double k_rr,
    double tolerance)
{
    ComplexField dvxc;
    kernel.compute_dvxc(pw, amplitude, dvxc);
    ASSERT_EQ(dvxc.size(), amplitude.size());
    ComplexField expected = amplitude;
    for (std::complex<double> &value : expected)
    {
        value *= k_rr;
    }
    const double error = max_difference(dvxc, expected);
    EXPECT_LT(error / std::abs(k_rr), tolerance);
}
} // namespace

TEST(DFPTXcAnalytic, LdaKernelMatchesVrhofiniteDifference)
{
    const std::vector<int> ids = {XC_LDA_X, XC_LDA_C_PZ};
    check_finite_difference(ids, false, 1.0e-5);
}

TEST(DFPTXcAnalytic, GgaQ0MatchesFieldPerturbationFiniteDifference) { check_finite_difference(pbe, true, 2.0e-6); }

TEST(DFPTXcAnalytic, CarrierTermAppearsAtFiniteQOnlyForGga)
{
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0 = gaussian_rho(pw, 0.3);
    const ComplexField drho_r = cosine_drho(pw, 0.3);
    Kernel gga(pbe, 2, rho0, &pw);
    const ModuleBase::Vector3<double> q0(0.0, 0.0, 0.0);
    gga.set_context(q0);
    ComplexField dvxc_gga_q0;
    gga.compute_dvxc(pw, drho_r, dvxc_gga_q0);
    const ModuleBase::Vector3<double> qx(0.25, 0.0, 0.0);
    gga.set_context(qx);
    ComplexField dvxc_gga_q;
    gga.compute_dvxc(pw, drho_r, dvxc_gga_q);
    ASSERT_EQ(dvxc_gga_q.size(), drho_r.size());
    ASSERT_EQ(dvxc_gga_q0.size(), drho_r.size());
    const double diff = max_difference(dvxc_gga_q, dvxc_gga_q0);
    const ComplexField zero(pw.nrxx);
    const double scale = max_difference(dvxc_gga_q0, zero);
    EXPECT_GT(diff / scale, 1.0e-3);

    const std::vector<int> lda_id = {XC_LDA_X, XC_LDA_C_PZ};
    Kernel lda(lda_id, 1, rho0, &pw);
    lda.set_context(q0);
    ComplexField dvxc_lda_q0;
    lda.compute_dvxc(pw, drho_r, dvxc_lda_q0);
    lda.set_context(qx);
    ComplexField dvxc_lda_q;
    lda.compute_dvxc(pw, drho_r, dvxc_lda_q);
    ASSERT_EQ(dvxc_lda_q0.size(), drho_r.size());
    EXPECT_EQ(dvxc_lda_q0, dvxc_lda_q);
}

TEST(DFPTXcAnalytic, UniformDensityKeepsLocalGgaResponse)
{
    // At zero gradient the local GGA kernel must remain nonzero.
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0(pw.nrxx, 0.1);
    const ComplexField drho_r = cosine_drho(pw, 0.3);
    Kernel kernel(pbe, 2, rho0, &pw);
    const ModuleBase::Vector3<double> gamma(0.0, 0.0, 0.0);
    kernel.set_context(gamma);

    // expected local kernel: sum over functional components, Ha -> Ry (x2)
    double k_rr = 0.0;
    for (int id : pbe)
    {
        xc_func_type func;
        ASSERT_EQ(XC_Functional_Libxc::init_func_host(&func, id, XC_UNPOLARIZED), 0);
        double rho = 0.1;
        double sig = 0.0;
        double v2rho2 = 0.0;
        double v2rhosigma = 0.0;
        double v2sigma2 = 0.0;
        xc_gga_fxc(&func, 1, &rho, &sig, &v2rho2, &v2rhosigma, &v2sigma2);
        k_rr += 2.0 * v2rho2;
        xc_func_end(&func);
    }
    ASSERT_GT(std::abs(k_rr), 1.0e-3); // a vanishing local kernel is the bug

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
    ComplexField amplitude(ground.nrxx);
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
    Kernel kernel(pbe, 2, rho0, &ground);
    Kernel full_kernel(pbe, 2, rho0, &response);
    const ModuleBase::Vector3<double> q(0.17, 0.11, 0.03);
    kernel.set_context(q);
    full_kernel.set_context(q);
    ComplexField actual;
    ComplexField expected;
    ComplexField truncated;
    kernel.compute_dvxc(response, amplitude, actual);
    full_kernel.compute_dvxc(response, amplitude, expected);
    kernel.compute_dvxc(ground, amplitude, truncated);
    ASSERT_EQ(actual.size(), amplitude.size());
    EXPECT_LT(max_difference(actual, expected), 1e-10);
    EXPECT_GT(max_difference(actual, truncated), 1e-5);
}

TEST(DFPTXcAnalytic, ConfiguredExtParamsDifferentiateTheConfiguredFunctional)
{
    // Compare the configured LDA kernel to libxc at theta = 0.007.
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0(pw.nrxx, 0.1);
    const std::vector<int> func_id = {XC_LDA_XC_KSDT};
    const std::vector<std::vector<double>> ext_params = {{0.007}};
    const std::vector<double> weights = {1.0};
    Kernel kernel(func_id, 1, rho0, &pw, ext_params, weights);

    const ComplexField drho_r(pw.nrxx, 0.05);

    xc_func_type func;
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&func, XC_LDA_XC_KSDT, XC_UNPOLARIZED), 0);
    const double theta = 0.007;
    xc_func_set_ext_params(&func, &theta);
    double rho = 0.1;
    double v2rho2 = 0.0;
    xc_lda_fxc(&func, 1, &rho, &v2rho2);
    xc_func_end(&func);
    const double k_rr = 2.0 * v2rho2;

    ASSERT_GT(std::abs(k_rr), 1.0e-6);
    check_uniform(kernel, pw, drho_r, k_rr, 1e-12);
}

TEST(DFPTXcAnalytic, SignedComponentWeightsEnterEveryKernelField)
{
    // Check the signed weighted sum of local derivatives at uniform density.
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0(pw.nrxx, 0.1);
    const std::vector<int> func_id = {XC_GGA_X_PBE, XC_LDA_C_PZ};
    const std::vector<std::vector<double>> ext_params = {{}, {}};
    const std::vector<double> weights = {-2.0, 3.0};
    Kernel kernel(func_id, 2, rho0, &pw, ext_params, weights);

    const ComplexField drho_r(pw.nrxx, 0.05);

    double k_rr = 0.0;
    const double weights_ref[] = {-2.0, 3.0};
    const int ids_ref[] = {XC_GGA_X_PBE, XC_LDA_C_PZ};
    for (int i = 0; i < 2; ++i)
    {
        xc_func_type func;
        ASSERT_EQ(XC_Functional_Libxc::init_func_host(&func, ids_ref[i], XC_UNPOLARIZED), 0);
        double rho = 0.1;
        double v2rho2 = 0.0;
        if (ids_ref[i] == XC_GGA_X_PBE)
        {
            double sig = 0.0;
            double v2rhosigma = 0.0;
            double v2sigma2 = 0.0;
            xc_gga_fxc(&func, 1, &rho, &sig, &v2rho2, &v2rhosigma, &v2sigma2);
        }
        else
        {
            xc_lda_fxc(&func, 1, &rho, &v2rho2);
        }
        k_rr += weights_ref[i] * 2.0 * v2rho2;
        xc_func_end(&func);
    }
    ASSERT_GT(std::abs(k_rr), 1.0e-6);
    check_uniform(kernel, pw, drho_r, k_rr, 1e-12);

    // configured ctor with neutral configuration must reproduce the
    // plain ctor bit-for-bit
    const std::vector<double> rho_r = gaussian_rho(pw, 0.3);
    const std::vector<std::vector<double>> no_params = {{}, {}};
    const std::vector<double> unit_weights = {1.0, 1.0};
    Kernel plain(pbe, 2, rho_r, &pw);
    Kernel configured(pbe, 2, rho_r, &pw, no_params, unit_weights);
    const ModuleBase::Vector3<double> q0(0.0, 0.0, 0.0);
    plain.set_context(q0);
    configured.set_context(q0);
    const ComplexField drho_cos = cosine_drho(pw, 0.3);
    ComplexField dvxc_plain;
    ComplexField dvxc_config;
    plain.compute_dvxc(pw, drho_cos, dvxc_plain);
    configured.compute_dvxc(pw, drho_cos, dvxc_config);
    ASSERT_EQ(dvxc_plain.size(), drho_cos.size());
    EXPECT_EQ(dvxc_plain, dvxc_config);
}

#endif // __LIBXC
