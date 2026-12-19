#include <gtest/gtest.h>

#ifdef __LIBXC

#include "source_pw/module_dfpt/dfpt_xc_analytic.h"

#include "source_base/constants.h"
#include "source_basis/module_pw/pw_basis.h"

#include "source_hamilt/module_xc/libxc_host.h"
#include <xc_funcs.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace
{
using ComplexField = std::vector<std::complex<double>>;
using Gradient = std::vector<std::vector<double>>;
using Kernel = ModuleDFPT::XC_First_Order_Analytic;

const std::vector<int> pbe = {XC_GGA_X_PBE, XC_GGA_C_PBE};

void make_basis(ModulePW::PW_Basis &pw)
{
    const double lat0 = 1.8897261255;
    const double ecut = 20.0;
    const ModuleBase::Matrix3 latvec(6, 0, 0, 0, 6, 0, 0, 0, 6);
    pw.initgrids(lat0, latvec, ecut);
    pw.initparameters(false, ecut);
    pw.fft_bundle.initfftmode(0);
    pw.setuptransform();
    pw.collect_local_pw();
}

// smooth positive density: gaussian bump at the cell center
std::vector<double> gaussian_rho(const ModulePW::PW_Basis &pw, const double amp)
{
    std::vector<double> rho(pw.nrxx, 0.0);
    for (int ix = 0; ix < pw.nx; ++ix)
    {
        for (int iy = 0; iy < pw.ny; ++iy)
        {
            for (int iz = 0; iz < pw.nz; ++iz)
            {
                const int ir = (ix * pw.ny + iy) * pw.nz + iz;
                const double x = static_cast<double>(ix) / pw.nx - 0.5;
                const double y = static_cast<double>(iy) / pw.ny - 0.5;
                const double z = static_cast<double>(iz) / pw.nz - 0.5;
                rho[ir] = amp * std::exp(-(x * x + y * y + z * z) / 0.08);
            }
        }
    }
    return rho;
}

// Smooth amplitude with nonzero gradients in two directions.
ComplexField cosine_amplitude(const ModulePW::PW_Basis &pw, const double imaginary_fraction)
{
    ComplexField field(pw.nrxx);
    for (int ir = 0; ir < pw.nrxx; ++ir)
    {
        const double x = ModuleBase::TWO_PI * (ir / pw.nz / pw.ny) / pw.nx;
        const double y = ModuleBase::TWO_PI * (ir / pw.nz % pw.ny) / pw.ny;
        const double amplitude = 0.02 * (std::cos(x) + 0.5 * std::cos(y) + 0.3 * std::cos(x + y) * std::cos(2.0 * x));
        const double imaginary = imaginary_fraction * amplitude;
        field[ir] = std::complex<double>(amplitude, imaginary);
    }
    return field;
}

// FFT gradient of a real field on the rho grid (physical units: pw gcar is
// dimensionless, the physical wavevector is tpiba * gcar)
void fft_gradient(const ModulePW::PW_Basis &pw, const std::vector<double> &f, std::vector<std::vector<double>> &grad)
{
    const int npw = pw.npw;
    std::vector<std::complex<double>> f_g(npw);
    pw.real2recip(f.data(), f_g.data());
    grad.assign(3, std::vector<double>(pw.nrxx, 0.0));
    std::vector<std::complex<double>> g_g(npw);
    for (int ipol = 0; ipol < 3; ++ipol)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            g_g[ig] = std::complex<double>(0.0, pw.tpiba * pw.gcar[ig][ipol]) * f_g[ig];
        }
        std::vector<std::complex<double>> g_r(pw.nrxx);
        pw.recip2real(g_g.data(), g_r.data());
        for (int ir = 0; ir < pw.nrxx; ++ir)
        {
            grad[ipol][ir] = g_r[ir].real();
        }
    }
}

// divergence of a real vector field on the rho grid (physical units)
void fft_divergence(const ModulePW::PW_Basis &pw, const std::vector<std::vector<double>> &h, std::vector<double> &div)
{
    const int npw = pw.npw;
    std::vector<std::complex<double>> dh_g(npw, std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> h_g(npw);
    for (int ipol = 0; ipol < 3; ++ipol)
    {
        pw.real2recip(h[ipol].data(), h_g.data());
        for (int ig = 0; ig < npw; ++ig)
        {
            dh_g[ig] += std::complex<double>(0.0, pw.tpiba * pw.gcar[ig][ipol]) * h_g[ig];
        }
    }
    div.resize(pw.nrxx);
    std::vector<std::complex<double>> dh_r(pw.nrxx);
    pw.recip2real(dh_g.data(), dh_r.data());
    for (int ir = 0; ir < pw.nrxx; ++ir)
    {
        div[ir] = dh_r[ir].real();
    }
}

double gradient_squared(const Gradient &gradient, int ir)
{
    double sum = 0.0;
    for (int i = 0; i < 3; ++i)
    {
        sum += gradient[i][ir] * gradient[i][ir];
    }
    return sum;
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
            sigma[ir] = gradient_squared(gradient, ir);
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
    const ComplexField amplitude = gga ? cosine_amplitude(pw, 0.0) : ComplexField(pw.nrxx, 1.0);
    const int type = gga ? 2 : 1;
    Kernel kernel(functionals, type, rho0, &pw);
    const ModuleBase::Vector3<double> gamma(0.0, 0.0, 0.0);
    kernel.set_context(gamma);
    ComplexField dvxc;
    kernel.compute_dvxc(pw, amplitude, dvxc);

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
        if (rho0[ir] < 0.01 || gradient_squared(grad, ir) < 1e-8)
        {
            continue;
        }
        const double ref = 2.0 * (v_p[ir] - v_m[ir]) / (2.0 * eta); // Ry
        const double err = ref - dvxc[ir].real();
        const double value = std::abs(ref);
        const double difference = std::abs(err);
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

double max_difference(const ComplexField &a, const ComplexField &b)
{
    double error = 0.0;
    for (size_t i = 0; i < a.size(); ++i)
    {
        const double difference = std::abs(a[i] - b.at(i));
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
    const ComplexField a = cosine_amplitude(pw, 0.3);
    Kernel gga(pbe, 2, rho0, &pw);
    const ModuleBase::Vector3<double> q0(0.0, 0.0, 0.0);
    gga.set_context(q0);
    ComplexField d0;
    gga.compute_dvxc(pw, a, d0);
    const ModuleBase::Vector3<double> qx(0.25, 0.0, 0.0);
    gga.set_context(qx);
    ComplexField dq;
    gga.compute_dvxc(pw, a, dq);
    ASSERT_EQ(dq.size(), a.size());
    ASSERT_EQ(d0.size(), a.size());
    const double diff = max_difference(dq, d0);
    const ComplexField zero(pw.nrxx);
    const double scale = max_difference(d0, zero);
    EXPECT_GT(diff / scale, 1.0e-3);

    const std::vector<int> lda_id = {XC_LDA_X, XC_LDA_C_PZ};
    Kernel lda(lda_id, 1, rho0, &pw);
    lda.set_context(q0);
    ComplexField l0;
    lda.compute_dvxc(pw, a, l0);
    lda.set_context(qx);
    ComplexField lq;
    lda.compute_dvxc(pw, a, lq);
    ASSERT_EQ(l0.size(), a.size());
    EXPECT_EQ(l0, lq);
}

TEST(DFPTXcAnalytic, UniformDensityKeepsLocalGgaResponse)
{
    // At zero gradient the local GGA kernel must remain nonzero.
    ModulePW::PW_Basis pw;
    make_basis(pw);
    const std::vector<double> rho0(pw.nrxx, 0.1);
    const ComplexField a = cosine_amplitude(pw, 0.3);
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

    check_uniform(kernel, pw, a, k_rr, 1e-10);
}

TEST(DFPTXcAnalytic, ResponseBasisRetainsHarmonicsOutsideTheGroundStateSphere)
{
    const double lat0 = 1.8897261255;
    const ModuleBase::Matrix3 lattice(6, 0, 0, 0, 6, 0, 0, 0, 6);
    ModulePW::PW_Basis ground;
    ground.initgrids(lat0, lattice, 16, 16, 16);
    ground.initparameters(false, 2.0);
    ground.fft_bundle.initfftmode(0);
    ground.setuptransform();
    ground.collect_local_pw();
    ModulePW::PW_Basis response;
    response.setfullpw(true, 0);
    response.initgrids(lat0, lattice, 16, 16, 16);
    response.initparameters(false, 2.0);
    response.fft_bundle.initfftmode(0);
    response.setuptransform();
    response.collect_local_pw();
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

    const ComplexField a(pw.nrxx, 0.05);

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
    check_uniform(kernel, pw, a, k_rr, 1e-12);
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

    const ComplexField a(pw.nrxx, 0.05);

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
    check_uniform(kernel, pw, a, k_rr, 1e-12);

    // configured ctor with neutral configuration must reproduce the
    // plain ctor bit-for-bit
    const std::vector<double> rho_g = gaussian_rho(pw, 0.3);
    const std::vector<std::vector<double>> no_params = {{}, {}};
    const std::vector<double> unit_weights = {1.0, 1.0};
    Kernel plain(pbe, 2, rho_g, &pw);
    Kernel configured(pbe, 2, rho_g, &pw, no_params, unit_weights);
    const ModuleBase::Vector3<double> q0(0.0, 0.0, 0.0);
    plain.set_context(q0);
    configured.set_context(q0);
    const ComplexField aa = cosine_amplitude(pw, 0.3);
    ComplexField d_plain;
    ComplexField d_conf;
    plain.compute_dvxc(pw, aa, d_plain);
    configured.compute_dvxc(pw, aa, d_conf);
    ASSERT_EQ(d_plain.size(), aa.size());
    EXPECT_EQ(d_plain, d_conf);
}

#endif // __LIBXC
