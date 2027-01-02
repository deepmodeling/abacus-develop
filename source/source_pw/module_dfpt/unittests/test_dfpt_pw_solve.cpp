#include "dfpt_test_tool.h"
#include "source_base/constants.h"
#include "source_pw/module_dfpt/dfpt_pw_impl.h"

#include <cmath>
#include <iostream>
#include <limits>

namespace ModuleDFPT
{
namespace
{
const int gamma_q = 0;
const int first_k = 0;
const int occupied = 0;
} // namespace

TEST_F(DFPTResponseTest, DisplacementConvergesAndCachesAResponse)
{
    const DFPT_PW::ResponseResult result = impl().solve_displacement(0, 0, 0);
    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_LT(result.residual, 1e-6);
    EXPECT_FALSE(data().get_vsc_r(0, 0).empty());
    EXPECT_FALSE(data().get_dpsi_disp(0, 0).empty());
    const int unoccupied = 1;
    EXPECT_TRUE(data().get_dpsi(gamma_q, first_k, unoccupied).empty());
}

TEST_F(DFPTResponseTest, JointDisplacementPassConvergesThroughTheRealDispatch)
{
    prepare_joint_response();
    testing::internal::CaptureStdout();
    const DFPT_PW::ResponseResult result = run_gamma_disp();
    const std::string trace = testing::internal::GetCapturedStdout();
    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_NE(trace.find("DFPT displacement orbit iter=1 residual="), std::string::npos);
    EXPECT_LT(result.residual, 1e-6);
    EXPECT_TRUE(data().get_converged(0, 0));
}

TEST_F(DFPTResponseTest, JointDisplacementPassRejectsOuterBudgetExhaustion)
{
    prepare_joint_response();
    const int one_step = 1;
    data().set_max_iter(one_step);
    const DFPT_PW::ResponseResult result = run_gamma_disp();
    expect_failure(result, "joint response did not converge");
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_TRUE(data().get_vsc_r(0, 0).empty());
}

TEST_F(DFPTResponseTest, JointDisplacementPassRejectsInnerFailure)
{
    prepare_joint_response();
    driver_.set_lin_max_iter(1);
    const DFPT_PW::ResponseResult result = run_gamma_disp();
    expect_failure(result, "stage=displacement_inner");
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_TRUE(data().get_vsc_r(0, 0).empty());
    EXPECT_TRUE(data().get_dpsi(gamma_q, first_k, occupied).empty());
}

TEST_F(DFPTResponseTest, DisplacementRejectsInnerFailureEvenWithALooseOuterThreshold)
{
    driver_.set_lin_max_iter(1);
    const int npw_k = wfc_.npwk[first_k];
    const std::vector<std::complex<double>> prev_dpsi(npw_k, {0.25, -0.5});
    data().set_dpsi(gamma_q, first_k, occupied, prev_dpsi);
    driver_.set_conv_thr(2.0);
    const DFPT_PW::ResponseResult result = impl().solve_displacement(0, 0, 0);
    expect_failure(result, "stage=displacement_inner");
    EXPECT_EQ(data().get_dpsi(gamma_q, first_k, occupied), prev_dpsi);
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_TRUE(data().get_vsc_r(0, 0).empty());
}

TEST_F(DFPTResponseTest, DisplacementRejectsOuterBudgetExhaustion)
{
    driver_.set_max_iter(1);
    const DFPT_PW::ResponseResult result = impl().solve_displacement(0, 0, 0);
    expect_failure(result, "stage=displacement q_index=0");
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_TRUE(data().get_vsc_r(0, 0).empty());
}

TEST_F(DFPTResponseTest, ScreeningSeparatesValenceAndCore)
{
    // G = 0 at finite q gives a constant periodic amplitude with nonzero Hartree response.
    const int iq = 1;
    const int fixed_ions = -1;
    const int atom = 0;
    const int g0 = rho_.ig_gge0;
    ASSERT_GE(g0, 0);
    const ModuleBase::Vector3<double> q_cart = data().get_qvec(iq) * cell_.G;
    const double q2 = cell_.tpiba2 * q_cart.norm2();
    ASSERT_GT(q2, 0.0);
    std::vector<std::complex<double>> drho_g(rho_.npw);
    std::vector<std::complex<double>> drhoc_g(rho_.npw);
    drho_g[g0] = {0.0125, -0.021};
    drhoc_g[g0] = {-0.004, 0.009};
    cell_.atoms[atom].ncpp.nlcc = true;
    data().set_drhoc_g(iq, drhoc_g);

    DFPT_PW::Impl &solver = impl();
    std::vector<std::complex<double>> hartree_r;
    std::vector<std::complex<double>> val_r;
    std::vector<std::complex<double>> disp_r;
    const DFPT_PW::ResponseResult hartree = solver.assemble_v_sc(iq, atom, q_cart, drho_g, hartree_r);
    ASSERT_TRUE(hartree.ok) << hartree.message;
    const double k_rr = -0.45;
    xc_kernel_.k_rr.assign(rho_.nrxx, k_rr);
    const DFPT_PW::ResponseResult valence = solver.assemble_v_sc(iq, fixed_ions, q_cart, drho_g, val_r);
    const DFPT_PW::ResponseResult displaced = solver.assemble_v_sc(iq, atom, q_cart, drho_g, disp_r);
    ASSERT_TRUE(valence.ok) << valence.message;
    ASSERT_TRUE(displaced.ok) << displaced.message;
    const std::size_t nrxx = static_cast<std::size_t>(rho_.nrxx);
    ASSERT_EQ(hartree_r.size(), nrxx);
    ASSERT_EQ(val_r.size(), nrxx);
    ASSERT_EQ(disp_r.size(), nrxx);
    const std::complex<double> dv_ha = ModuleBase::e2 * ModuleBase::FOUR_PI * drho_g[g0] / q2;
    const std::complex<double> dv_val = dv_ha + k_rr * drho_g[g0];
    const std::complex<double> dv_disp = dv_val + k_rr * drhoc_g[g0];
    const double tol_ry = 1.0e-12;
    for (int ir = 0; ir < rho_.nrxx; ++ir)
    {
        const std::complex<double> err_ha = hartree_r[ir] - dv_ha;
        const std::complex<double> err_val = val_r[ir] - dv_val;
        const std::complex<double> err_disp = disp_r[ir] - dv_disp;
        EXPECT_LT(std::abs(err_ha), tol_ry);
        EXPECT_LT(std::abs(err_val), tol_ry);
        EXPECT_LT(std::abs(err_disp), tol_ry);
    }
}

TEST_F(DFPTResponseTest, ScreeningRequiresBothDensitiesForNlcc)
{
    const int iq = 0;
    const int atom = 0;
    const ModuleBase::Vector3<double> gamma;
    cell_.atoms[atom].ncpp.nlcc = true;
    std::vector<std::complex<double>> drho_g(rho_.npw);
    std::vector<std::complex<double>> dv_r;
    DFPT_PW::Impl &solver = impl();
    const DFPT_PW::ResponseResult no_core = solver.assemble_v_sc(iq, atom, gamma, drho_g, dv_r);
    expect_failure(no_core, "core density response");
    data().set_drhoc_g(iq, drho_g);
    drho_g.clear();
    const DFPT_PW::ResponseResult no_val = solver.assemble_v_sc(iq, atom, gamma, drho_g, dv_r);
    expect_failure(no_val, "valence density response");
}

TEST_F(DFPTResponseTest, MissingKernelRejectsWiredDriver)
{
    DFPT_PW response;
    const std::vector<double> veff_r(rho_.nrxx);
    const double nelec = 2.0;
    const int rank = 0;
    response.init(
        cell_, states_, &rho_, &wfc_, &structure_, veff_r, weights_, energies_, nullptr, nelec, dfpt_test::ecutwfc,
        nullptr, rank);
    const DFPT_PW::ResponseResult missing = response.run_report();
    expect_failure(missing, "Missing DFPT XC kernel");
    const DFPT_PW::ResponseResult check = response.verify_response_qualification();
    EXPECT_FALSE(check.ok);
}

TEST_F(DFPTResponseTest, NlccRequiresGroundStatePotential)
{
    cell_.atoms[0].ncpp.nlcc = true;
    const DFPT_PW::ResponseResult missing = driver_.run_report();
    expect_failure(missing, "Missing ground-state XC potential");
    EXPECT_FALSE(driver_.verify_response_qualification().ok);
}

TEST_F(DFPTResponseTest, IncompleteKernelInvalidatesPastResults)
{
    seed_q_results();
    xc_kernel_.k_rr.pop_back();
    const DFPT_PW::ResponseResult invalid = driver_.run_report();
    expect_failure(invalid, "Invalid DFPT XC fields");
    const DFPT_PW::ResponseResult check = driver_.verify_response_qualification();
    EXPECT_FALSE(check.ok);
}

TEST_F(DFPTResponseTest, PublicRunRejectsTheFirstUnqualifiedResponse)
{
    driver_.set_max_iter(1);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            driver_.run();
        },
        ::testing::ExitedWithCode(1), "stage=displacement q_index=0");
}

TEST_F(DFPTResponseTest, FailedRunStopsBeforeAssemblyAndTheNextQ)
{
    driver_.set_max_iter(1);
    const DFPT_PW::ResponseResult result = driver_.run_report();
    expect_failure(result, "stage=displacement q_index=0");
    EXPECT_FALSE(data().get_converged(0, 0));
    EXPECT_TRUE(data().get_phon_freq(0).empty());
    EXPECT_EQ(data().get_current_iter(1, 0), 0);
    EXPECT_TRUE(data().get_dpsi_disp(0, 0).empty());
    EXPECT_FALSE(driver_.verify_response_qualification().ok);
}

TEST_F(DFPTResponseTest, FailedInnerSolveCannotReusePreviouslyVerifiedResults)
{
    seed_q_results();
    driver_.set_lin_max_iter(1);
    const DFPT_PW::ResponseResult result = driver_.run_report();
    expect_failure(result, "stage=displacement_inner");
    EXPECT_FALSE(data().get_converged(1, 0));
    EXPECT_FALSE(driver_.verify_response_qualification().ok);
}

TEST_F(DFPTResponseTest, PotentialMixingUsesTheOuterControlsAndStoresTheSolvedField)
{
    const int gamma_q = 0;
    const int atom = 0;
    const int dir_x = 0;
    const int one_step = 1;
    const double first_defect = 1.0;
    const double loose_thr = 2.0;
    DFPT_PW_Data &responses = data();
    driver_.set_mix_type("v_sc_plain");
    responses.set_max_iter(one_step);
    responses.set_conv_thr(first_defect);

    // The first step starts at zero and yields a nonzero output. Equality is not convergence.
    const DFPT_PW::ResponseResult rejected = impl().solve_displacement(gamma_q, atom, dir_x);
    expect_failure(rejected, "stage=displacement q_index=0");
    EXPECT_NE(rejected.message.find("iterations=1 limit=1"), std::string::npos) << rejected.message;
    EXPECT_TRUE(responses.get_vsc_r(atom, dir_x).empty());
    EXPECT_TRUE(responses.get_dpsi_disp(atom, dir_x).empty());

    responses.set_conv_thr(loose_thr);
    const DFPT_PW::ResponseResult accepted = impl().solve_displacement(gamma_q, atom, dir_x);
    ASSERT_TRUE(accepted.ok) << accepted.message;
    EXPECT_DOUBLE_EQ(accepted.residual, first_defect);
    const std::vector<std::complex<double>> zero_field(rho_.nrxx);
    EXPECT_EQ(responses.get_vsc_r(atom, dir_x), zero_field);
    EXPECT_FALSE(responses.get_dpsi_disp(atom, dir_x).empty());
}

TEST_F(DFPTResponseTest, NonfiniteOuterThresholdCannotQualify)
{
    const int gamma_q = 0;
    const int atom = 0;
    const int dir_x = 0;
    const int one_step = 1;
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan_thr = std::numeric_limits<double>::quiet_NaN();
    driver_.set_max_iter(one_step);
    for (const double threshold : {nan_thr, infinity})
    {
        driver_.set_conv_thr(threshold);
        const DFPT_PW::ResponseResult rejected = impl().solve_displacement(gamma_q, atom, dir_x);
        expect_failure(rejected, "stage=displacement q_index=0");
        EXPECT_TRUE(data().get_dpsi_disp(atom, dir_x).empty());
        EXPECT_TRUE(data().get_vsc_r(atom, dir_x).empty());
    }
}

TEST_F(DFPTResponseTest, SeededScreeningAndOccupiedResponseBelongToTheSameSolve)
{
    const int gamma_q = 0;
    const int atom = 0;
    const int dir_x = 0;
    const int gamma_k = 0;
    const int occupied = 0;
    const int one_step = 1;
    const double loose_thr = 2.0;
    driver_.set_max_iter(one_step);
    driver_.set_conv_thr(loose_thr);
    driver_.set_mix_type("v_sc_broyden");
    const DFPT_PW::ResponseResult unseeded = impl().solve_displacement(gamma_q, atom, dir_x);
    ASSERT_TRUE(unseeded.ok) << unseeded.message;
    const std::vector<std::complex<double>> dpsi_zero_seed = data().get_dpsi(gamma_q, gamma_k, occupied);
    ASSERT_FALSE(dpsi_zero_seed.empty());

    // A periodic perturbation with nonzero wave vector survives the occupied-state projection.
    const double amplitude_ry = 1.0e-6;
    std::vector<std::complex<double>> seed_r(rho_.nrxx);
    for (int ir = 0; ir < rho_.nrxx; ++ir)
    {
        const int ix = ir / rho_.nz / rho_.ny;
        const double phase = ModuleBase::TWO_PI * ix / rho_.nx;
        seed_r[ir] = amplitude_ry * std::sin(phase);
    }
    const DFPT_PW::ResponseResult seeded = impl().solve_displacement(gamma_q, atom, dir_x, seed_r);
    ASSERT_TRUE(seeded.ok) << seeded.message;
    EXPECT_EQ(data().get_vsc_r(atom, dir_x), seed_r);
    const std::vector<std::complex<double>> dpsi = data().get_dpsi(gamma_q, gamma_k, occupied);
    ASSERT_EQ(dpsi.size(), dpsi_zero_seed.size());
    EXPECT_NE(dpsi, dpsi_zero_seed);
    const std::vector<std::vector<std::vector<std::complex<double>>>> cached_dpsi = data().get_dpsi_disp(atom, dir_x);
    ASSERT_EQ(cached_dpsi.size(), 1u);
    ASSERT_EQ(cached_dpsi[gamma_k].size(), 2u);
    EXPECT_EQ(cached_dpsi[gamma_k][occupied], dpsi);
}
} // namespace ModuleDFPT
