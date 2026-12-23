#include "dfpt_test_tool.h"
#include "source_pw/module_dfpt/dfpt_pw_impl.h"

namespace ModuleDFPT
{
namespace
{
constexpr int finite_q_idx = 1;
constexpr int gamma_k = 0;
constexpr int occ_band = 0;
constexpr int first_atom = 0;
constexpr int x_dir = 0;
constexpr int first_irrep = 0;
constexpr int one_step = 1;
} // namespace

DFPT_PW::ResponseResult DFPTResponseTest::run_finite_q()
{
    DFPT_PW::Impl &pw_solver = impl();
    // Distinguish the original spectrum from the recomputed incoming state.
    constexpr double offset_ry = 0.25;
    const double gs_eig_ry = energies_(gamma_k, occ_band) - offset_ry;
    pw_solver.eig_(gamma_k, occ_band) = gs_eig_ry;
    const int *const gs_npw_by_k = pw_solver.gs_psi_.get_ngk_pointer();

    const DFPT_PW::ResponseResult q_status = pw_solver.run_non_gamma(finite_q_idx);
    EXPECT_EQ(pw_solver.pw_rho_, &rho_);
    EXPECT_EQ(pw_solver.pw_wfc_, &wfc_);
    EXPECT_EQ(pw_solver.gs_psi_.get_ngk_pointer(), gs_npw_by_k);
    EXPECT_EQ(pw_solver.eig_(gamma_k, occ_band), gs_eig_ry);
    EXPECT_EQ(pw_solver.wg_(gamma_k, occ_band), weights_(gamma_k, occ_band));
    const int npw = states_.get_nbasis();
    for (int ig = 0; ig < npw; ++ig)
    {
        EXPECT_EQ(pw_solver.gs_psi_(gamma_k, occ_band, ig), states_(gamma_k, occ_band, ig));
    }
    return q_status;
}

TEST_F(DFPTResponseTest, FiniteQConvergesWithAdequateBudgets)
{
    const DFPT_PW::ResponseResult q_status = run_finite_q();
    ASSERT_TRUE(q_status.ok) << q_status.message;
    const std::vector<double> irrep_residuals = data().get_residuals(finite_q_idx, first_irrep);
    ASSERT_FALSE(irrep_residuals.empty());
    const double final_residual = irrep_residuals.back();
    const double dfpt_conv_thr = data().get_conv_thr();
    EXPECT_LT(final_residual, dfpt_conv_thr);
    EXPECT_TRUE(data().get_converged(finite_q_idx, first_irrep));

    // The final solve is the z displacement. Its occupied response is still in the work slot.
    constexpr int z_dir = 2;
    const std::vector<std::vector<std::vector<std::complex<double>>>> dpsi_z = data().get_dpsi_disp(first_atom, z_dir);
    ASSERT_FALSE(dpsi_z.empty());
    ASSERT_FALSE(dpsi_z[gamma_k].empty());
    ASSERT_FALSE(dpsi_z[gamma_k][occ_band].empty());
    EXPECT_EQ(dpsi_z[gamma_k][occ_band], data().get_dpsi(finite_q_idx, gamma_k, occ_band));
}

TEST_F(DFPTResponseTest, FiniteQRejectsMissingIncomingStates)
{
    wfc_.npwk[gamma_k] = 0;
    const DFPT_PW::ResponseResult q_status = run_finite_q();
    expect_failure(q_status, "stage=nscf leg=k q_index=1 k_index=0");
    EXPECT_TRUE(data().get_phon_freq(finite_q_idx).empty());
}

TEST_F(DFPTResponseTest, FiniteQRejectsMissingShiftedStates)
{
    // Keep the stored k basis intact but exclude every G at the nonzero q.
    wfc_.gk_ecut = 0.0;
    const DFPT_PW::ResponseResult q_status = run_finite_q();
    expect_failure(q_status, "stage=nscf leg=kq q_index=1 k_index=0");
    EXPECT_TRUE(data().get_phon_freq(finite_q_idx).empty());
}

TEST_F(DFPTResponseTest, FiniteQRejectsInnerFailure)
{
    driver_.set_lin_max_iter(one_step);
    const DFPT_PW::ResponseResult q_status = run_finite_q();
    expect_failure(q_status, "stage=displacement_inner q_index=1");
    EXPECT_TRUE(data().get_dpsi_disp(first_atom, x_dir).empty());
    EXPECT_TRUE(data().get_vsc_r(first_atom, x_dir).empty());
}

TEST_F(DFPTResponseTest, FiniteQRejectsOuterBudgetExhaustion)
{
    driver_.set_max_iter(one_step);
    const DFPT_PW::ResponseResult q_status = run_finite_q();
    expect_failure(q_status, "stage=displacement q_index=1");
    EXPECT_TRUE(data().get_dpsi_disp(first_atom, x_dir).empty());
    EXPECT_TRUE(data().get_vsc_r(first_atom, x_dir).empty());
}

} // namespace ModuleDFPT
