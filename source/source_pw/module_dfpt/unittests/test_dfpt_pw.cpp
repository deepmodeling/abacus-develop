#include "dfpt_test_tool.h"
#include "source_base/complexmatrix.h"
#include "source_base/matrix.h"
#include "source_pw/module_dfpt/dfpt_pw_data.h"

#include <limits>
#include <string>
#include <vector>

namespace ModuleDFPT
{
TEST_F(DFPTResponseTest, CompleteFiniteResultsPassPublicationQualification)
{
    seed_q_results();
    EXPECT_TRUE(driver_.verify_response_qualification().ok);
}

TEST_F(DFPTResponseTest, UnverifiedResponseCannotBePublished)
{
    seed_q_results();
    data().set_converged(0, 0, false);
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "Unverified DFPT response");
}

TEST_F(DFPTResponseTest, MissingFrequencyCannotBePublished)
{
    seed_q_results();
    data().set_phon_freq(0, {0.0, 1.0});
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "complete phonon spectrum");
}

TEST_F(DFPTResponseTest, NonfiniteRawMatrixCannotBePublished)
{
    seed_q_results();
    ModuleBase::ComplexMatrix matrix = data().get_dynmat_raw(0);
    matrix(0, 1) = std::numeric_limits<double>::quiet_NaN();
    data().set_dynmat_raw(0, matrix);
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "Nonfinite raw DFPT matrix");
}

TEST_F(DFPTResponseTest, RequestedPolarProductsCannotBeMissing)
{
    seed_q_results();
    driver_.set_compute_q0(true);
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "Missing verified dielectric");
}

TEST_F(DFPTResponseTest, MissingSecondRawMatrixCannotBePublished)
{
    seed_q_results();
    data().set_dynmat_raw(1, ModuleBase::ComplexMatrix(2, 2));
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "Missing complete raw DFPT matrix");
}

TEST_F(DFPTResponseTest, RejectedBlockCannotContributeToQualifiedRetry)
{
    const int gamma = 0;
    DFPT_PW_Data &responses = data();
    const DFPT_PW::ResponseResult clean_run = driver_.run_report();
    ASSERT_TRUE(clean_run.ok) << clean_run.message;
    const DFPT_PW::ResponseResult clean_check = driver_.verify_response_qualification();
    ASSERT_TRUE(clean_check.ok) << clean_check.message;
    const ModuleBase::ComplexMatrix clean_dyn = responses.get_dynmat_raw(gamma);

    // Leave a displacement pending, then reject the same q either inside
    // the solver or before the q loop. Both retries must start clean.
    const int solve_budget = responses.get_max_iter();
    const int one_step = 1;
    const std::vector<double> k_rr = xc_kernel_.k_rr;
    ASSERT_FALSE(k_rr.empty());
    for (const bool short_kernel : {false, true})
    {
        const DFPT_PW::ResponseResult pending = run_gamma_disp();
        ASSERT_TRUE(pending.ok) << pending.message;
        if (short_kernel)
        {
            xc_kernel_.k_rr.pop_back();
        }
        else
        {
            driver_.set_max_iter(one_step);
        }
        const DFPT_PW::ResponseResult rejected = driver_.run_report();
        const std::string reason = short_kernel ? "Invalid DFPT XC fields" : "stage=displacement q_index=0";
        expect_failure(rejected, reason);
        const DFPT_PW::ResponseResult failed_check = driver_.verify_response_qualification();
        EXPECT_FALSE(failed_check.ok);

        xc_kernel_.k_rr = k_rr;
        driver_.set_max_iter(solve_budget);
        const DFPT_PW::ResponseResult retry = driver_.run_report();
        ASSERT_TRUE(retry.ok) << retry.message;
        const DFPT_PW::ResponseResult retry_check = driver_.verify_response_qualification();
        ASSERT_TRUE(retry_check.ok) << retry_check.message;
        const ModuleBase::ComplexMatrix retry_dyn = responses.get_dynmat_raw(gamma);
        const int modes = 3 * cell_.nat;
        ASSERT_EQ(clean_dyn.nr, modes);
        ASSERT_EQ(clean_dyn.nc, modes);
        ASSERT_EQ(retry_dyn.nr, modes);
        ASSERT_EQ(retry_dyn.nc, modes);
        const double dyn_tol = 1.0e-12; // Ry / (bohr^2 amu), before ASR
        for (int row = 0; row < modes; ++row)
        {
            for (int col = 0; col < modes; ++col)
            {
                const std::complex<double> dyn_diff = retry_dyn(row, col) - clean_dyn(row, col);
                const double abs_diff = std::abs(dyn_diff);
                EXPECT_LT(abs_diff, dyn_tol) << row << ", " << col;
            }
        }
    }
}

TEST_F(DFPTResponseTest, DielectricAloneCannotQualifyPolarProducts)
{
    seed_q_results();
    driver_.set_compute_q0(true);
    data().set_dielectric(ModuleBase::matrix(3, 3));
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "Missing verified Born");
}

TEST_F(DFPTResponseTest, LotoRequiresTheCompleteCorrectedSpectrum)
{
    seed_q_results();
    driver_.set_compute_q0(true);
    data().set_dielectric(ModuleBase::matrix(3, 3));
    data().set_born(0, ModuleBase::matrix(3, 3));
    data().set_loto(true);
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "LO-TO publication requires");
    data().set_phon_freq_loto({0.0, 1.0, 2.0});
    EXPECT_TRUE(driver_.verify_response_qualification().ok);
}
} // namespace ModuleDFPT
