#include "dfpt_test_tool.h"
#include "source_base/complexmatrix.h"
#include "source_base/matrix.h"
#include "source_pw/module_dfpt/dfpt_pw_data.h"

#include <limits>

namespace ModuleDFPT
{
TEST_F(DFPTResponseTest, CompleteFiniteResultsPassPublicationQualification)
{
    set_complete_results();
    EXPECT_TRUE(driver_.verify_response_qualification().ok);
}

TEST_F(DFPTResponseTest, UnverifiedResponseCannotBePublished)
{
    set_complete_results();
    data().set_converged(0, 0, false);
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "Unverified DFPT response");
}

TEST_F(DFPTResponseTest, MissingFrequencyCannotBePublished)
{
    set_complete_results();
    data().set_phon_freq(0, {0.0, 1.0});
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "complete phonon spectrum");
}

TEST_F(DFPTResponseTest, NonfiniteRawMatrixCannotBePublished)
{
    set_complete_results();
    ModuleBase::ComplexMatrix matrix = data().get_dynmat_raw(0);
    matrix(0, 1) = std::numeric_limits<double>::quiet_NaN();
    data().set_dynmat_raw(0, matrix);
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "Nonfinite raw DFPT matrix");
}

TEST_F(DFPTResponseTest, RequestedPolarProductsCannotBeMissing)
{
    set_complete_results();
    driver_.set_compute_q0(true);
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "Missing verified dielectric");
}

TEST_F(DFPTResponseTest, MissingSecondRawMatrixCannotBePublished)
{
    set_complete_results();
    data().set_dynmat_raw(1, ModuleBase::ComplexMatrix(2, 2));
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "Missing complete raw DFPT matrix");
}

TEST_F(DFPTResponseTest, DielectricAloneCannotQualifyPolarProducts)
{
    set_complete_results();
    driver_.set_compute_q0(true);
    data().set_dielectric(ModuleBase::matrix(3, 3));
    const DFPT_PW::ResponseResult result = driver_.verify_response_qualification();
    expect_failure(result, "Missing verified Born");
}

TEST_F(DFPTResponseTest, LotoRequiresTheCompleteCorrectedSpectrum)
{
    set_complete_results();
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
