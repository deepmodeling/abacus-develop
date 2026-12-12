#include "dfpt_response_fixture.h"

#include <iostream>

namespace ModuleDFPT
{
TEST_F(DFPTResponseTest, CompleteFiniteResultsPassPublicationQualification)
{
    set_complete_results();
    driver_.verify_response_qualification();
}

TEST_F(DFPTResponseTest, UnverifiedResponseCannotBePublished)
{
    set_complete_results();
    data().set_converged(0, 0, false);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            driver_.verify_response_qualification();
        },
        exited_with_failure, "Unverified DFPT response");
}

TEST_F(DFPTResponseTest, MissingFrequencyCannotBePublished)
{
    set_complete_results();
    data().set_phon_freq(0, {0.0, 1.0});
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            driver_.verify_response_qualification();
        },
        exited_with_failure, "complete phonon spectrum");
}

TEST_F(DFPTResponseTest, NonfiniteRawMatrixCannotBePublished)
{
    set_complete_results();
    ModuleBase::ComplexMatrix matrix = data().get_dynmat_raw(0);
    matrix(0, 1) = std::numeric_limits<double>::quiet_NaN();
    data().set_dynmat_raw(0, matrix);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            driver_.verify_response_qualification();
        },
        exited_with_failure, "Nonfinite raw DFPT matrix");
}

TEST_F(DFPTResponseTest, RequestedPolarProductsCannotBeMissing)
{
    set_complete_results();
    driver_.set_compute_q0(true);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            driver_.verify_response_qualification();
        },
        exited_with_failure, "Missing verified dielectric");
}

TEST_F(DFPTResponseTest, MissingSecondRawMatrixCannotBePublished)
{
    set_complete_results();
    data().set_dynmat_raw(1, ModuleBase::ComplexMatrix(2, 2));
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            driver_.verify_response_qualification();
        },
        exited_with_failure, "Missing complete raw DFPT matrix");
}

TEST_F(DFPTResponseTest, DielectricAloneCannotQualifyPolarProducts)
{
    set_complete_results();
    driver_.set_compute_q0(true);
    data().set_dielectric(ModuleBase::matrix(3, 3));
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            driver_.verify_response_qualification();
        },
        exited_with_failure, "Missing verified Born");
}

TEST_F(DFPTResponseTest, LotoRequiresTheCompleteCorrectedSpectrum)
{
    set_complete_results();
    driver_.set_compute_q0(true);
    data().set_dielectric(ModuleBase::matrix(3, 3));
    data().set_born(0, ModuleBase::matrix(3, 3));
    data().set_loto(true);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            driver_.verify_response_qualification();
        },
        exited_with_failure, "LO-TO publication requires");
    data().set_phon_freq_loto({0.0, 1.0, 2.0});
    driver_.verify_response_qualification();
}
} // namespace ModuleDFPT
