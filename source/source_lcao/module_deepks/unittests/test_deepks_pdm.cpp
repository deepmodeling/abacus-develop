#include "deepks_test_runner.h"

#include "source_lcao/module_deepks/deepks_pdm.h"

#include <complex>
#include <gtest/gtest.h>

template <typename T>
void test_deepks<T>::check_pdm()
{
    ASSERT_NO_FATAL_FAILURE(this->prepare_pdm());
    DeePKS_domain::check_pdm(this->ld.deepks_param, this->ld.pdm);
    this->assert_file_matches_reference("deepks_projdm.dat", "pdm_ref.txt");
}

template void test_deepks<double>::check_pdm();
template void test_deepks<std::complex<double>>::check_pdm();

template <typename T>
void run_deepks_unit_pdm(test_deepks<T> &test)
{
    ASSERT_NO_FATAL_FAILURE(DeepksTestRunner::build_phialpha(test));
    test.check_pdm();
}

template void run_deepks_unit_pdm<double>(test_deepks<double> &test);
template void run_deepks_unit_pdm<std::complex<double>>(test_deepks<std::complex<double>> &test);
