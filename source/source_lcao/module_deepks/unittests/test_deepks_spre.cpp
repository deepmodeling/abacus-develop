#include "../test/deepks_test_runner.h"
#include "deepks_test_reference.h"

#include "source_lcao/module_deepks/deepks_basic.h"
#include "source_lcao/module_deepks/deepks_check.h"
#include "source_lcao/module_deepks/deepks_spre.h"

#include <complex>
#include <cstdio>

template <typename T>
void test_deepks<T>::check_gdmepsl(torch::Tensor &gdmepsl)
{
    DeePKS_domain::cal_gdmepsl<T>(
        kv.get_nkstot(), this->ld.deepks_param, kv.kvec_d, this->ld.phialpha, this->ld.dm_r, ucell, ORB, ParaO,
        Test_Deepks::GridD, gdmepsl);
    const std::string suffix = this->gamma_only_local ? "_gamma.txt" : "_multik.txt";
    const std::string file_gdmepsl = testing::TempDir() + "gdmepsl_" + DEEPKS_UT_CHECK_NAME + suffix;
    DeePKS_domain::check_tensor<double>(gdmepsl, file_gdmepsl, 0);
    const std::string ref_gdmepsl = DeepksTestRunner::reference_file(this->gamma_only_local, "gdmepsl_ref.txt");
    this->assert_file_matches_reference(file_gdmepsl, ref_gdmepsl);
    std::remove(file_gdmepsl.c_str());
}

template void test_deepks<double>::check_gdmepsl(torch::Tensor &gdmepsl);
template void test_deepks<std::complex<double>>::check_gdmepsl(torch::Tensor &gdmepsl);

template <typename T>
void run_deepks_unit_gdmepsl(test_deepks<T> &test)
{
    DeepksTestRunner::build_pdm(test);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    torch::Tensor gdmepsl;
    test.check_gdmepsl(gdmepsl);
}

template void run_deepks_unit_gdmepsl<double>(test_deepks<double> &test);
template void run_deepks_unit_gdmepsl<std::complex<double>>(test_deepks<std::complex<double>> &test);

template <typename T>
void test_deepks<T>::check_gvepsl(torch::Tensor &gdmepsl)
{
    const std::string suffix = this->gamma_only_local ? "_gamma.txt" : "_multik.txt";
    const std::string file_gvepsl = testing::TempDir() + "gvepsl" + suffix;

    std::vector<torch::Tensor> gevdm;
    DeePKS_domain::cal_gevdm(ucell.nat, this->ld.deepks_param, this->ld.pdm, gevdm);
    torch::Tensor gvepsl;
    DeePKS_domain::cal_gvepsl(ucell.nat, this->ld.deepks_param, gevdm, gdmepsl, gvepsl, 0);
    DeePKS_domain::check_tensor<double>(gvepsl, file_gvepsl, 0);
    const std::string ref_gvepsl = DeepksTestRunner::reference_file(this->gamma_only_local, "gvepsl_ref.txt");
    this->assert_file_matches_reference(file_gvepsl, ref_gvepsl);
    std::remove(file_gvepsl.c_str());
    torch::Tensor metric;
    DeePKS_domain::cal_gvepsl_square(gvepsl, metric);
    const torch::Tensor virial_operator = gvepsl.reshape({6, -1});
    EXPECT_TRUE(torch::allclose(metric, virial_operator.t().mm(virial_operator), 1e-12, 1e-14));
}

template void test_deepks<double>::check_gvepsl(torch::Tensor &gdmepsl);
template void test_deepks<std::complex<double>>::check_gvepsl(torch::Tensor &gdmepsl);

template <typename T>
void run_deepks_unit_gvepsl(test_deepks<T> &test)
{
    std::vector<torch::Tensor> descriptor;
    DeepksTestRunner::build_descriptor(test, descriptor);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    torch::Tensor gdmepsl;
    test.check_gdmepsl(gdmepsl);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    test.check_gvepsl(gdmepsl);
}

template void run_deepks_unit_gvepsl<double>(test_deepks<double> &test);
template void run_deepks_unit_gvepsl<std::complex<double>>(test_deepks<std::complex<double>> &test);

TEST(VirialMetric, FlattensAllDescriptorColumns)
{
    const torch::Tensor values = torch::arange(24, torch::kFloat64).reshape({6, 4}) - 7.;
    const torch::Tensor virial_operator = values.reshape({6, 2, 2});
    torch::Tensor metric;
    DeePKS_domain::cal_gvepsl_square(virial_operator, metric);
    EXPECT_TRUE(torch::equal(metric, values.t().mm(values)));
    const torch::Tensor undefined_operator;
    torch::Tensor undefined_metric;
    DeePKS_domain::cal_gvepsl_square(undefined_operator, undefined_metric);
    EXPECT_FALSE(undefined_metric.defined());
}
