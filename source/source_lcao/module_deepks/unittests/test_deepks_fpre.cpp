#include "deepks_test_runner.h"

#include "source_lcao/module_deepks/deepks_basic.h"
#include "source_lcao/module_deepks/deepks_check.h"
#include "source_lcao/module_deepks/deepks_fpre.h"

#include <complex>
#include <cstdio>

template <typename T>
void test_deepks<T>::check_gvx(torch::Tensor &gdmx)
{
    const std::string file_gvx = "gvx.txt";

    std::vector<torch::Tensor> gevdm;
    DeePKS_domain::cal_gevdm(ucell.nat, this->ld.deepks_param, this->ld.pdm, gevdm);
    torch::Tensor gvx;
    DeePKS_domain::cal_gvx(ucell.nat, this->ld.deepks_param, gevdm, gdmx, gvx, 0);
    DeePKS_domain::check_tensor<double>(gvx, file_gvx, 0);
    const std::string ref_gvx = "gvx_ref.txt";
    this->assert_file_matches_reference(file_gvx, ref_gvx);
    std::remove(file_gvx.c_str());
    torch::Tensor metric;
    DeePKS_domain::cal_gvx_square(gvx, metric);
    const torch::Tensor force_operator = -gvx.reshape({ucell.nat * 3, -1});
    EXPECT_TRUE(torch::allclose(metric, force_operator.t().mm(force_operator), 1e-12, 1e-14));
}

template void test_deepks<double>::check_gvx(torch::Tensor &gdmx);
template void test_deepks<std::complex<double>>::check_gvx(torch::Tensor &gdmx);

template <typename T>
void run_deepks_unit_gvx(test_deepks<T> &test)
{
    DeepksTestRunner::build_pdm(test);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    torch::Tensor gdmx;
    test.prepare_gdmx(gdmx);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    test.check_gvx(gdmx);
}

template void run_deepks_unit_gvx<double>(test_deepks<double> &test);
template void run_deepks_unit_gvx<std::complex<double>>(test_deepks<std::complex<double>> &test);

TEST(ForceMetric, FlattensAllDescriptorColumns)
{
    const torch::Tensor values = torch::arange(24, torch::kFloat64).reshape({6, 4}) - 7.;
    const torch::Tensor expected = torch::tensor(
        {334., 352., 370., 388., 352., 376., 400., 424., 370., 400., 430., 460., 388., 424., 460., 496.},
        torch::kFloat64)
                                       .reshape({4, 4});
    const torch::Tensor force_operator = values.reshape({2, 3, 2, 2});
    torch::Tensor metric;
    DeePKS_domain::cal_gvx_square(force_operator, metric);
    EXPECT_TRUE(torch::equal(metric, expected));
    const torch::Tensor undefined_operator;
    torch::Tensor undefined_metric;
    DeePKS_domain::cal_gvx_square(undefined_operator, undefined_metric);
    EXPECT_FALSE(undefined_metric.defined());
}

template <typename T>
void test_deepks<T>::check_gdmx(torch::Tensor &gdmx)
{
    this->prepare_gdmx(gdmx);
    DeePKS_domain::check_tensor<double>(gdmx, "gdmx.dat", 0);
    this->assert_file_matches_reference("gdmx.dat", "gdmx_ref.txt");
}

template void test_deepks<double>::check_gdmx(torch::Tensor &gdmx);
template void test_deepks<std::complex<double>>::check_gdmx(torch::Tensor &gdmx);

template <typename T>
void run_deepks_unit_gdmx(test_deepks<T> &test)
{
    DeepksTestRunner::build_pdm(test);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    torch::Tensor gdmx;
    test.check_gdmx(gdmx);
}

template void run_deepks_unit_gdmx<double>(test_deepks<double> &test);
template void run_deepks_unit_gdmx<std::complex<double>>(test_deepks<std::complex<double>> &test);
