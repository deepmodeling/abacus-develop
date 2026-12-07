#include "deepks_test_runner.h"

#include "source_io/module_parameter/parameter.h"
#include "source_lcao/module_deepks/deepks_basic.h"

#include <complex>
#include <iomanip>

template <typename T>
void test_deepks<T>::check_edelta(std::vector<torch::Tensor> &descriptor)
{
    this->prepare_edelta(descriptor);
    const torch::Tensor model_input = torch::cat(descriptor, 0).reshape({1, ucell.nat, ld.deepks_param.des_per_atom});
    const torch::Tensor energy_tensor = ld.model_deepks.forward({model_input}).toTensor().sum();
    EXPECT_NEAR(energy_tensor.item<double>(), 0.5 * ld.E_delta, 1e-12);
    std::ofstream ofs("E_delta.dat");
    ofs << std::setprecision(10) << this->ld.E_delta << std::endl;
    ofs.close();
    this->assert_file_matches_reference("E_delta.dat", "E_delta_ref.txt");
}

template void test_deepks<double>::check_edelta(std::vector<torch::Tensor> &descriptor);
template void test_deepks<std::complex<double>>::check_edelta(std::vector<torch::Tensor> &descriptor);

template <typename T>
void run_deepks_unit_edelta(test_deepks<T> &test)
{
    std::vector<torch::Tensor> descriptor;
    ASSERT_NO_FATAL_FAILURE(DeepksTestRunner::build_descriptor(test, descriptor));
    test.check_edelta(descriptor);
}

template void run_deepks_unit_edelta<double>(test_deepks<double> &test);
template void run_deepks_unit_edelta<std::complex<double>>(test_deepks<std::complex<double>> &test);
