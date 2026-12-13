#include "deepks_test_runner.h"

#include "source_lcao/module_deepks/deepks_check.h"
#include "source_lcao/module_deepks/deepks_phialpha.h"

#include <complex>

template <typename T>
void test_deepks<T>::check_phialpha()
{
    this->prepare_phialpha();
    DeePKS_domain::check_phialpha(this->cal_force, ucell, ORB, Test_Deepks::GridD, &ParaO, this->ld.phialpha, 0);

    this->assert_file_matches_reference("phialpha.dat", "phialpha_ref.txt");
    this->assert_file_matches_reference("dphialpha_x.dat", "dphialpha_x_ref.txt");
    this->assert_file_matches_reference("dphialpha_y.dat", "dphialpha_y_ref.txt");
    this->assert_file_matches_reference("dphialpha_z.dat", "dphialpha_z_ref.txt");
}

template void test_deepks<double>::check_phialpha();
template void test_deepks<std::complex<double>>::check_phialpha();

template <typename T>
void run_deepks_unit_phialpha(test_deepks<T> &test)
{
    test.check_phialpha();
}

template void run_deepks_unit_phialpha<double>(test_deepks<double> &test);
template void run_deepks_unit_phialpha<std::complex<double>>(test_deepks<std::complex<double>> &test);
