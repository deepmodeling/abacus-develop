#include "deepks_test_runner.h"

#include "source_hamilt/hs_matrix_k.h"
#include "source_lcao/module_deepks/deepks_vdelta.h"
#include "source_lcao/module_operator_lcao/deepks_lcao.h"

#include <complex>
#include <iomanip>

template <typename T>
void test_deepks<T>::check_e_deltabands()
{
    this->cal_V_delta();
    this->ld.dpks_cal_e_delta_band(dm_new, kv.get_nkstot());

    std::ofstream ofs("E_delta_bands.dat");
    ofs << std::setprecision(10) << this->ld.e_delta_band << std::endl;
    ofs.close();
    this->assert_file_matches_reference("E_delta_bands.dat", "E_delta_bands_ref.txt");
}

template void test_deepks<double>::check_e_deltabands();
template void test_deepks<std::complex<double>>::check_e_deltabands();

template <typename T>
void run_deepks_unit_e_deltabands(test_deepks<T> &test)
{
    std::vector<torch::Tensor> descriptor;
    DeepksTestRunner::build_edelta(test, descriptor);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    test.check_e_deltabands();
}

template void run_deepks_unit_e_deltabands<double>(test_deepks<double> &test);
template void run_deepks_unit_e_deltabands<std::complex<double>>(test_deepks<std::complex<double>> &test);

TEST(DeePKSCollectHMat, ComplexHermitianTriangle)
{
    using Complex = std::complex<double>;
    Parallel_Orbitals pv;
    pv.para_2d().set_serial(2, 2);
    const Complex upper(0.25, -0.75);
    const Complex lower(0.25, 0.75);
#ifdef __MPI
    Test_Deepks::ScopedLayout layout("scalapack_gvx", 2);
    const std::vector<std::vector<Complex>> input = {{1.0, lower, upper, 2.0}};
#else
    // The serial collector always reads a row-major buffer.
    const std::vector<std::vector<Complex>> input = {{1.0, upper, lower, 2.0}};
#endif
    std::vector<ModuleBase::ComplexMatrix> output(1);
    output[0].create(2, 2);

    DeePKS_domain::collect_h_mat(pv, input, output, 2, 1);

    EXPECT_EQ(output[0](0, 0), Complex(1.0, 0.0));
    EXPECT_EQ(output[0](1, 1), Complex(2.0, 0.0));
    EXPECT_EQ(output[0](0, 1), upper);
    EXPECT_EQ(output[0](1, 0), lower);
}
