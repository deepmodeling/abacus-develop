#include "deepks_test_runner.h"

#include "source_lcao/module_deepks/deepks_orbital.h"

#include <complex>
#include <iomanip>

template <typename T>
void test_deepks<T>::check_o_delta()
{
    const int nks = kv.get_nkstot();
    ModuleBase::matrix o_delta;
    o_delta.create(nks, 1);
    DeePKS_domain::cal_o_delta<T>(dm, ld.V_delta, o_delta, ParaO, nks, this->nspin);
    std::ofstream ofs("o_delta.dat");
    ofs << std::setprecision(10);
    o_delta.print(ofs);
    ofs.close();
    this->assert_file_matches_reference("o_delta.dat", "o_delta_ref.txt");
}

template void test_deepks<double>::check_o_delta();
template void test_deepks<std::complex<double>>::check_o_delta();

template <typename T>
void run_deepks_unit_o_delta(test_deepks<T> &test)
{
    std::vector<torch::Tensor> descriptor;
    DeepksTestRunner::build_edelta(test, descriptor);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    test.cal_V_delta();
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    test.check_o_delta();
}

template void run_deepks_unit_o_delta<double>(test_deepks<double> &test);
template void run_deepks_unit_o_delta<std::complex<double>>(test_deepks<std::complex<double>> &test);

TEST(DeePKSOrbital, ComplexPotentialLayouts)
{
    using Complex = std::complex<double>;
    Parallel_Orbitals pv;
    pv.para_2d().set_serial(2, 2);
    const Complex i(0.0, 1.0);
    // cal_dm writes the raw density buffer in column-major order for every solver.
    std::vector<ModuleBase::ComplexMatrix> dm(1);
    dm[0].create(2, 2);
    dm[0].c[0] = 0.5;
    dm[0].c[1] = 0.5 * i;
    dm[0].c[2] = -0.5 * i;
    dm[0].c[3] = 0.5;

    // H_01 = i and H_10 = -i. Tr(D H) = 0.5, whereas Tr(D H^T) = 2.5.
    for (const std::string solver : {"cg", "genelpa", "scalapack_gvx", "pexsi",
                                     "elpa", "lapack", "cusolver", "cusolvermp"})
    {
        SCOPED_TRACE(solver);
        const bool column_major = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(solver);
        const Complex second = column_major ? -i : i;
        const std::vector<std::vector<Complex>> h = {{1.0, second, -second, 2.0}};
        ModuleBase::matrix delta(1, 1);
        Test_Deepks::ScopedLayout layout(solver, 2);
        DeePKS_domain::cal_o_delta(dm, h, delta, pv, 1, 1);
        EXPECT_DOUBLE_EQ(delta(0, 0), 0.5);
    }
}
