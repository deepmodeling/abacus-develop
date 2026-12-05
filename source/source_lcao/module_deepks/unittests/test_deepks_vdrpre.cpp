#include "../test/deepks_test_runner.h"
#include "deepks_test_reference.h"

#include "source_base/omp_thread_guard.h"
#include "source_lcao/module_deepks/deepks_basic.h"
#include "source_lcao/module_deepks/deepks_check.h"
#include "source_lcao/module_deepks/deepks_vdrpre.h"

#include <complex>
#include <cstdio>
#include <type_traits>

namespace
{
template <typename TR, typename TK>
void check_hamiltonian_projection(
    test_deepks<TK> &test,
    const std::vector<torch::Tensor> &gevdm,
    const torch::Tensor &vdrpre,
    const TR coefficient)
{
    using Scalar = typename std::conditional<std::is_same<TR, double>::value, double, c10::complex<double>>::type;
    const torch::Dtype dtype = std::is_same<TR, double>::value ? torch::kFloat64 : torch::kComplexDouble;
    const int nat = test.ucell.nat;
    const int nlocal = test.nlocal;
    const int R_size = vdrpre.size(0);
    const int left = 0;
    const int right = nat - 1;
    hamilt::HContainer<TR> hR(&test.ParaO);
    for (int rx = -1; rx <= 1; ++rx)
    {
        const ModuleBase::Vector3<int> R(rx, 0, 0);
        hR.insert_pair(left, right, R);
    }
    hR.allocate(nullptr, true);
    torch::Tensor dense_h = torch::zeros({R_size, R_size, R_size, nlocal, nlocal}, dtype);
    Scalar *dense = dense_h.data_ptr<Scalar>();
    const std::vector<int> rows = test.ParaO.get_indexes_row(left);
    const std::vector<int> cols = test.ParaO.get_indexes_col(right);
    for (int rx = -1; rx <= 1; ++rx)
    {
        TR *block = hR.find_matrix(left, right, rx, 0, 0)->get_pointer();
        const int iR = DeePKS_domain::mapping_R(rx);
        for (std::size_t i = 0; i < rows.size(); ++i)
        {
            for (std::size_t j = 0; j < cols.size(); ++j)
            {
                const int mu = test.ucell.get_iat2iwt()[left] + rows[i];
                const int nu = test.ucell.get_iat2iwt()[right] + cols[j];
                const TR value = coefficient * (0.01 * (1 + mu) - 0.02 * nu + 0.03 * rx);
                block[i * cols.size() + j] = value;
                dense[((iR * R_size * R_size) * nlocal + mu) * nlocal + nu] = static_cast<Scalar>(value);
            }
        }
    }
    torch::Tensor projected;
    DeePKS_domain::cal_phialpha_hamilt_proj<TR>(
        nlocal, nat, test.ld.deepks_param, test.ld.phialpha, hR, test.ucell, test.ORB, test.ParaO, Test_Deepks::GridD,
        projected);
    const int des = test.ld.deepks_param.des_per_atom;
    const int nlmax = gevdm.size();
    torch::Tensor actual = torch::zeros({nat, des}, dtype);
    int offset = 0;
    for (int nl = 0; nl < nlmax; ++nl)
    {
        const int nm = gevdm[nl].size(1);
        for (int atom = 0; atom < nat; ++atom)
        {
            const int inl = atom * nlmax + nl;
            const torch::Tensor block = projected[inl].slice(0, 0, nm).slice(1, 0, nm);
            for (int v = 0; v < nm; ++v)
            {
                actual[atom][offset + v].copy_((block * gevdm[nl][atom][v]).sum());
            }
        }
        offset += nm;
    }
    // Compare the projected route with explicit B^T H, including the Ry-to-Hartree factor.
    const torch::Tensor B = vdrpre.reshape({-1, nat * des}).to(dtype);
    const torch::Tensor expected = 0.5 * B.t().mv(dense_h.reshape({-1}));
    EXPECT_TRUE(torch::allclose(actual.reshape({-1}), expected, 1e-12, 1e-14));
}
} // namespace

template <typename T>
void test_deepks<T>::check_vdrpre()
{
    const std::string suffix = this->gamma_only_local ? "_gamma.txt" : "_multik.txt";
    const std::string file_vdrpre = testing::TempDir() + "vdr_precalc" + suffix;
    const std::string file_overlap = testing::TempDir() + "phialpha_r" + suffix;
    const std::string file_iRmat = testing::TempDir() + "iRmat" + suffix;

    std::vector<torch::Tensor> gevdm;
    torch::Tensor vdrpre;
    torch::Tensor overlap_out;
    torch::Tensor iRmat;
    DeePKS_domain::cal_gevdm(ucell.nat, this->ld.deepks_param, this->ld.pdm, gevdm);
    const int R_size = 3;
    DeePKS_domain::cal_vdr_precalc(
        this->nlocal, ucell.nat, kv.get_nkstot(), R_size, this->ld.deepks_param, kv.kvec_d, this->ld.phialpha, gevdm,
        ucell, ORB, ParaO, Test_Deepks::GridD, vdrpre);
    DeePKS_domain::prepare_phialpha_iRmat(
        this->nlocal, R_size, this->ld.deepks_param, this->ld.phialpha, ucell, ORB, ParaO, Test_Deepks::GridD,
        overlap_out, iRmat);
    torch::Tensor vdrpre_sliced = vdrpre.slice(0, 0, 2, 1).slice(1, 0, 1, 1).slice(2, 0, 1, 1);
    DeePKS_domain::check_tensor<double>(vdrpre_sliced, file_vdrpre, 0);
    DeePKS_domain::check_tensor<double>(overlap_out, file_overlap, 0);
    DeePKS_domain::check_tensor<int>(iRmat, file_iRmat, 0);
    const std::string ref_vdrpre = DeepksTestRunner::reference_file(this->gamma_only_local, "vdrpre_ref.txt");
    this->assert_file_matches_reference(file_vdrpre, ref_vdrpre);
    const std::string ref_phialpha_r = DeepksTestRunner::reference_file(this->gamma_only_local, "phialpha_r_ref.txt");
    this->assert_file_matches_reference(file_overlap, ref_phialpha_r);
    const std::string ref_iRmat = DeepksTestRunner::reference_file(this->gamma_only_local, "iRmat_ref.txt");
    this->assert_file_matches_reference(file_iRmat, ref_iRmat);
    std::remove(file_vdrpre.c_str());
    std::remove(file_overlap.c_str());
    std::remove(file_iRmat.c_str());
    torch::Tensor metric;
    DeePKS_domain::cal_vdrpre_square(
        this->nlocal, ucell.nat, R_size, this->ld.deepks_param, this->ld.phialpha, gevdm, ucell, ORB, ParaO,
        Test_Deepks::GridD, metric);
    const torch::Tensor hr_operator = vdrpre.reshape({-1, metric.size(0)});
    EXPECT_TRUE(torch::allclose(metric, hr_operator.t().mm(hr_operator), 1e-12, 1e-14));
    check_hamiltonian_projection(*this, gevdm, vdrpre, 2.0);
    const std::complex<double> complex_coefficient(2.0, 0.5);
    check_hamiltonian_projection(*this, gevdm, vdrpre, complex_coefficient);
#ifdef _OPENMP
    ModuleBase::OmpThreadGuard thread_guard;
    torch::Tensor serial_metric;
    torch::Tensor parallel_metric;
    omp_set_num_threads(1);
    DeePKS_domain::cal_vdrpre_square(
        this->nlocal, ucell.nat, R_size, this->ld.deepks_param, this->ld.phialpha, gevdm, ucell, ORB, ParaO,
        Test_Deepks::GridD, serial_metric);
    omp_set_num_threads(4);
    DeePKS_domain::cal_vdrpre_square(
        this->nlocal, ucell.nat, R_size, this->ld.deepks_param, this->ld.phialpha, gevdm, ucell, ORB, ParaO,
        Test_Deepks::GridD, parallel_metric);
    EXPECT_TRUE(torch::allclose(serial_metric, parallel_metric, 1e-12, 1e-14));
    EXPECT_TRUE(torch::allclose(parallel_metric, hr_operator.t().mm(hr_operator), 1e-12, 1e-14));
#endif
}

template void test_deepks<double>::check_vdrpre();
template void test_deepks<std::complex<double>>::check_vdrpre();

template <typename T>
void run_deepks_unit_vdrpre(test_deepks<T> &test)
{
    std::vector<torch::Tensor> descriptor;
    DeepksTestRunner::build_descriptor(test, descriptor);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    test.check_vdrpre();
}

template void run_deepks_unit_vdrpre<double>(test_deepks<double> &test);
template void run_deepks_unit_vdrpre<std::complex<double>>(test_deepks<std::complex<double>> &test);
