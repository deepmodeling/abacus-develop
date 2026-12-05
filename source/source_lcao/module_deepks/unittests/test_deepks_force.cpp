#include "../test/deepks_test_runner.h"
#include "deepks_test_reference.h"

#include "source_lcao/module_deepks/deepks_basic.h"
#include "source_lcao/module_deepks/deepks_descriptor.h"
#include "source_lcao/module_deepks/deepks_force.h"
#include "source_lcao/module_deepks/deepks_fpre.h"
#include "source_lcao/module_deepks/deepks_spre.h"

#include <complex>
#include <cstdio>
#include <iomanip>

// cal_f_delta computes both force and stress corrections.
template <typename T>
void test_deepks<T>::check_f_delta_and_stress_delta()
{
    const std::string suffix = this->gamma_only_local ? "_gamma.txt" : "_multik.txt";
    const std::string file_force = testing::TempDir() + "F_delta" + suffix;
    const std::string file_stress = testing::TempDir() + "stress_delta" + suffix;

    ModuleBase::matrix fvnl_dalpha;
    fvnl_dalpha.create(ucell.nat, 3);

    ModuleBase::matrix svnl_dalpha;
    svnl_dalpha.create(3, 3);
    const int cal_stress = 1;
    const int nks = kv.get_nkstot();
    DeePKS_domain::cal_f_delta<T>(
        ucell, ORB, Test_Deepks::GridD, ParaO, nks, this->ld.deepks_param, kv.kvec_d, this->ld.phialpha, fvnl_dalpha,
        cal_stress, svnl_dalpha, this->ld.dm_r, this->ld.gedm);
    std::ofstream ofs_f(file_force);
    std::ofstream ofs_s(file_stress);
    ofs_f << std::setprecision(10);
    ofs_s << std::setprecision(10);
    fvnl_dalpha.print(ofs_f);
    ofs_f.close();
    svnl_dalpha.print(ofs_s);
    ofs_s.close();

    const std::string ref_F_delta = DeepksTestRunner::reference_file(this->gamma_only_local, "F_delta_ref.txt");
    this->assert_file_matches_reference(file_force, ref_F_delta);
    const std::string ref_stress_delta =
        DeepksTestRunner::reference_file(this->gamma_only_local, "stress_delta_ref.txt");
    this->assert_file_matches_reference(file_stress, ref_stress_delta);
    std::remove(file_force.c_str());
    std::remove(file_stress.c_str());

    std::vector<torch::Tensor> descriptor;
    DeePKS_domain::cal_descriptor(ucell.nat, ld.deepks_param, ld.pdm, descriptor);
    torch::Tensor sample_descriptor = torch::cat(descriptor, 0).reshape({ucell.nat, ld.deepks_param.des_per_atom});
    sample_descriptor = sample_descriptor.detach().clone().unsqueeze(0);
    sample_descriptor.requires_grad_(true);
    const torch::Tensor energy_tensor = ld.model_deepks.forward({sample_descriptor}).toTensor().sum();
    const torch::Tensor model_gradient = torch::autograd::grad({energy_tensor}, {sample_descriptor})[0].reshape({-1});
    const double energy = energy_tensor.item<double>();
    EXPECT_NEAR(energy, 0.5 * ld.E_delta, 1e-12);
    std::vector<torch::Tensor> gevdm;
    DeePKS_domain::cal_gevdm(ucell.nat, ld.deepks_param, ld.pdm, gevdm);
    torch::Tensor gdmx;
    torch::Tensor gvx;
    torch::Tensor gdmepsl;
    torch::Tensor gvepsl;
    DeePKS_domain::cal_gdmx<T>(
        nks, ld.deepks_param, kv.kvec_d, ld.phialpha, ld.dm_r, ucell, ORB, ParaO, Test_Deepks::GridD, gdmx);
    DeePKS_domain::cal_gvx(ucell.nat, ld.deepks_param, gevdm, gdmx, gvx, 0);
    DeePKS_domain::cal_gdmepsl<T>(
        nks, ld.deepks_param, kv.kvec_d, ld.phialpha, ld.dm_r, ucell, ORB, ParaO, Test_Deepks::GridD, gdmepsl);
    DeePKS_domain::cal_gvepsl(ucell.nat, ld.deepks_param, gevdm, gdmepsl, gvepsl, 0);
    const torch::Tensor force_operator = -gvx.reshape({ucell.nat * 3, -1});
    const torch::Tensor virial_operator = gvepsl.reshape({6, -1});
    const torch::Tensor force = force_operator.mv(model_gradient).reshape({ucell.nat, 3});
    for (int atom = 0; atom < ucell.nat; ++atom)
    {
        for (int axis = 0; axis < 3; ++axis)
        {
            EXPECT_NEAR(force[atom][axis].template item<double>(), 0.5 * fvnl_dalpha(atom, axis), 1e-10);
        }
    }
    const torch::Tensor virial = virial_operator.mv(model_gradient);
    int component = 0;
    for (int i = 0; i < 3; ++i)
    {
        for (int j = i; j < 3; ++j)
        {
            // Internal stress is Ry/Bohr^3; exported virial is Hartree.
            EXPECT_NEAR(virial[component++].template item<double>(), 0.5 * ucell.omega * svnl_dalpha(i, j), 1e-10);
        }
    }
}

template void test_deepks<double>::check_f_delta_and_stress_delta();
template void test_deepks<std::complex<double>>::check_f_delta_and_stress_delta();

template <typename T>
void run_deepks_unit_force_stress_delta(test_deepks<T> &test)
{
    std::vector<torch::Tensor> descriptor;
    DeepksTestRunner::build_edelta(test, descriptor);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    test.check_f_delta_and_stress_delta();
}

template void run_deepks_unit_force_stress_delta<double>(test_deepks<double> &test);
template void run_deepks_unit_force_stress_delta<std::complex<double>>(test_deepks<std::complex<double>> &test);
