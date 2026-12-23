#include "deepks_test_runner.h"

#include "source_base/omp_thread_guard.h"
#include "source_lcao/module_deepks/deepks_basic.h"
#include "source_lcao/module_deepks/deepks_descriptor.h"
#include "source_lcao/module_deepks/deepks_force.h"
#include "source_lcao/module_deepks/deepks_pair.h"

#include <complex>
#include <cstdio>
#include <iomanip>

// cal_f_delta computes both force and stress corrections.
template <typename T>
void test_deepks<T>::check_f_delta_and_stress_delta()
{
    const std::string file_force = "F_delta.txt";
    const std::string file_stress = "stress_delta.txt";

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

    const std::string ref_F_delta = "F_delta_ref.txt";
    this->assert_file_matches_reference(file_force, ref_F_delta);
    const std::string ref_stress_delta = "stress_delta_ref.txt";
    this->assert_file_matches_reference(file_stress, ref_stress_delta);
    std::remove(file_force.c_str());
    std::remove(file_stress.c_str());

    std::vector<torch::Tensor> descriptor;
    DeePKS_domain::cal_descriptor(ucell.nat, ld.deepks_param, ld.pdm, descriptor);
    DeePKS_domain::PairLabelSample sample;
    sample.descriptor = torch::cat(descriptor, 0).reshape({ucell.nat, ld.deepks_param.des_per_atom});
    DeePKS_domain::cal_gevdm(ucell.nat, ld.deepks_param, ld.pdm, sample.gevdm);
    torch::Tensor model_gradient;
    const double energy = DeePKS_domain::cal_model_gradient(ld.model_deepks, sample.descriptor, model_gradient);
    EXPECT_NEAR(energy, 0.5 * ld.E_delta, 1e-12);
#ifdef _OPENMP
    const ModuleBase::OmpThreadGuard original;
    omp_set_num_threads(2);
#endif
    const DeePKS_domain::ForceStressLabelOperators operators = DeePKS_domain::build_force_stress_operators<T>(
        ucell, ORB, ParaO, Test_Deepks::GridD, ld, sample.gevdm, true, true, 0);
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    const DeePKS_domain::ForceStressLabelOperators force_only = DeePKS_domain::build_force_stress_operators<T>(
        ucell, ORB, ParaO, Test_Deepks::GridD, ld, sample.gevdm, true, false, 0);
    const DeePKS_domain::ForceStressLabelOperators stress_label_only = DeePKS_domain::build_force_stress_operators<T>(
        ucell, ORB, ParaO, Test_Deepks::GridD, ld, sample.gevdm, false, true, 0);
    EXPECT_FALSE(force_only.stress.defined());
    EXPECT_FALSE(stress_label_only.force.defined());
    EXPECT_TRUE(torch::equal(force_only.force, operators.force));
    EXPECT_TRUE(torch::equal(stress_label_only.stress, operators.stress));
    const torch::Tensor force = operators.force.mv(model_gradient).reshape({ucell.nat, 3});
    for (int atom = 0; atom < ucell.nat; ++atom)
    {
        for (int axis = 0; axis < 3; ++axis)
        {
            EXPECT_NEAR(force[atom][axis].template item<double>(), 0.5 * fvnl_dalpha(atom, axis), 1e-10);
        }
    }
    const torch::Tensor stress_label = operators.stress.mv(model_gradient);
    int component = 0;
    for (int i = 0; i < 3; ++i)
    {
        for (int j = i; j < 3; ++j)
        {
            // Internal stress is Ry/Bohr^3; exported stress_label is Hartree.
            EXPECT_NEAR(
                stress_label[component++].template item<double>(), 0.5 * ucell.omega * svnl_dalpha(i, j), 1e-10);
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
