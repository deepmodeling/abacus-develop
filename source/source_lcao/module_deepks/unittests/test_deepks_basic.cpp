#include "source_base/omp_thread_guard.h"
#include "source_lcao/module_deepks/deepks_basic.h"

#include <gtest/gtest.h>

// Run this test in a fresh process: Torch's lazy OpenMP initialization is the
// regression trigger. Do not call torch::set_num_threads before cal_gevdm.
TEST(DeePKSBasic, DescriptorGradientPreservesOpenMPTeam)
{
    const ModuleBase::OmpThreadGuard original;
    DeePKS_Param parameters;
    parameters.inlmax = 1;
    parameters.inl2l = {1};
    double diagonal[] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 4.0};
    auto matrix = torch::from_blob(diagonal, {3, 3}, torch::kFloat64);
    matrix.requires_grad_(true);
    std::vector<torch::Tensor> pdm{matrix};
    std::vector<torch::Tensor> derivatives;
#ifdef _OPENMP
    const int dynamic = omp_get_dynamic();
    omp_set_dynamic(0);
    omp_set_num_threads(4);
#endif
    DeePKS_domain::cal_gevdm(1, parameters, pdm, derivatives);

#ifdef _OPENMP
    // Check before any further Torch operations can change the runtime.
    EXPECT_EQ(omp_get_max_threads(), 4);
#endif
    int participants = 0;
    int primary_threads = 0;
#pragma omp parallel reduction(+ : participants, primary_threads)
    {
        ++participants;
#ifdef _OPENMP
        primary_threads += (omp_get_thread_num() == 0);
#else
        ++primary_threads;
#endif
    }
#ifdef _OPENMP
    EXPECT_EQ(participants, 4);
    omp_set_dynamic(dynamic);
#else
    EXPECT_EQ(participants, 1);
#endif
    EXPECT_EQ(primary_threads, 1);

    ASSERT_EQ(derivatives.size(), 1);
    ASSERT_EQ(derivatives[0].numel(), 27);
    const auto values = derivatives[0].contiguous();
    const double *data = values.data_ptr<double>();
    for (int eigenvalue = 0; eigenvalue < 3; ++eigenvalue)
    {
        for (int row = 0; row < 3; ++row)
        {
            for (int col = 0; col < 3; ++col)
            {
                const double expected = row == eigenvalue && col == eigenvalue ? 1.0 : 0.0;
                EXPECT_NEAR(data[9 * eigenvalue + 3 * row + col], expected, 1.0e-14);
            }
        }
    }
}

TEST(DeePKSBasic, BatchedDescriptorGradientsMatchAutograd)
{
    DeePKS_Param param;
    param.inlmax = 2;
    param.inl2l = {1, 1};
    std::vector<torch::Tensor> pdm{torch::tensor({{2., 0.5, 0.1}, {0.5, 3., 0.3}, {0.1, 0.3, 5.}}, torch::kFloat64),
        torch::tensor({{4., 0.1, 0.4}, {0.1, 2., 0.2}, {0.4, 0.2, 3.}}, torch::kFloat64)};
    std::vector<torch::Tensor> gevdm;
    DeePKS_domain::cal_gevdm(2, param, pdm, gevdm);
    ASSERT_EQ(gevdm.size(), 1);
    EXPECT_FALSE(gevdm[0].requires_grad());
    for (int iat = 0; iat < 2; ++iat)
    {
        pdm[iat].requires_grad_(true);
        const torch::Tensor values = std::get<0>(torch::linalg_eigh(pdm[iat], "U"));
        for (int v = 0; v < 3; ++v)
        {
            const torch::Tensor expected = torch::autograd::grad({values[v]}, {pdm[iat]}, {}, true)[0];
            EXPECT_TRUE(torch::allclose(gevdm[0][iat][v], expected, 1e-12, 1e-14));
        }
    }
}

TEST(DeePKSBasic, SampledModelGradientPreservesDescriptor)
{
    torch::jit::script::Module model("quadratic");
    model.define(R"JIT(
        def forward(self, x):
            return (x * x).sum()
    )JIT");
    const torch::Tensor descriptor = torch::tensor({{1., -2., 0.}, {3., 0.5, -1.}}, torch::kFloat64);
    const torch::Tensor original = descriptor.clone();
    torch::Tensor gradient;
    const double energy = DeePKS_domain::cal_model_gradient(model, descriptor, gradient);
    EXPECT_DOUBLE_EQ(energy, 15.25);
    const torch::Tensor expected = torch::tensor({2., -4., 0., 6., 1., -2.}, torch::kFloat64);
    EXPECT_TRUE(torch::equal(gradient, expected));
    EXPECT_TRUE(torch::equal(descriptor, original));
    EXPECT_FALSE(descriptor.requires_grad());
    EXPECT_FALSE(gradient.requires_grad());
}

TEST(DeePKSBasic, ReusesModelGradientForGedm)
{
    torch::jit::script::Module model("quadratic");
    model.define(R"JIT(
        def forward(self, x):
            return (x * x).sum()
    )JIT");
    DeePKS_Param param;
    param.inlmax = 4;
    param.inl2l = {0, 1, 0, 1};
    param.des_per_atom = 4;
    const int nat = 2;
    std::vector<torch::Tensor> pdm{torch::tensor({{2.0}}, torch::kFloat64),
        torch::tensor({{3.0, 0.2, 0.1}, {0.2, 4.0, 0.3}, {0.1, 0.3, 5.0}}, torch::kFloat64),
        torch::tensor({{6.0}}, torch::kFloat64),
        torch::tensor({{7.0, 0.4, -0.2}, {0.4, 8.0, 0.5}, {-0.2, 0.5, 9.0}}, torch::kFloat64)};
    std::vector<torch::Tensor> descriptor;
    std::vector<std::vector<double>> direct(param.inlmax);
    std::vector<std::vector<double>> reused(param.inlmax);
    std::vector<double *> direct_ptr(param.inlmax);
    std::vector<double *> reused_ptr(param.inlmax);
    for (int inl = 0; inl < param.inlmax; ++inl)
    {
        pdm[inl].requires_grad_(true);
        descriptor.push_back(std::get<0>(torch::linalg_eigh(pdm[inl], "U")));
        direct[inl].resize(pdm[inl].numel());
        reused[inl].resize(pdm[inl].numel());
        direct_ptr[inl] = direct[inl].data();
        reused_ptr[inl] = reused[inl].data();
    }
    double direct_energy = 0.0;
    DeePKS_domain::cal_edelta_gedm(nat, param, model, direct_energy, descriptor, pdm, direct_ptr.data(), {}, {});
    std::vector<torch::Tensor> gevdm;
    DeePKS_domain::cal_gevdm(nat, param, pdm, gevdm);
    const torch::Tensor sample = torch::cat(descriptor).reshape({nat, param.des_per_atom});
    torch::Tensor gradient;
    double reused_energy = 2.0 * DeePKS_domain::cal_model_gradient(model, sample, gradient);
    DeePKS_domain::cal_edelta_gedm(
        nat, param, model, reused_energy, descriptor, pdm, reused_ptr.data(), gradient, gevdm);
    EXPECT_NEAR(reused_energy, direct_energy, 1e-12);
    const double expected_energy =
        2.0 * (4.0 + 9.0 + 16.0 + 25.0 + 36.0 + 49.0 + 64.0 + 81.0 + 2.0 * (0.04 + 0.01 + 0.09 + 0.16 + 0.04 + 0.25));
    EXPECT_NEAR(reused_energy, expected_energy, 1e-12);
    // E(Hartree)=sum Tr(P^2), hence gedm(Ry)=4P for symmetric P.
    for (int inl = 0; inl < param.inlmax; ++inl)
    {
        const double *values = pdm[inl].data_ptr<double>();
        for (std::size_t i = 0; i < direct[inl].size(); ++i)
        {
            EXPECT_NEAR(direct[inl][i], 4.0 * values[i], 1e-12);
            EXPECT_NEAR(reused[inl][i], direct[inl][i], 1e-12);
        }
    }
}
