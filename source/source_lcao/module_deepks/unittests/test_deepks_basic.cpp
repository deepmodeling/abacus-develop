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
