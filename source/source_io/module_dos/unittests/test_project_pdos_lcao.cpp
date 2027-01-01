#include "source_io/module_dos/project_pdos_lcao.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"

#include <gtest/gtest.h>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

namespace
{
int processes = 1;
int rank = 0;

template <typename T>
std::vector<double> project(const std::vector<T>& s, const std::vector<T>& c,
                            int n, int nbands, ModuleBase::PdosMethod method)
{
    Parallel_Blkcyclic layout;
#ifdef __MPI
    layout.init(n, n, 1, POOL_WORLD, false);
#else
    layout.set_serial(n, n);
#endif
    std::vector<T> local_s(layout.size());
    std::vector<T> local_c(layout.size(), 0.0);
    for (int j = 0; j < layout.ncloc(); ++j)
    {
        for (int i = 0; i < layout.nrloc(); ++i)
        {
            const int index = i + layout.nrloc() * j;
            const int global = layout.irglb(i) + n * layout.icglb(j);
            local_s[index] = s[global];
            if (layout.icglb(j) < nbands) { local_c[index] = c[global]; }
        }
    }
    const std::vector<double> local = ModuleIO::project_pdos_lcao(local_s.data(), local_c, layout, nbands, method);
    std::vector<double> weights(n * nbands, 0.0);
    for (int ib = 0; ib < nbands; ++ib)
    {
        for (int io = 0; io < n; ++io)
        {
            if (layout.in_this_processor(io, ib))
            {
                const int index = layout.irloc(io) + layout.nrloc() * layout.icloc(ib);
                weights[io + n * ib] = local[index];
            }
        }
    }
    const int count = weights.size();
    Parallel_Reduce::reduce_all(weights.data(), count);
    return weights;
}
}

TEST(ProjectPdosLcao, RealGammaAnalyticWeightsAndSumRule)
{
    const std::vector<double> s = {1.0, 0.6, 0.6, 1.0};
    // C = F^{-1} Psi for F = [[1,.6],[0,.8]], Psi = identity.
    const std::vector<double> c = {1.0, 0.0, -0.75, 1.25};
    const std::vector<double> direct = project(s, c, 2, 2, ModuleBase::PdosMethod::Direct);
    const std::vector<double> mulliken = project(s, c, 2, 2, ModuleBase::PdosMethod::Mulliken);
    const std::vector<double> lowdin = project(s, c, 2, 2, ModuleBase::PdosMethod::Lowdin);
    const std::vector<double> expected_direct = {1.0, 0.36, 0.0, 0.64};
    const std::vector<double> expected_mulliken = {1.0, 0.0, 0.0, 1.0};
    const std::vector<double> expected_lowdin = {0.9, 0.1, 0.1, 0.9};
    for (int i = 0; i < 4; ++i)
    {
        EXPECT_NEAR(direct[i], expected_direct[i], 1.0e-13);
        EXPECT_NEAR(mulliken[i], expected_mulliken[i], 1.0e-13);
        EXPECT_NEAR(lowdin[i], expected_lowdin[i], 1.0e-13);
    }
}

TEST(ProjectPdosLcao, ComplexMultikMetricUsesHermitianConjugates)
{
    const std::complex<double> off(0.0, 0.6);
    const std::vector<std::complex<double>> s = {1.0, std::conj(off), off, 1.0};
    const std::vector<std::complex<double>> c = {1.0, 0.0, std::complex<double>(0.0, -0.75), 1.25};
    const std::vector<double> direct = project(s, c, 2, 2, ModuleBase::PdosMethod::Direct);
    const std::vector<double> mulliken = project(s, c, 2, 2, ModuleBase::PdosMethod::Mulliken);
    const std::vector<double> lowdin = project(s, c, 2, 2, ModuleBase::PdosMethod::Lowdin);
    const std::vector<double> expected_direct = {1.0, 0.36, 0.0, 0.64};
    const std::vector<double> expected_mulliken = {1.0, 0.0, 0.0, 1.0};
    const std::vector<double> expected_lowdin = {0.9, 0.1, 0.1, 0.9};
    for (int i = 0; i < 4; ++i)
    {
        EXPECT_NEAR(direct[i], expected_direct[i], 1.0e-13);
        EXPECT_NEAR(mulliken[i], expected_mulliken[i], 1.0e-13);
        EXPECT_NEAR(lowdin[i], expected_lowdin[i], 1.0e-13);
    }
}

TEST(ProjectPdosLcao, NegativeMullikenWeightIsPreserved)
{
    const std::vector<double> s = {1.0, 0.6, 0.6, 1.0};
    const std::vector<double> c = {1.25 * std::sqrt(0.9), -1.25 * std::sqrt(0.1)};
    const std::vector<double> weights = project(s, c, 2, 1, ModuleBase::PdosMethod::Mulliken);
    EXPECT_NEAR(weights[0], 1.125, 1.0e-13);
    EXPECT_NEAR(weights[1], -0.125, 1.0e-13);
}

int main(int argc, char** argv)
{
    testing::InitGoogleTest(&argc, argv);
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, processes, threads, rank);
#ifdef __MPI
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    const int one = 1;
    int pool_info[6] = {0};
    Parallel_Global::init_pools(processes, rank, one, one,
        pool_info[0], pool_info[1], pool_info[2], pool_info[3], pool_info[4], pool_info[5]);
#endif
    const int status = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return status;
}
