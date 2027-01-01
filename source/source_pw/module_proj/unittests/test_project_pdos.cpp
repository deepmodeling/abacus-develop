#include "../project_pdos.h"
#include "source_base/parallel_global.h"

#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <vector>

namespace
{
int test_processes = 1;
int test_rank = 0;

// Partition known PW coefficients over G, with padding in the Psi stride.
// Three MPI ranks also exercise a rank with no G vectors in two-row cases.
std::vector<double> project(const std::vector<std::complex<double>>& phi,
                            const std::vector<std::complex<double>>& psi,
                            int ng, int norbitals, int nbands, ModuleBase::PdosMethod method)
{
    std::vector<int> rows;
    for (int ig = 0; ig < ng; ++ig)
    {
        if (ig % test_processes == test_rank) { rows.push_back(ig); }
    }
    const int npw = rows.size();
    const int stride = npw + 2;
    std::vector<std::complex<double>> local_phi(npw * norbitals);
    std::vector<std::complex<double>> local_psi(stride * nbands, 23.0);
    for (int io = 0; io < norbitals; ++io)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            local_phi[io * npw + ig] = phi[io * ng + rows[ig]];
        }
    }
    for (int ib = 0; ib < nbands; ++ib)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            local_psi[ib * stride + ig] = psi[ib * ng + rows[ig]];
        }
    }
    return projectors::project_pdos(local_phi, local_psi.data(), npw, norbitals, nbands, stride, method);
}
} // namespace

TEST(DirectPdos, OrthonormalOrbitalsAndPaddedComplexStates)
{
    const std::vector<std::complex<double>> phi = {1.0, 0.0, 0.0, 1.0};
    const std::complex<double> imaginary(0.0, 0.5);
    const std::vector<std::complex<double>> psi = {1.0, 0.0, imaginary, std::sqrt(0.75)};
    const std::vector<double> weights = project(phi, psi, 2, 2, 2, ModuleBase::PdosMethod::Direct);
    EXPECT_NEAR(weights[0], 1.0, 1.0e-14);
    EXPECT_NEAR(weights[1], 0.0, 1.0e-14);
    EXPECT_NEAR(weights[2], 0.25, 1.0e-14);
    EXPECT_NEAR(weights[3], 0.75, 1.0e-14);
}

TEST(DirectPdos, NonorthogonalOrbitalsKeepRawDirectWeights)
{
    const std::vector<std::complex<double>> phi = {1.0, 0.0, 0.6, 0.8};
    const std::vector<std::complex<double>> psi = {1.0, 0.0};
    const std::vector<double> weights = project(phi, psi, 2, 2, 1, ModuleBase::PdosMethod::Direct);
    EXPECT_NEAR(weights[0], 1.0, 1.0e-14);
    EXPECT_NEAR(weights[1], 0.36, 1.0e-14);
    EXPECT_NEAR(weights[0] + weights[1], 1.36, 1.0e-14);
}

TEST(DirectPdos, DuplicateOrbitalsEachRetainTheirWeight)
{
    const std::vector<std::complex<double>> phi = {1.0, 0.0, 1.0, 0.0};
    const std::vector<std::complex<double>> psi = {1.0, 0.0};
    const std::vector<double> weights = project(phi, psi, 2, 2, 1, ModuleBase::PdosMethod::Direct);
    EXPECT_NEAR(weights[0], 1.0, 1.0e-14);
    EXPECT_NEAR(weights[1], 1.0, 1.0e-14);
}

TEST(DirectPdos, RadialScaleAndOrbitalPhaseCancelInNorm)
{
    const std::complex<double> phase(0.0, 1.0);
    const std::vector<std::complex<double>> phi = {2.0 * phase, 0.0, 1.8 * phase, 2.4 * phase};
    const std::vector<std::complex<double>> psi = {1.0, 0.0};
    const std::vector<double> weights = project(phi, psi, 2, 2, 1, ModuleBase::PdosMethod::Direct);
    EXPECT_NEAR(weights[0], 1.0, 1.0e-14);
    EXPECT_NEAR(weights[1], 0.36, 1.0e-14);
}

TEST(DirectPdos, ConjugateAmplitudesInterfereBeforeSquaring)
{
    const double root = 1.0 / std::sqrt(2.0);
    const std::complex<double> imaginary(0.0, root);
    const std::vector<std::complex<double>> phi = {root, imaginary};
    const std::vector<std::complex<double>> psi = {imaginary, root, root, imaginary};
    const std::vector<double> weights = project(phi, psi, 2, 1, 2, ModuleBase::PdosMethod::Direct);
    EXPECT_NEAR(weights[0], 0.0, 1.0e-14);
    EXPECT_NEAR(weights[1], 1.0, 1.0e-14);
}

TEST(DirectPdos, SmallNonzeroOrbitalNormIsNormalized)
{
    const std::vector<std::complex<double>> phi = {1.0e-12, 0.0};
    const std::vector<std::complex<double>> psi = {1.0, 0.0};
    const std::vector<double> weights = project(phi, psi, 2, 1, 1, ModuleBase::PdosMethod::Direct);
    EXPECT_NEAR(weights[0], 1.0, 1.0e-14);
}

TEST(DirectPdos, IncompleteOrbitalsKeepMissingWeight)
{
    const std::vector<std::complex<double>> phi = {1.0, 0.0};
    const double root = 1.0 / std::sqrt(2.0);
    const std::vector<std::complex<double>> psi = {root, root};
    const std::vector<double> weights = project(phi, psi, 2, 1, 1, ModuleBase::PdosMethod::Direct);
    EXPECT_NEAR(weights[0], 0.5, 1.0e-14);
}

TEST(DirectPdos, InvalidDimensionsAndZeroNormAreDiagnosed)
{
    if (test_processes != 1) { GTEST_SKIP() << "Death tests run only in the one-rank target"; }
    const std::vector<std::complex<double>> empty;
    const std::vector<std::complex<double>> zeros(2, 0.0);
    const std::vector<std::complex<double>> psi = {1.0, 0.0};
    EXPECT_EXIT(projectors::project_pdos(empty, psi.data(), 2, 1, 1, 2, ModuleBase::PdosMethod::Direct),
                testing::ExitedWithCode(1), "");
    EXPECT_EXIT(projectors::project_pdos(zeros, psi.data(), 2, 1, 1, 2, ModuleBase::PdosMethod::Direct),
                testing::ExitedWithCode(1), "");
}

TEST(ProjectPdos, ComplexNonorthogonalOrbitalsUseFullOverlap)
{
    const std::complex<double> imaginary(0.0, 0.6);
    const std::vector<std::complex<double>> phi = {1.0, 0.0, imaginary, 0.8};
    const std::vector<std::complex<double>> psi = {1.0, 0.0, 0.0, 1.0};
    const std::vector<double> mulliken = project(phi, psi, 2, 2, 2, ModuleBase::PdosMethod::Mulliken);
    const std::vector<double> lowdin = project(phi, psi, 2, 2, 2, ModuleBase::PdosMethod::Lowdin);
    for (int ib = 0; ib < 2; ++ib)
    {
        EXPECT_NEAR(mulliken[2 * ib], 1.0 - ib, 1.0e-13);
        EXPECT_NEAR(mulliken[2 * ib + 1], ib, 1.0e-13);
        EXPECT_NEAR(lowdin[2 * ib], 0.9 - 0.8 * ib, 1.0e-13);
        EXPECT_NEAR(lowdin[2 * ib + 1], 0.1 + 0.8 * ib, 1.0e-13);
    }
}

TEST(ProjectPdos, MullikenCanBeNegativeAndLowdinPreservesSubspaceWeight)
{
    const std::vector<std::complex<double>> phi = {1.0, 0.0, 0.0, 0.6, 0.8, 0.0};
    const std::vector<std::complex<double>> psi = {std::sqrt(0.45), -std::sqrt(0.05), std::sqrt(0.5)};
    const std::vector<double> mulliken = project(phi, psi, 3, 2, 1, ModuleBase::PdosMethod::Mulliken);
    const std::vector<double> lowdin = project(phi, psi, 3, 2, 1, ModuleBase::PdosMethod::Lowdin);
    EXPECT_NEAR(mulliken[0], 0.5625, 1.0e-13);
    EXPECT_NEAR(mulliken[1], -0.0625, 1.0e-13);
    EXPECT_GE(lowdin[0], 0.0);
    EXPECT_GE(lowdin[1], 0.0);
    EXPECT_NEAR(lowdin[0] + lowdin[1], 0.5, 1.0e-13);
}

TEST(ProjectPdos, DependentOrbitalsAreRejectedForMetricMethods)
{
    if (test_processes != 1) { GTEST_SKIP() << "Death tests run only on one rank"; }
    const std::vector<std::complex<double>> phi = {1.0, 0.0, 1.0, 0.0};
    const std::vector<std::complex<double>> psi = {1.0, 0.0};
    for (ModuleBase::PdosMethod method : {ModuleBase::PdosMethod::Mulliken, ModuleBase::PdosMethod::Lowdin})
    {
        EXPECT_EXIT(project(phi, psi, 2, 2, 1, method), testing::ExitedWithCode(1), "");
    }
}

TEST(ProjectPdos, EveryMethodKeepsColumnMajorBandAndOrbitalWeights)
{
    const std::complex<double> imaginary(0.0, 1.0);
    const std::vector<std::complex<double>> phi = {
        2.0 * imaginary, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 0.5 * imaginary};
    const std::vector<std::complex<double>> psi = {
        std::sqrt(0.2), imaginary * std::sqrt(0.3), std::sqrt(0.5),
        std::sqrt(0.6), imaginary * std::sqrt(0.1), -std::sqrt(0.3)};
    const std::vector<double> expected = {0.2, 0.3, 0.5, 0.6, 0.1, 0.3};
    for (ModuleBase::PdosMethod method : {ModuleBase::PdosMethod::Direct,
         ModuleBase::PdosMethod::Mulliken, ModuleBase::PdosMethod::Lowdin})
    {
        const std::vector<double> weights = project(phi, psi, 3, 3, 2, method);
        ASSERT_EQ(weights.size(), expected.size());
        for (size_t i = 0; i < expected.size(); ++i)
        {
            EXPECT_NEAR(weights[i], expected[i], 1.0e-14);
        }
    }
}

int main(int argc, char** argv)
{
    testing::InitGoogleTest(&argc, argv);
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, test_processes, threads, test_rank);
#ifdef __MPI
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    const int one = 1;
    int pool_info[6] = {0};
    Parallel_Global::init_pools(test_processes, test_rank, one, one,
                               pool_info[0], pool_info[1], pool_info[2],
                               pool_info[3], pool_info[4], pool_info[5]);
#endif
    const int status = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return status;
}
