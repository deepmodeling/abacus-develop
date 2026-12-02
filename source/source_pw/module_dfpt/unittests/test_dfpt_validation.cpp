#include "source_pw/module_dfpt/dfpt_validation.h"

#include "gtest/gtest.h"

#include <iostream>
#include <limits>
#include <string>

namespace
{
void expect_rejected(
    const ModuleBase::matrix &weights, const ModuleBase::matrix &eigenvalues, const std::string &diagnostic)
{
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleDFPT::validate_insulating_occupations(weights, eigenvalues);
        },
        ::testing::ExitedWithCode(1), diagnostic);
}
} // namespace

TEST(DFPTValidation, UnconvergedScfCannotStartResponse)
{
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleDFPT::validate_scf_convergence(false);
        },
        ::testing::ExitedWithCode(1), "ground-state SCF did not converge");
    EXPECT_NO_THROW(ModuleDFPT::validate_scf_convergence(true));
}

TEST(DFPTValidation, FixedOccupationsCannotCutADegenerateTriplet)
{
    // The low-cutoff GaAs counterexample: two of three equal-energy
    // states are occupied. Integer weights do not make this an insulator.
    ModuleBase::matrix weights(1, 3);
    ModuleBase::matrix eigenvalues(1, 3);
    weights(0, 0) = 0.25;
    weights(0, 1) = 0.25;
    expect_rejected(weights, eigenvalues, "insulating occupied subspace");
}

TEST(DFPTValidation, FullyOccupiedDegenerateMultipletIsAllowed)
{
    ModuleBase::matrix weights(1, 4);
    ModuleBase::matrix eigenvalues(1, 4);
    for (int band = 0; band < 3; ++band)
    {
        weights(0, band) = 0.25;
        eigenvalues(0, band) = -1.0;
    }
    eigenvalues(0, 3) = 0.5;
    EXPECT_NO_THROW(ModuleDFPT::validate_insulating_occupations(weights, eigenvalues));
}

TEST(DFPTValidation, ResolvedSmallGapIsAllowed)
{
    ModuleBase::matrix weights(1, 2);
    ModuleBase::matrix eigenvalues(1, 2);
    weights(0, 0) = 1.0;
    eigenvalues(0, 1) = 1.0e-8;
    EXPECT_NO_THROW(ModuleDFPT::validate_insulating_occupations(weights, eigenvalues));
}

TEST(DFPTValidation, OccupiedEmptyInversionIsRejected)
{
    ModuleBase::matrix weights(1, 2);
    ModuleBase::matrix eigenvalues(1, 2);
    weights(0, 0) = 1.0;
    eigenvalues(0, 0) = 1.0;
    expect_rejected(weights, eigenvalues, "insulating occupied subspace");
}

TEST(DFPTValidation, FractionalOccupationIsRejected)
{
    ModuleBase::matrix weights(1, 3);
    ModuleBase::matrix eigenvalues(1, 3);
    weights(0, 0) = 0.25;
    weights(0, 1) = 0.125;
    expect_rejected(weights, eigenvalues, "fractional band occupation");
}

TEST(DFPTValidation, IndirectBandOverlapIsRejected)
{
    ModuleBase::matrix weights(2, 2);
    ModuleBase::matrix eigenvalues(2, 2);
    weights(0, 0) = 0.25;
    weights(1, 0) = 0.75;
    eigenvalues(0, 0) = -1.0;
    eigenvalues(0, 1) = 1.0;
    eigenvalues(1, 0) = 2.0;
    eigenvalues(1, 1) = 3.0;
    expect_rejected(weights, eigenvalues, "indirect gap is closed");
}

TEST(DFPTValidation, NegligibleSmearingTailsKeepTheInsulatorLimit)
{
    ModuleBase::matrix weights(1, 4);
    ModuleBase::matrix eigenvalues(1, 4);
    weights(0, 0) = 0.25;
    weights(0, 1) = 0.2499;
    weights(0, 2) = 1.0e-8;
    eigenvalues(0, 0) = -2.0;
    eigenvalues(0, 1) = -0.2;
    eigenvalues(0, 2) = 0.3;
    eigenvalues(0, 3) = 0.3;
    EXPECT_NO_THROW(ModuleDFPT::validate_insulating_occupations(weights, eigenvalues));
}

TEST(DFPTValidation, UncomputedConductionBandsAreAllowed)
{
    ModuleBase::matrix weights(1, 2);
    ModuleBase::matrix eigenvalues(1, 2);
    weights(0, 0) = 0.5;
    weights(0, 1) = 0.5;
    eigenvalues(0, 0) = -2.0;
    eigenvalues(0, 1) = -1.0;
    EXPECT_NO_THROW(ModuleDFPT::validate_insulating_occupations(weights, eigenvalues));
    const ModuleBase::matrix empty;
    EXPECT_NO_THROW(ModuleDFPT::validate_insulating_occupations(empty, empty));
}

TEST(DFPTValidation, MismatchedBandDataIsRejected)
{
    const ModuleBase::matrix weights(1, 2);
    const ModuleBase::matrix eigenvalues(1, 1);
    expect_rejected(weights, eigenvalues, "matrix shapes differ");
}

TEST(DFPTValidation, NonfiniteBandDataIsRejected)
{
    ModuleBase::matrix weights(1, 2);
    ModuleBase::matrix eigenvalues(1, 2);
    weights(0, 0) = 1.0;
    eigenvalues(0, 1) = std::numeric_limits<double>::quiet_NaN();
    expect_rejected(weights, eigenvalues, "invalid band occupation or eigenvalue");
}

TEST(DFPTValidation, GammaSymmetryReductionIsAllowed)
{
    const ModuleBase::Vector3<double> gamma;
    EXPECT_NO_THROW(ModuleDFPT::validate_response_symmetry(gamma, true));
}

TEST(DFPTValidation, NonGammaFullMeshRemainsAllowed)
{
    const ModuleBase::Vector3<double> generic(0.173, 0.219, -0.321);
    EXPECT_NO_THROW(ModuleDFPT::validate_response_symmetry(generic, false));
}

TEST(DFPTValidation, NonGammaReducedMeshWithoutTheOriginalFullListIsRejected)
{
    const ModuleBase::Vector3<double> x_point(0.5, 0.0, 0.0);
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleDFPT::validate_response_symmetry(x_point, true);
        },
        ::testing::ExitedWithCode(1), "use symmetry -1");
}

TEST(DFPTValidation, ShiftedBandRequestUsesTheActualCapacity)
{
    // Unit cubic reciprocal lattice, |G|^2 <= 1: Gamma has 7 PWs,
    // whereas k+q=(1/2,0,0) has only 2. The occupied state still fits.
    int gamma_capacity = 0;
    int shifted_capacity = 0;
    for (int x = -1; x <= 1; ++x)
    {
        for (int y = -1; y <= 1; ++y)
        {
            for (int z = -1; z <= 1; ++z)
            {
                const double gamma_norm = x * x + y * y + z * z;
                const double shifted_x = x + 0.5;
                const double shifted_norm = shifted_x * shifted_x + y * y + z * z;
                gamma_capacity += gamma_norm <= 1.0;
                shifted_capacity += shifted_norm <= 1.0;
            }
        }
    }
    ASSERT_EQ(gamma_capacity, 7);
    ASSERT_EQ(shifted_capacity, 2);
    const int gamma_bands = ModuleDFPT::response_band_count(3, 1, gamma_capacity);
    const int shifted_bands = ModuleDFPT::response_band_count(3, 1, shifted_capacity);
    const int occupied_only = ModuleDFPT::response_band_count(3, 2, shifted_capacity);
    EXPECT_EQ(gamma_bands, 3);
    EXPECT_EQ(shifted_bands, 2);
    EXPECT_EQ(occupied_only, 2);
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleDFPT::response_band_count(3, 3, shifted_capacity);
        },
        ::testing::ExitedWithCode(1), "cannot hold all occupied states");
}

TEST(DFPTValidation, CrossMeshBandOverlapIsRejected)
{
    // Both meshes are separately gapped, but k+q's empty state is
    // below k's occupied state: the Sternheimer complement is unsafe.
    const std::vector<std::vector<double>> k = {{1.0, 2.0}};
    const std::vector<std::vector<double>> kq = {{-2.0, -1.0}};
    EXPECT_NO_THROW(ModuleDFPT::validate_response_spectra(k, 1));
    EXPECT_NO_THROW(ModuleDFPT::validate_response_spectra(kq, 1));
    const std::vector<std::vector<double>> combined = {k[0], kq[0]};
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleDFPT::validate_response_spectra(combined, 1);
        },
        ::testing::ExitedWithCode(1), "occupied/empty");
}

TEST(DFPTValidation, JointSpectrumUsesOnlyComputedEmptyBands)
{
    // The second leg has no computed conduction state. Zero padding
    // would falsely put an empty state below the 1.0 Ry occupied edge.
    const std::vector<std::vector<double>> spectra = {{1.0, 2.0, 3.0}, {0.5}};
    EXPECT_NO_THROW(ModuleDFPT::validate_response_spectra(spectra, 1));
    const std::vector<std::vector<double>> short_spectrum = {{-1.0}};
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleDFPT::validate_response_spectra(short_spectrum, 2);
        },
        ::testing::ExitedWithCode(1), "fewer states than occupied bands");
}
