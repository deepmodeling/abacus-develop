/** @file test_lr_state_io.cpp
 * @brief Check LR eigenstate file precision and collective I/O diagnostics.
 */
#include "../nacv_tools.h"
#include "source_base/parallel_cell.h"
#include <complex>
#include <cstdio>
#include <fstream>
#include <gtest/gtest.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#ifndef _WIN32
#include <unistd.h>
#endif

namespace
{
template <typename T>
void expect_file_values(const std::string &filename, const std::vector<T> &expected)
{
    std::ifstream input(filename);
    ASSERT_TRUE(input.is_open()) << filename;
    for (const T &reference : expected)
    {
        T actual{};
        input >> actual;
        ASSERT_FALSE(input.fail()) << filename;
        EXPECT_EQ(actual, reference);
    }
    input >> std::ws;
    EXPECT_TRUE(input.eof()) << filename;
}

/** @brief Give each writer test its own filenames in the gtest scratch directory. */
class NacvIoTest : public ::testing::Test
{
  protected:
    std::ostringstream output;
    std::string directory;
    std::string label;
    std::string suffix;
    std::string energy_filename;
    std::vector<std::string> amplitude_filenames;

    void SetUp() override
    {
        directory = ::testing::TempDir();
        label = "nacv_";
        label += ::testing::UnitTest::GetInstance()->current_test_info()->name();
        suffix = "_g2";
        energy_filename = directory + "Excitation_Energy_" + label + suffix + ".dat";
        for (int rank = 0; rank < 2; ++rank)
        {
            const std::string filename =
                directory + "Excitation_Amplitude_" + label + suffix + "_" + std::to_string(rank + 1) + ".dat";
            amplitude_filenames.push_back(filename);
        }
    }

    void TearDown() override
    {
        std::remove(energy_filename.c_str());
        for (const std::string &filename : amplitude_filenames)
        {
            std::remove(filename.c_str());
        }
    }
};
} // namespace

TEST_F(NacvIoTest, RealStatesRoundTripAtDoublePrecision)
{
    const std::vector<double> energies{1.1234567890123457, 5e-11, 1e-10};
    const std::vector<double> amplitudes{
        0.12345678901234568, -0.9876543210987654, 1.2345678901234568e-9, 5e-11, -5e-11, 1e-10, -1e-10, 1e-30, 0.0};
    const double *const energy_data = energies.data();
    const double *const amplitude_data = amplitudes.data();
    LR::write_nac_states(directory, label, suffix, 0, energy_data, amplitude_data, 3, 3, output);
    EXPECT_NE(output.str().find("Write file: " + energy_filename), std::string::npos);
    EXPECT_NE(output.str().find("Write file: " + amplitude_filenames[0]), std::string::npos);
    expect_file_values(energy_filename, energies);
    expect_file_values(amplitude_filenames[0], amplitudes);
}

TEST_F(NacvIoTest, ComplexStatesKeepRealAndImaginaryComponents)
{
    const std::vector<double> energies{0.12345678901234568, 0.9876543210987654};
    const std::vector<std::complex<double>> amplitudes{{0.12345678901234568, -0.9876543210987654},
        {-0.3333333333333333, 0.7777777777777778}, {5e-11, -1e-10}, {1e-30, -5e-11}};
    const double *const energy_data = energies.data();
    const std::complex<double> *const amplitude_data = amplitudes.data();
    LR::write_nac_states(directory, label, suffix, 0, energy_data, amplitude_data, 2, 2, output);
    expect_file_values(energy_filename, energies);
    expect_file_values(amplitude_filenames[0], amplitudes);
}

TEST_F(NacvIoTest, NonwriterPreservesTheWriterEnergyFile)
{
    {
        std::ofstream output(energy_filename);
        ASSERT_TRUE(output.is_open());
        output << "0.125\n";
    }
    const std::vector<double> energies{1.5};
    const std::vector<double> amplitudes{-0.5};
    const double *const energy_data = energies.data();
    const double *const amplitude_data = amplitudes.data();
    LR::write_nac_states(directory, label, suffix, 1, energy_data, amplitude_data, 1, 1, output);
    const std::vector<double> original_energies{0.125};
    expect_file_values(energy_filename, original_energies);
    expect_file_values(amplitude_filenames[1], amplitudes);
    std::ifstream other_rank(amplitude_filenames[0]);
    EXPECT_FALSE(other_rank.is_open());
}

TEST_F(NacvIoTest, EmptyLocalAmplitudeWindowProducesAnEmptyRecord)
{
    const double energies[]{0.5, 1.0};
    const double unused_amplitude = 7.0;
    LR::write_nac_states(directory, label, suffix, 1, energies, &unused_amplitude, 0, 2, output);
    const std::vector<double> empty;
    expect_file_values(amplitude_filenames[1], empty);
    std::ifstream energy_file(energy_filename);
    EXPECT_FALSE(energy_file.is_open());
}

TEST(NacvIoMpi, ReportsEveryCompletedRankFileToTheWriterLog)
{
    const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
    const int rank = domain.rank();
    const int processes = domain.size();
    const std::string directory = ::testing::TempDir();
    const std::string label = "collective_nacv_io";
    const std::string suffix = "_g1";
    const double energies[]{0.125};
    const double amplitudes[]{5e-11};
    std::ostringstream output;
    LR::write_nac_states(directory, label, suffix, rank, energies, amplitudes, 1, 1, output);
    const std::string energy = directory + "Excitation_Energy_" + label + suffix + ".dat";
    if (rank == 0)
    {
        EXPECT_NE(output.str().find("Write file: " + energy), std::string::npos);
        for (int process = 0; process < processes; ++process)
        {
            const int output_rank = process + 1;
            const std::string amplitude =
                directory + "Excitation_Amplitude_" + label + suffix + "_" + std::to_string(output_rank) + ".dat";
            EXPECT_NE(output.str().find("Write file: " + amplitude), std::string::npos);
        }
        std::remove(energy.c_str());
    }
    else
    {
        EXPECT_TRUE(output.str().empty());
    }
    const int output_rank = rank + 1;
    const std::string amplitude =
        directory + "Excitation_Amplitude_" + label + suffix + "_" + std::to_string(output_rank) + ".dat";
    std::remove(amplitude.c_str());
}

TEST_F(NacvIoTest, RejectsAnOpenFailureWithoutReportingSuccess)
{
    {
        std::ofstream existing(energy_filename);
        existing << "sentinel\n";
    }
    const std::string invalid_directory = energy_filename + "/";
    const double energies[]{0.125};
    const double amplitudes[]{0.25};
    EXPECT_THROW(
        LR::write_nac_states(invalid_directory, label, suffix, 0, energies, amplitudes, 1, 1, output),
        std::runtime_error);
    EXPECT_TRUE(output.str().empty());
}

#ifndef _WIN32
TEST(NacvIoMpi, ReportsOneRankWriteFailureOnEveryRank)
{
    const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
    const int processes = domain.size();
    if (processes < 2)
    {
        GTEST_SKIP() << "Requires a nonwriter rank";
    }
    const int rank = domain.rank();
    const std::string directory = ::testing::TempDir();
    const std::string label = "collective_nacv_failure";
    const std::string suffix = "_g1";
    const std::string energy = directory + "Excitation_Energy_" + label + suffix + ".dat";
    const int output_rank = rank + 1;
    const std::string amplitude =
        directory + "Excitation_Amplitude_" + label + suffix + "_" + std::to_string(output_rank) + ".dat";
    const bool failing_rank = output_rank == processes;
    int setup_failure = 0;
    if (failing_rank)
    {
        setup_failure = ::symlink("/dev/full", amplitude.c_str()) != 0;
    }
    ASSERT_EQ(domain.max(setup_failure), 0);

    const double energies[]{0.125};
    const double amplitudes[]{0.25};
    std::ostringstream output;
    EXPECT_THROW(
        LR::write_nac_states(directory, label, suffix, rank, energies, amplitudes, 1, 1, output), std::runtime_error);
    EXPECT_TRUE(output.str().empty());
    std::remove(amplitude.c_str());
    if (rank == 0)
    {
        std::remove(energy.c_str());
    }
}

TEST_F(NacvIoTest, DetectsBufferedWriteFailureBeforeReportingSuccess)
{
    ASSERT_EQ(::symlink("/dev/full", energy_filename.c_str()), 0);
    const double energies[]{0.125};
    const double amplitudes[]{0.25};
    EXPECT_THROW(
        LR::write_nac_states(directory, label, suffix, 0, energies, amplitudes, 1, 1, output), std::runtime_error);
    EXPECT_TRUE(output.str().empty());
}
#endif
