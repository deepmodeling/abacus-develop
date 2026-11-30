#include "source_lcao/module_lr/utils/lr_util_print.h"

#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <string>
#include <unistd.h>

#include <gtest/gtest.h>

TEST(LRUtilPrint, ExcitationEnergyFileRoundTripsDoublePrecision)
{
    constexpr int nstates = 2;
    // At 16 significant digits, the next double above 1.0 rounds to 1.0.
    const std::array<double, nstates> energies = {std::nextafter(1.0, 2.0), 1e-12};
    const std::string filename = testing::TempDir() + "lr_excitation_energies_" + std::to_string(getpid()) + ".dat";
    EXPECT_TRUE(LR_Util::write_excitation_energy_file(filename, energies.data(), nstates));

    std::array<double, nstates> restored{};
    std::ifstream input(filename);
    EXPECT_TRUE(static_cast<bool>(input >> restored[0] >> restored[1]));
    input.close();
    EXPECT_EQ(std::remove(filename.c_str()), 0);
    EXPECT_EQ(restored, energies);
}

TEST(LRUtilPrint, ValueIoReportsFailedStreams)
{
    const std::string filename = testing::TempDir() + "lr_excitation_values_" + std::to_string(getpid()) + ".dat";
    const std::array<std::complex<double>, 4> values = {{{0.5, -0.25}, {0.0, 0.0}, {1.0, 0.0}, {0.0, 0.125}}};
    std::array<std::complex<double>, 4> restored{};
    ASSERT_EQ(LR_Util::write_value(filename, 8, values.data(), 2, 2), 4);
    EXPECT_EQ(LR_Util::read_value(filename, restored.data(), 2, 2), 4);
    EXPECT_EQ(restored, values);
    for (const std::string payload : {"(0.5,-0.25) (0,0) (1,0)", "(0.5,-0.25) (0,0) (1,0) invalid"})
    {
        std::ofstream output(filename);
        output << payload;
        output.close();
        EXPECT_EQ(LR_Util::read_value(filename, restored.data(), 2, 2), -1);
    }
    EXPECT_EQ(std::remove(filename.c_str()), 0);
    EXPECT_EQ(LR_Util::read_value(filename, restored.data(), 2, 2), -1);
    const std::string directory = testing::TempDir();
    EXPECT_EQ(LR_Util::write_value(directory, 8, values.data(), 2, 2), -1);
}

TEST(LRUtilPrint, BandFirstWavefunctionRoundTripsCoefficients)
{
    const std::string stem = testing::TempDir() + "lr_band_first_" + std::to_string(getpid());
    const std::array<double, 4> coefficients = {0.25, 0.5, 0.0, -0.125};
    LR_Util::write_psi_bandfirst(coefficients.data(), 2, 1, 2, stem, 0);
    const psi::Psi<double> first = LR_Util::read_psi_bandfirst<double>(stem, 0);
    ASSERT_EQ(first.size(), coefficients.size());
    EXPECT_FALSE(first.get_k_first());
    EXPECT_EQ(first.get_nbands(), 2);
    EXPECT_EQ(first.get_nk(), 1);
    EXPECT_EQ(first.get_nbasis(), 2);
    for (std::size_t i = 0; i < first.size(); ++i)
    {
        EXPECT_EQ(first.get_pointer()[i], coefficients[i]);
    }

    LR_Util::write_psi_bandfirst(first, stem, 1);
    const psi::Psi<double> second = LR_Util::read_psi_bandfirst<double>(stem, 1);
    ASSERT_EQ(second.size(), coefficients.size());
    for (std::size_t i = 0; i < second.size(); ++i)
    {
        EXPECT_EQ(second.get_pointer()[i], coefficients[i]);
    }
    EXPECT_EQ(std::remove((stem + "_0.dat").c_str()), 0);
    EXPECT_EQ(std::remove((stem + "_1.dat").c_str()), 0);
}
