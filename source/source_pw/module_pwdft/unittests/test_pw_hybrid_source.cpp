#include "source_base/matrix.h"
#include "source_pw/module_pwdft/pw_hybrid_source.h"

#include "gtest/gtest.h"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

namespace
{
std::vector<pw::ExxSourceHeader> source_headers(int nspin)
{
    const int nks = nspin == 2 ? 4 : 2;
    std::vector<pw::ExxSourceHeader> headers(nks);
    for (int iq = 0; iq < nks; ++iq)
    {
        pw::ExxSourceHeader &header = headers[iq];
        header.ik = iq + 1;
        header.nks = nks;
        header.npw = 100;
        header.nbands = 3;
        header.kvec_c[0] = 0.123456789123456 * (iq % 2);
        header.weight = nspin == 1 ? 1.0 : 0.5;
    }
    if (nspin == 4)
    {
        headers[0].weight = 0.25;
        headers[1].weight = 0.75;
    }
    return headers;
}

std::string eig_occ(int nspin, double second_occ)
{
    const std::vector<pw::ExxSourceHeader> headers = source_headers(nspin);
    std::ostringstream out;
    out << "# ABACUS version: test\n# Written at 2026-01-01 00:00:00\n# Ionic_Step 1\n"
        << " Electronic state energy (eV) and occupations\n Spin number " << nspin << '\n';
    for (int iq = 0; iq < headers.size(); ++iq)
    {
        const pw::ExxSourceHeader &header = headers[iq];
        out << " spin=" << iq / 2 + 1 << " k-point=" << iq % 2 + 1 << "/2 Cartesian=" << std::setprecision(8)
            << header.kvec_c[0] << " 0 0 (100 plane wave)\n";
        out << "1 -1 " << header.weight << "\n2 0 " << header.weight * second_occ << "\n3 1 0\n\n";
    }
    return out.str();
}
} // namespace

TEST(PWHybridSource, ReadsExistingWeightedOccupationsForBothSpins)
{
    for (int nspin = 1; nspin <= 2; ++nspin)
    {
        const std::vector<pw::ExxSourceHeader> headers = source_headers(nspin);
        std::istringstream in(eig_occ(nspin, 0.125));
        ModuleBase::matrix weights;
        pw::read_exx_source_occupations(in, headers, nspin, "fixed", weights);
        EXPECT_EQ(weights.nr, headers.size());
        EXPECT_EQ(weights.nc, 3);
        EXPECT_DOUBLE_EQ(weights(1, 1), headers[1].weight * 0.125);
    }
}

TEST(PWHybridSource, SpinorOccupations)
{
    std::vector<pw::ExxSourceHeader> headers = source_headers(4);
    ModuleBase::matrix weights;
    std::istringstream fixed(eig_occ(4, 0.125));
    pw::read_exx_source_occupations(fixed, headers, 4, "fixed", weights);
    ASSERT_EQ(weights.nr, 2);
    ASSERT_EQ(weights.nc, 3);
    EXPECT_DOUBLE_EQ(weights(0, 1), 0.25 * 0.125);
    EXPECT_DOUBLE_EQ(weights(1, 1), 0.75 * 0.125);

    // The frozen operator must use the signed, k-weighted values without clipping.
    for (const char *method : {"mp", "mp2"})
    {
        SCOPED_TRACE(method);
        std::istringstream negative(eig_occ(4, -0.03125));
        pw::read_exx_source_occupations(negative, headers, 4, method, weights);
        EXPECT_DOUBLE_EQ(weights(1, 1), -0.75 * 0.03125);
    }
    for (const char *method : {"mp", "mp2", "mv", "cold"})
    {
        SCOPED_TRACE(method);
        std::istringstream source(eig_occ(4, 1.03125));
        pw::read_exx_source_occupations(source, headers, 4, method, weights);
        EXPECT_DOUBLE_EQ(weights(1, 1), 0.75 * 1.03125);
    }

    std::istringstream negative(eig_occ(4, -0.03125));
    EXPECT_THROW(pw::read_exx_source_occupations(negative, headers, 4, "mv", weights), std::runtime_error);
    std::istringstream excess(eig_occ(4, 1.03125));
    EXPECT_THROW(pw::read_exx_source_occupations(excess, headers, 4, "fixed", weights), std::runtime_error);
    headers[1].weight = 0.8;
    std::istringstream unnormalized(eig_occ(4, 0.125));
    EXPECT_THROW(pw::read_exx_source_occupations(unnormalized, headers, 4, "fixed", weights), std::runtime_error);
}

TEST(PWHybridSource, RejectsInvalidExistingOccupationFiles)
{
    const std::vector<pw::ExxSourceHeader> headers = source_headers(1);
    ModuleBase::matrix weights;
    const std::string saved = eig_occ(1, 0.125);
    std::istringstream truncated(saved.substr(0, saved.size() - 6));
    EXPECT_THROW(pw::read_exx_source_occupations(truncated, headers, 1, "fixed", weights), std::runtime_error);
    std::istringstream trailing(saved + saved);
    EXPECT_THROW(pw::read_exx_source_occupations(trailing, headers, 1, "fixed", weights), std::runtime_error);
    std::istringstream wrong_spin(saved);
    EXPECT_THROW(pw::read_exx_source_occupations(wrong_spin, headers, 2, "fixed", weights), std::runtime_error);
    std::vector<pw::ExxSourceHeader> changed = headers;
    changed[1].kvec_c[0] += 0.1;
    std::istringstream wrong_coordinates(saved);
    EXPECT_THROW(pw::read_exx_source_occupations(wrong_coordinates, changed, 1, "fixed", weights), std::runtime_error);
    std::istringstream negative(eig_occ(1, -0.25));
    EXPECT_THROW(pw::read_exx_source_occupations(negative, headers, 1, "fixed", weights), std::runtime_error);
}

TEST(PWHybridSource, RejectsDifferentMeshesInSpinChannels)
{
    std::vector<pw::ExxSourceHeader> headers = source_headers(2);
    headers[2].kvec_c[0] = 0.2;
    std::string saved = eig_occ(2, 0.125);
    const std::string original = "spin=2 k-point=1/2 Cartesian=0";
    const std::size_t location = saved.find(original);
    ASSERT_NE(location, std::string::npos);
    saved.replace(location, original.size(), "spin=2 k-point=1/2 Cartesian=0.2");
    std::istringstream in(saved);
    ModuleBase::matrix weights;
    EXPECT_THROW(pw::read_exx_source_occupations(in, headers, 2, "fixed", weights), std::runtime_error);
}

TEST(PWHybridSource, ReadsExistingBinaryWavefunctionHeader)
{
    // Native binary record layout from write_wfc_pw; no new wavefunction format.
    std::ostringstream out(std::ios::binary);
    const int record = 72;
    const int ik = 1;
    const int nks = 2;
    const int npw = 1;
    const int nbands = 3;
    const double coordinate = 0.123456789123456;
    const double weight = 1;
    const double cutoff = 10;
    const double lattice = 5;
    const double tpiba = 1.256637061435917;
    out.write(reinterpret_cast<const char *>(&record), sizeof(record));
    out.write(reinterpret_cast<const char *>(&ik), sizeof(ik));
    out.write(reinterpret_cast<const char *>(&nks), sizeof(nks));
    for (int axis = 0; axis < 3; ++axis)
    {
        out.write(reinterpret_cast<const char *>(&coordinate), sizeof(coordinate));
    }
    out.write(reinterpret_cast<const char *>(&weight), sizeof(weight));
    out.write(reinterpret_cast<const char *>(&npw), sizeof(npw));
    out.write(reinterpret_cast<const char *>(&nbands), sizeof(nbands));
    out.write(reinterpret_cast<const char *>(&cutoff), sizeof(cutoff));
    out.write(reinterpret_cast<const char *>(&lattice), sizeof(lattice));
    out.write(reinterpret_cast<const char *>(&tpiba), sizeof(tpiba));
    out.write(reinterpret_cast<const char *>(&record), sizeof(record));
    std::string saved = out.str();
    saved.resize(160 + 8 + 12 * npw + nbands * (8 + 16 * npw), '\0');
    std::istringstream in(saved, std::ios::binary);
    const pw::ExxSourceHeader header = pw::read_exx_source_header(in, 1);
    EXPECT_EQ(header.nbands, 3);
    EXPECT_DOUBLE_EQ(header.kvec_c[0], coordinate);
    EXPECT_DOUBLE_EQ(header.weight, weight);
    std::istringstream truncated(saved.substr(0, saved.size() - 1), std::ios::binary);
    EXPECT_THROW(pw::read_exx_source_header(truncated, 1), std::runtime_error);
    saved[0] = 0;
    std::istringstream invalid(saved, std::ios::binary);
    EXPECT_THROW(pw::read_exx_source_header(invalid, 1), std::runtime_error);
}

namespace
{
std::string occ_dir()
{
    std::string path = testing::TempDir() + "abacus-exx-XXXXXX";
    if (::mkdtemp(&path[0]) == nullptr)
    {
        throw std::runtime_error("Could not create EXX test directory");
    }
    path += '/';
    return path;
}
} // namespace

TEST(PWHybridSource, ReadsFixedNameForModeZero)
{
    const std::string dir = occ_dir();
    std::ofstream(dir + "eig_occ.txt") << eig_occ(1, 0.125);
    std::ofstream(dir + "eig_occg2.txt") << eig_occ(1, 0.125);
    std::ifstream in;
    EXPECT_EQ(pw::open_exx_occ(dir, 0, &in), 0);
    std::remove((dir + "eig_occ.txt").c_str());
    std::remove((dir + "eig_occg2.txt").c_str());
    std::remove(dir.c_str());
}

TEST(PWHybridSource, ReadsNumberedSourceForModeTwo)
{
    const std::string dir = occ_dir();
    std::ofstream(dir + "eig_occg12.txt") << "# Iteration 3\n" << eig_occ(1, 0.125);
    std::ofstream(dir + "eig_occ.txt") << eig_occ(1, 0.125);
    std::ifstream in;
    EXPECT_EQ(pw::open_exx_occ(dir, 2, &in), 12);
    EXPECT_EQ(pw::read_occ_iter(in), 3);
    std::remove((dir + "eig_occ.txt").c_str());
    std::remove((dir + "eig_occg12.txt").c_str());
    std::remove(dir.c_str());
}

TEST(PWHybridSource, RejectsMissingIteration)
{
    std::istringstream in(eig_occ(1, 0.125));
    EXPECT_THROW(pw::read_occ_iter(in), std::runtime_error);
}

TEST(PWHybridSource, RejectsZeroIteration)
{
    std::istringstream in("# Ionic_Step 3\n# Iteration 0\n" + eig_occ(1, 0.125));
    EXPECT_THROW(pw::read_occ_iter(in), std::runtime_error);
}

TEST(PWHybridSource, RejectsMissingAndElectronicSuffix)
{
    const std::string dir = occ_dir();
    std::ifstream in;
    EXPECT_THROW(pw::open_exx_occ(dir, -1, &in), std::runtime_error);
    std::ofstream(dir + "eig_occg1e2.txt") << eig_occ(1, 0.125);
    EXPECT_THROW(pw::open_exx_occ(dir, -1, &in), std::runtime_error);
    std::remove((dir + "eig_occg1e2.txt").c_str());
    std::remove(dir.c_str());
}
