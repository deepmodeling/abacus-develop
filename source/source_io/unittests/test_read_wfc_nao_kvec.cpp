#include "read_wfc_nao_fixture.h"
#include "source_base/module_out/filename.h"
#include "source_io/module_wf/read_wfc_nao.h"
#include "source_io/module_wf/write_wfc_nao.h"

#include <complex>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace
{
class CartesianWfcTest : public ReadWfcNaoTest
{
  protected:
    using Point = ModuleBase::Vector3<double>;
    using Points = std::vector<Point>;
    enum class Record
    {
        Normal,
        StaleAlternate,
        WrongOrdinal,
        Truncated
    };

    Parallel_Orbitals para;
    const int nlocal = 3;
    const int nbands = 2;

    void SetUp() override
    {
        ReadWfcNaoTest::SetUp();
        initialize_parallel_orbitals(para, nlocal, nbands);
    }

    const int skip = 1;

    std::vector<std::string> write_records(
        const Points &file,
        const Points &expected,
        const bool binary,
        const int nspin,
        const Record record,
        const std::vector<int> &indices)
    {
        const int nk = file.size();
        const int type = binary ? 2 : 1;
        const int stored_bands = nbands + skip;
        const int rows = nk + 1;
        ModuleBase::matrix energies(rows, stored_bands);
        ModuleBase::matrix weights(rows, stored_bands);
        std::vector<std::string> paths;
        for (int ik = 0; ik < nk; ++ik)
        {
            const int index = record == Record::WrongOrdinal ? ik + 1 : ik;
            const double marker = ik + 0.25;
            energies(index, skip) = marker;
            weights(index, skip) = 0.5;
            const std::complex<double> value(marker, -marker);
            const int count = nlocal * stored_bands;
            std::vector<std::complex<double>> coefficients(count);
            coefficients[nlocal] = value;
            const std::string fixed = ModuleIO::filename_output(binary_test_dir, "wf", "nao", ik,
                    indices, nspin, nk, type, 1, false, 0, -1,
                    /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"", /*spin=*/0);
            paths.push_back(fixed);
            std::string selected = fixed;
            if (record == Record::StaleAlternate)
            {
                ModuleIO::wfc_nao_write2file_complex(
                    fixed, coefficients.data(), nlocal, index, expected[ik], energies, weights, binary, false, "");
                selected = ModuleIO::filename_output(binary_test_dir, "wf", "nao", ik, indices, nspin,
                        nk, type, 2, false, 0, -1,
                        /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"", /*spin=*/0);
                paths.push_back(selected);
            }
            ModuleIO::wfc_nao_write2file_complex(
                selected, coefficients.data(), nlocal, index, file[ik], energies, weights, binary, false, "");
            if (record == Record::Truncated)
            {
                std::ifstream input(selected, std::ios::binary);
                const std::istreambuf_iterator<char> begin(input);
                const std::istreambuf_iterator<char> end;
                const std::string bytes(begin, end);
                input.close();
                const std::size_t length = bytes.size() / 2;
                std::ofstream output(selected, std::ios::binary);
                output.write(bytes.data(), length);
            }
        }
        return paths;
    }

    void check_diagnostics(const std::string &text, const int mismatches, const bool strict)
    {
        const std::string prefix = "Cartesian k-vector mismatch in " + binary_test_dir;
        int count = 0;
        std::size_t pos = text.find(prefix);
        while (pos != std::string::npos)
        {
            ++count;
            const std::size_t next = pos + prefix.size();
            pos = text.find(prefix, next);
        }
        if (mismatches >= 0)
        {
            const int reports = strict && mismatches > 0 ? 1 : mismatches;
            EXPECT_EQ(count, reports) << text;
        }
        if (mismatches > 0)
        {
            for (const char *field : {" at k-point ",
                     "k_file=", "k_expected=", "s=", "residual=", "tolerance=", "symmetry", "KPT order", "lat0"})
            {
                EXPECT_NE(text.find(field), std::string::npos) << text;
            }
        }
    }

    // Exercise both policies on the same files. A negative count denotes
    // structural corruption, which must fail even for a file guess.
    void check(
        const Points &file,
        const Points &expected,
        const bool binary,
        const int nspin,
        const int mismatches,
        const Record record)
    {
        SCOPED_TRACE(
            testing::Message() << "binary=" << binary << " first point=" << file.front()
                               << " last point=" << file.back());
        const int nk = file.size();
        std::vector<int> indices(nk);
        std::iota(indices.begin(), indices.end(), 0);
        std::vector<std::string> paths;
        if (my_rank == 0)
        {
            paths = write_records(file, expected, binary, nspin, record, indices);
        }
        world_barrier();
        for (const bool strict : {true, false})
        {
            psi::Psi<std::complex<double>> psi;
            ModuleBase::matrix ekb(nk, nbands);
            ModuleBase::matrix wg(nk, nbands);
            std::ostringstream log;
            std::streambuf *previous = std::cout.rdbuf(log.rdbuf());
            const bool ok = ModuleIO::read_wfc_nao(
                binary_test_dir, para, psi, ekb, wg, indices, nk, nspin, binary, expected, strict, skip, 0);
            std::cout.rdbuf(previous);
            const bool should_load = mismatches == 0 || (!strict && mismatches > 0);
            EXPECT_EQ(ok, should_load) << log.str();
            if (my_rank == 0)
            {
                const std::string text = log.str();
                check_diagnostics(text, mismatches, strict);
            }
            if (ok)
            {
                for (int ik = 0; ik < nk; ++ik)
                {
                    const double marker = ik + 0.25;
                    EXPECT_DOUBLE_EQ(ekb(ik, 0), marker);
                    EXPECT_DOUBLE_EQ(wg(ik, 0), 0.5);
                    if (my_rank == 0)
                    {
                        const std::complex<double> value(marker, -marker);
                        EXPECT_EQ(psi(ik, 0, 0), value);
                    }
                }
            }
        }
        if (my_rank == 0)
        {
            for (const std::string &path : paths)
            {
                std::remove(path.c_str());
            }
        }
    }
};

TEST_F(CartesianWfcTest, GammaAndChangeOfLatticeUnits)
{
    const Point gamma;
    const Point floor(1e-12, 0, 0);
    const Point above(1.01e-12, 0, 0);
    const Point cutoff(1e-6, 0, 0);
    const Point tiny(1.01e-6, 0, 0);
    const double fraction = 1.0 / 3.0;
    const Point third(fraction, 0, 0);
    const Point tilted(-0.123456789, 0.234567891, 0.345678912);
    const double scale = 10.2 / 1.8897268778;
    const Points original = {gamma, third, tilted, gamma};
    const Points rescaled = {gamma, third / scale, tilted / scale, gamma};
    for (const bool binary : {true, false})
    {
        check(original, original, binary, 1, 0, Record::Normal);
        check(original, rescaled, binary, 1, 0, Record::Normal);
        check({floor, gamma}, {gamma, cutoff}, binary, 1, 0, Record::Normal);
        check({above}, {gamma}, binary, 1, 1, Record::Normal);
        check({cutoff}, {cutoff}, binary, 1, 1, Record::Normal);
        check({tiny}, {tiny}, binary, 1, 0, Record::Normal);
    }
}

TEST_F(CartesianWfcTest, SinglePositiveScaleAcrossSpins)
{
    const Point x(1, 0, 0);
    const Point y(0, 1, 0);
    const Point z(0, 0, 1);
    const Point minus_x(-1, 0, 0);
    const Point zero;
    const Point twice(2, 0, 0);
    const Point tilted(1, 1, 1);
    const Points wrong = {{2, 1, 1}, {1, 2, 1}, {1, 1, 2}};
    for (const bool binary : {true, false})
    {
        for (const Point &point : wrong)
        {
            check({point}, {tilted}, binary, 1, 1, Record::Normal);
        }
        check({zero, y}, {x, y}, binary, 1, 2, Record::Normal);
        check({minus_x, x}, {x, minus_x}, binary, 1, 2, Record::Normal);
        check({x, twice}, {x, x}, binary, 1, 1, Record::Normal);
        check({x, z, twice, z}, {x, z, x, z}, binary, 2, 1, Record::Normal);
        check({y}, {x}, binary, 1, 1, Record::StaleAlternate);
        const double below = binary ? 1.000000009 : 1.0000001;
        const double above = binary ? 1.000000011 : 1.0000003;
        const Point inside(below, 0, 0);
        const Point outside(above, 0, 0);
        check({x, inside}, {x, x}, binary, 1, 0, Record::Normal);
        check({x, outside}, {x, x}, binary, 1, 1, Record::Normal);
    }
}

TEST_F(CartesianWfcTest, InvalidRecordsFailInBothModes)
{
    const Point x(1, 0, 0);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const Point invalid(nan, 0, 0);
    for (const bool binary : {true, false})
    {
        check({x, x}, {x}, binary, 1, -1, Record::Normal);
        check({invalid}, {x}, binary, 1, -1, Record::Normal);
        check({x}, {invalid}, binary, 1, -1, Record::Normal);
        check({x}, {x}, binary, 1, -1, Record::WrongOrdinal);
        check({x}, {x}, binary, 1, -1, Record::Truncated);
    }
}
} // namespace
