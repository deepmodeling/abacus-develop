#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <stdexcept>

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include "../write_pdos_text.h"
#include "source_base/global_variable.h"
#include "source_cell/unitcell.h"

// Build a minimal UnitCell for a single Si atom with one s and one p
// zeta: nwl=1, nw=4, iw2l={0,1,1,1}, iw2m={0,0,1,2} (p: m=0,+1,-1).
// Index arrays (iat2it/iat2ia/iat2iwt/itia2iat) are filled by hand so the
// test only needs the UnitCell/Atom constructor/destructor, not the full
// source_cell library.
static UnitCell* make_si_ucell()
{
    UnitCell* ucell = new UnitCell;
    ucell->ntype = 1;
    ucell->nat = 1;
    ucell->atoms = new Atom[1];
    ucell->set_atom_flag = true;

    Atom& atom = ucell->atoms[0];
    atom.label = "Si";
    atom.na = 1;
    atom.nwl = 1;
    atom.iw2l = {0, 1, 1, 1};
    atom.iw2m = {0, 0, 1, 2};
    atom.nw = 4;
    atom.l_nchi = {1, 1};

    // iat2it / iat2ia
    ucell->iat2it.resize(1);
    ucell->iat2ia.resize(1);
    ucell->iat2it[0] = 0;
    ucell->iat2ia[0] = 0;

    // itia2iat(it, ia) -> iat ; IntArray is (ntype, na)-indexed
    ucell->itia2iat.create(ucell->ntype, atom.na);
    ucell->itia2iat(0, 0) = 0;

    // iat2iwt / npol: first global orbital index of the atom
    ucell->set_iat2iwt_for_test({0}, 1);
    return ucell;
}

class WritePdosTextTest : public ::testing::Test
{
protected:
    UnitCell* ucell = nullptr;

    void SetUp() override
    {
        ucell = make_si_ucell();
    }
    void TearDown() override
    {
        delete ucell;
    }

    std::ofstream log; // running log of the writer under test

    std::string read_file(const std::string& fname)
    {
        std::ifstream ifs(fname);
        std::stringstream buffer;
        buffer << ifs.rdbuf();
        return buffer.str();
    }
};

// Spin-unpolarized: writes pdoss1.txt with s and 3 p columns.
TEST_F(WritePdosTextTest, BasicOutput)
{
    log.open("test_write_pdos_text.log");

    const int nspin = 1;
    const int nlocal = 4;
    const int npoints = 5;
    const double emin = -1.0;
    const double dos_edelta_ev = 0.5;
    const std::string out_dir = "./";
    const int istep = -1;

    // pdos matrix: nlocal x npoints; value = orbital * 100 + point
    ModuleBase::matrix pdos(nlocal, npoints);
    for (int w = 0; w < nlocal; ++w)
    {
        for (int n = 0; n < npoints; ++n)
        {
            pdos(w, n) = w * 100.0 + n;
        }
    }

    ModuleIO::write_pdos_text(*ucell, &pdos, nspin, nlocal, npoints,
                              emin, dos_edelta_ev, out_dir, istep, 0, 6, log);

    const std::string str = read_file("./pdoss1.txt");

    // header lines
    EXPECT_THAT(str, testing::HasSubstr("# npoints: 5"));
    EXPECT_THAT(str, testing::HasSubstr("# energy(eV)  atom  species"));
    EXPECT_THAT(str, testing::HasSubstr("s(m=0) p(m=0,+1,-1)"));

    // first data row: energy=-1.0, atom 1, Si, s=0*100+0=0, p columns
    // w=1,2,3 -> 100,200,300
    EXPECT_THAT(str, testing::HasSubstr("   -1.000000    1    Si  0.000000  100.000000  200.000000  300.000000"));
    // last data row: energy=1.0, n=4 -> s=4, p=104,204,304
    EXPECT_THAT(str, testing::HasSubstr("    1.000000    1    Si  4.000000  104.000000  204.000000  304.000000"));

    remove("./pdoss1.txt");
    log.close();
    remove("test_write_pdos_text.log");
}

// mode 0 keeps a fixed name even when istep >= 0; the step only appears in
// the record header.
TEST_F(WritePdosTextTest, Mode0FixedNameWithStep)
{
    log.open("test_write_pdos_text.log");

    const int nspin = 1;
    const int nlocal = 4;
    const int npoints = 2;
    const double emin = 0.0;
    const double dos_edelta_ev = 1.0;
    ModuleBase::matrix pdos(nlocal, npoints);
    pdos.zero_out();

    ModuleIO::write_pdos_text(*ucell, &pdos, nspin, nlocal, npoints,
                              emin, dos_edelta_ev, "./", 2, 0, 6, log);

    const std::string str = read_file("./pdoss1.txt");
    EXPECT_THAT(str, testing::HasSubstr("# Ionic_Step 3"));

    remove("./pdoss1.txt");
    log.close();
    remove("test_write_pdos_text.log");
}

// Spin-polarized (nspin=2): writes two files, pdos[is] per spin channel.
TEST_F(WritePdosTextTest, SpinPolarized)
{
    log.open("test_write_pdos_text.log");

    const int nspin = 2;
    const int nlocal = 4;
    const int npoints = 2;
    const double emin = 0.0;
    const double dos_edelta_ev = 1.0;

    ModuleBase::matrix pdos_arr[2];
    pdos_arr[0].create(nlocal, npoints);
    pdos_arr[1].create(nlocal, npoints);
    for (int is = 0; is < 2; ++is)
    {
        for (int w = 0; w < nlocal; ++w)
        {
            for (int n = 0; n < npoints; ++n)
            {
                pdos_arr[is](w, n) = (is + 1) * 1000.0 + w * 100.0 + n;
            }
        }
    }

    ModuleIO::write_pdos_text(*ucell, pdos_arr, nspin, nlocal, npoints,
                              emin, dos_edelta_ev, "./", -1, 0, 6, log);

    const std::string s1 = read_file("./pdoss1.txt");
    const std::string s2 = read_file("./pdoss2.txt");
    // spin 1: s orbital w=0, n=0 -> 1000
    EXPECT_THAT(s1, testing::HasSubstr("1000.000000"));
    // spin 2: s orbital w=0, n=0 -> 2000
    EXPECT_THAT(s2, testing::HasSubstr("2000.000000"));

    remove("./pdoss1.txt");
    remove("./pdoss2.txt");
    log.close();
    remove("test_write_pdos_text.log");
}

TEST_F(WritePdosTextTest, NpySumsZetasAndSpinorsBeforeThreshold)
{
    Atom& atom = ucell->atoms[0];
    atom.nwl = 1;
    atom.nw = 7;
    atom.l_nchi = {1, 2};
    atom.iw2l = {0, 1, 1, 1, 1, 1, 1};
    atom.iw2m = {0, 0, 1, 2, 0, 1, 2};
    ucell->set_iat2iwt_for_test({0}, 2);
    std::vector<ModuleBase::matrix> pdos(1);
    const int nrows = 2 * atom.nw;
    pdos[0].create(nrows, 3, true);
    for (int iw = 0; iw < nrows; ++iw)
    {
        pdos[0](iw, 0) = iw + 1;
        pdos[0](iw, 1) = 0.3e-6;
        pdos[0](iw, 2) = 0.1e-6;
    }
    const char* fixture_path = std::getenv("ABACUS_TEST_PDOS_NPY");
    const std::string path = fixture_path ? fixture_path : testing::TempDir() + "abacus_pdos_spinor.npy";
    ModuleIO::write_pdos_npy(*ucell, pdos, 4, -1.0, 0.5, path);
    std::ifstream file(path, std::ios::binary);
    // The last p channel combines both zetas and both spinor components.
    double spectrum[3];
    file.seekg(-static_cast<std::streamoff>(sizeof(spectrum)), std::ios::end);
    ASSERT_TRUE(file.read(reinterpret_cast<char*>(spectrum), sizeof(spectrum)));
    EXPECT_DOUBLE_EQ(spectrum[0], 42.0);
    EXPECT_DOUBLE_EQ(spectrum[1], 1.2e-6);
    EXPECT_DOUBLE_EQ(spectrum[2], 0.0);
    file.close();
    if (!fixture_path) { std::remove(path.c_str()); }
}

// ---------------------------------------------------------------------------
// out_app_flag = 1: fixed-name files, successive calls append records.
// ---------------------------------------------------------------------------
TEST_F(WritePdosTextTest, Mode1FixedNameAppend)
{
    log.open("test_write_pdos_text.log");

    const int nspin = 1;
    const int nlocal = 4;
    const int npoints = 2;
    const double emin = 0.0;
    const double dos_edelta_ev = 1.0;
    const int out_app_flag = 1;

    ModuleBase::matrix pdos(nlocal, npoints);
    pdos.zero_out();

    // First call: istep=0, mode 1 -> fixed name pdoss1.txt.
    ModuleIO::write_pdos_text(*ucell, &pdos, nspin, nlocal, npoints,
                              emin, dos_edelta_ev, "./", /*istep=*/0, out_app_flag, 6, log);
    // Second call: istep=1, mode 1 -> append to same file.
    ModuleIO::write_pdos_text(*ucell, &pdos, nspin, nlocal, npoints,
                              emin, dos_edelta_ev, "./", /*istep=*/1, out_app_flag, 6, log);

    const std::string str = read_file("./pdoss1.txt");
    // Two Ionic_Step headers present -> two appended records.
    EXPECT_THAT(str, testing::HasSubstr("# Ionic_Step 1"));
    EXPECT_THAT(str, testing::HasSubstr("# Ionic_Step 2"));
    // g-suffixed file must NOT exist.
    std::ifstream ifs("./pdoss1g1.txt");
    EXPECT_FALSE(ifs.good());

    remove("./pdoss1.txt");
    log.close();
    remove("test_write_pdos_text.log");
}

// ---------------------------------------------------------------------------
// out_app_flag = 2: per-step g{step} filename (the only mode that adds it).
// ---------------------------------------------------------------------------
TEST_F(WritePdosTextTest, Mode2PerStepFile)
{
    log.open("test_write_pdos_text.log");

    const int nspin = 1;
    const int nlocal = 4;
    const int npoints = 2;
    const double emin = 0.0;
    const double dos_edelta_ev = 1.0;
    const int out_app_flag = 2;
    ModuleBase::matrix pdos(nlocal, npoints);
    pdos.zero_out();

    ModuleIO::write_pdos_text(*ucell, &pdos, nspin, nlocal, npoints,
                              emin, dos_edelta_ev, "./", 3, out_app_flag, 6, log);

    const std::string str = read_file("./pdoss1g4.txt");
    EXPECT_THAT(str, testing::HasSubstr("# Ionic_Step 4"));

    remove("./pdoss1g4.txt");
    log.close();
    remove("test_write_pdos_text.log");
}

// PW supplies orbital labels directly; LCAO adapts its UnitCell metadata.
// Both entry points must produce byte-identical NPY and identical data rows.
TEST_F(WritePdosTextTest, BasisIndependentLayoutMatchesLcaoForAllSpins)
{
    const std::string directory = testing::TempDir();
    const std::string cell_path = directory + "lcao_pdos.npy";
    const std::string layout_path = directory + "pw_pdos.npy";
    std::vector<ModuleIO::PdosAtom> atoms(1);
    atoms[0].species = "Si";
    atoms[0].first = 0;
    atoms[0].channels = {{0, 0}, {1, 0}, {1, 1}, {1, 2}};
    for (const int nspin : {1, 2, 4})
    {
        const int spins = nspin == 2 ? 2 : 1;
        const int rows = nspin == 4 ? 8 : 4;
        std::vector<ModuleBase::matrix> pdos(spins);
        for (int is = 0; is < spins; ++is)
        {
            pdos[is].create(rows, 2);
            for (int iw = 0; iw < rows; ++iw)
            {
                pdos[is](iw, 0) = 100.0 * is + iw + 0.125;
                pdos[is](iw, 1) = -pdos[is](iw, 0); // preserve negative Mulliken values
            }
        }
        ModuleIO::write_pdos_npy(*ucell, pdos, nspin, -1.0, 0.5, cell_path);
        ModuleIO::write_pdos_npy(atoms, pdos, nspin, -1.0, 0.5, layout_path);
        EXPECT_EQ(read_file(cell_path), read_file(layout_path));
        ModuleIO::write_pdos_text(*ucell, pdos.data(), nspin, rows, 2,
                                 -1.0, 0.5, directory, -1, 0, 8, log);
        const std::string original = read_file(directory + "pdoss1.txt");
        ModuleIO::write_pdos_text(atoms, pdos.data(), nspin, 2,
                                 -1.0, 0.5, directory, -1, 0, 8, log);
        const std::string common = read_file(directory + "pdoss1.txt");
        EXPECT_EQ(original.substr(original.find("# npoints")),
                  common.substr(common.find("# npoints")));
    }
    std::remove(cell_path.c_str());
    std::remove(layout_path.c_str());
    const std::string spin1 = directory + "pdoss1.txt";
    const std::string spin2 = directory + "pdoss2.txt";
    std::remove(spin1.c_str());
    std::remove(spin2.c_str());
}

TEST_F(WritePdosTextTest, ReportsTextOutputFailure)
{
    const std::string path = testing::TempDir() + "pdos_non_directory";
    std::ofstream file(path);
    file << "This file cannot be used as an output directory";
    file.close();
    ModuleBase::matrix pdos(4, 1);
    const std::string directory = path + "/";
    EXPECT_THROW(ModuleIO::write_pdos_text(*ucell, &pdos, 1, 4, 1,
                    0.0, 0.5, directory, -1, 0, 6, log), std::runtime_error);
    std::remove(path.c_str());
}
