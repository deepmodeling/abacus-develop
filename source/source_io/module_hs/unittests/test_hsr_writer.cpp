/**
 * @file test_hsr_writer.cpp
 * @brief Unit tests for hsr_writer.cpp: filename-generation helpers and the
 *        CSR text/binary H(R), S(R) writer paths (write_hcontainer_csr,
 *        write_hcontainer_csr_binary, write_hsr).
 *
 * The filename helpers are pure string functions with no physics state.
 * The writer tests pin down the exact CSR text/binary layout on disk so a
 * format change is caught by a failing test instead of a broken reader.
 */
#include "source_hamilt/module_hcontainer/unittests/tmp_mocks.h"
#include "csr_test_helpers.h"

#include "source_base/module_out/csr_reader.h"
#include "source_base/constants.h"
#include "source_estate/fp_energy.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_io/module_hs/hsr_writer.h"

#include <algorithm>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

#ifdef __MPI
#include <mpi.h>
#endif

namespace
{
/**
 * @brief Rank of this process, captured in main() before GoogleTest runs.
 *
 * The file-I/O tests read and remove files shared by all ranks, so they only
 * run the assertions on rank 0.
 */
int my_rank = 0;

/**
 * @brief Helper: compare two filenames with a clear failure message.
 */
void expect_fname_eq(const std::string& expected, const std::string& actual)
{
    EXPECT_EQ(expected, actual) << "Expected \"" << expected << "\", got \"" << actual << "\"";
}
} // namespace

// ---------------------------------------------------------------------------
// hsr_gen_fname: H(R) spin-dependent filename
// ---------------------------------------------------------------------------

TEST(HsrWriterFname, HsrNumberedWithStep)
{
    // prefix="data-", ispin=0, numbered=true, istep=0
    // -> "data-1g1_nao.csr"
    const std::string fname = ModuleIO::hsr_gen_fname("data-", 0, true, 0);
    expect_fname_eq("data-1g1_nao.csr", fname);
}

TEST(HsrWriterFname, HsrNumberedWithStepTwo)
{
    // istep=2 -> g3
    const std::string fname = ModuleIO::hsr_gen_fname("data-", 1, true, 2);
    expect_fname_eq("data-2g3_nao.csr", fname);
}

TEST(HsrWriterFname, HsrFixedNameSuppressesStep)
{
    // numbered=false -> step number is omitted (modes 0/1)
    const std::string fname = ModuleIO::hsr_gen_fname("data-", 0, false, 5);
    expect_fname_eq("data-1_nao.csr", fname);
}

TEST(HsrWriterFname, HsrNegativeStepSuppressesStep)
{
    // istep=-1 -> step number is omitted (no "g" suffix)
    const std::string fname = ModuleIO::hsr_gen_fname("data-", 0, true, -1);
    expect_fname_eq("data-1_nao.csr", fname);
}

TEST(HsrWriterFname, HsrDatExtension)
{
    // out_type=2 -> ".dat" extension
    const std::string fname = ModuleIO::hsr_gen_fname("data-", 0, true, 0, 2);
    expect_fname_eq("data-1g1_nao.dat", fname);
}

TEST(HsrWriterFname, HsrCsrExtensionDefault)
{
    // out_type=1 (default) -> ".csr" extension
    const std::string fname = ModuleIO::hsr_gen_fname("data-", 0, true, 0, 1);
    expect_fname_eq("data-1g1_nao.csr", fname);
}

// ---------------------------------------------------------------------------
// sr_gen_fname: S(R) spin-independent filename
// ---------------------------------------------------------------------------

TEST(HsrWriterFname, SrNumberedWithStep)
{
    // numbered=true, istep=0 -> "srg1_nao.csr"
    const std::string fname = ModuleIO::sr_gen_fname(true, 0);
    expect_fname_eq("srg1_nao.csr", fname);
}

TEST(HsrWriterFname, SrFixedNameSuppressesStep)
{
    // numbered=false -> "sr_nao.csr" (no step number)
    const std::string fname = ModuleIO::sr_gen_fname(false, 5);
    expect_fname_eq("sr_nao.csr", fname);
}

TEST(HsrWriterFname, SrNegativeStepSuppressesStep)
{
    // istep=-1 -> "sr_nao.csr"
    const std::string fname = ModuleIO::sr_gen_fname(true, -1);
    expect_fname_eq("sr_nao.csr", fname);
}

TEST(HsrWriterFname, SrDatExtension)
{
    // out_type=2 -> ".dat"
    const std::string fname = ModuleIO::sr_gen_fname(true, 0, 2);
    expect_fname_eq("srg1_nao.dat", fname);
}

// ---------------------------------------------------------------------------
// dhr_gen_fname: dH/dR spin-dependent filename
// ---------------------------------------------------------------------------

TEST(HsrWriterFname, DhrNumberedWithStep)
{
    // prefix="H", ispin=0, numbered=true, istep=0
    // -> "Hrs1g1_nao.csr"
    const std::string fname = ModuleIO::dhr_gen_fname("H", 0, true, 0);
    expect_fname_eq("Hrs1g1_nao.csr", fname);
}

TEST(HsrWriterFname, DhrFixedNameSuppressesStep)
{
    // numbered=false -> step omitted (modes 0/1)
    const std::string fname = ModuleIO::dhr_gen_fname("H", 1, false, 3);
    expect_fname_eq("Hrs2_nao.csr", fname);
}

TEST(HsrWriterFname, DhrNegativeStepSuppressesStep)
{
    // istep=-1 -> step omitted
    const std::string fname = ModuleIO::dhr_gen_fname("dH", 0, true, -1);
    expect_fname_eq("dHrs1_nao.csr", fname);
}

// ---------------------------------------------------------------------------
// dhk_gen_fname: dH(k) filename, spin suffix only for nspin == 2
// ---------------------------------------------------------------------------

TEST(HsrWriterFname, DhkSingleSpinKeepsBareName)
{
    // nspin=1: no spin suffix, no step suffix in modes 0/1
    const std::string fname = ModuleIO::dhk_gen_fname("dhk1x_ia1", 0, 1, false, 3);
    expect_fname_eq("dhk1x_ia1_nao.txt", fname);
}

TEST(HsrWriterFname, DhkSpinPolarizedAddsSpinSuffix)
{
    // nspin=2: one file per spin channel
    const std::string fname = ModuleIO::dhk_gen_fname("dhk1x_ia1", 1, 2, false, 3);
    expect_fname_eq("dhk1x_ia1s2_nao.txt", fname);
}

TEST(HsrWriterFname, DhkNumberedWithStep)
{
    // out_app_flag == 2: one file per ionic step
    const std::string fname = ModuleIO::dhk_gen_fname("dhk3z_ia2", 1, 2, true, 4);
    expect_fname_eq("dhk3z_ia2s2g5_nao.txt", fname);
}

// ---------------------------------------------------------------------------
// write_hcontainer_csr: CSR text format layout
// ---------------------------------------------------------------------------

TEST(HsrWriterIo, HContainerCsrHeaderKeepsCurrentFormat)
{
    const double unit_conversion = 1.0;
    const double sparse_threshold = 1e-10;
    // File I/O is not MPI-collective; run it on rank 0 only to avoid two
    // ranks racing on the same file when the test binary is launched with
    // mpirun.
    if (my_rank != 0)
    {
        return;
    }
    const std::string filename = "write_hs_r_header_h.csr";
    std::remove(filename.c_str());

    UnitCell ucell;
    init_unitcell(ucell);
    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    hamilt::HContainer<double> matrix(&pv);
    double values[4] = {1.0, 0.0, 0.5, 2.0};
    fill_matrix(matrix, pv, values);

    // label "H": header carries the Fermi energy of this spin channel
    const double efermi_eV = 5.4321;
    const bool written = ModuleIO::write_hcontainer_csr(
        filename, &ucell, 5, &matrix, 0, false, 0, 1, "H", "", efermi_eV, true, false, unit_conversion, sparse_threshold);
    EXPECT_TRUE(written);

    const std::string output = read_file(filename);
    EXPECT_THAT(output, testing::HasSubstr("Ionic_Step 1  # ABACUS version:"));
    EXPECT_THAT(output, testing::HasSubstr(" # print H matrix in real space H(R)\n"));
    EXPECT_THAT(output, testing::HasSubstr(" 1 # number of spin directions\n"));
    EXPECT_THAT(output, testing::HasSubstr(" 1 # spin index, E_Fermi = 5.4321 eV\n"));
    EXPECT_THAT(output, testing::HasSubstr(" 2 # number of localized basis\n"));
    EXPECT_THAT(output, testing::HasSubstr(" 1 # number of Bravais lattice vector R\n"));
    EXPECT_THAT(output, testing::HasSubstr(" user_defined_lattice\n"));
    EXPECT_THAT(output, testing::HasSubstr(" Si\n"));
    EXPECT_THAT(output, testing::HasSubstr(" Direct\n"));
    EXPECT_THAT(output, testing::HasSubstr(" 0 0.25 0.5\n"));
    EXPECT_THAT(output, testing::HasSubstr(" #                               CSR Format                             #\n"));
    EXPECT_THAT(output, testing::HasSubstr(" 0 0 0 3\n"));
    EXPECT_THAT(output, testing::HasSubstr(" # CSR values\n"));
    EXPECT_THAT(output, testing::HasSubstr(" 1.00000e+00 5.00000e-01 2.00000e+00"));
    EXPECT_THAT(output, testing::Not(testing::HasSubstr("# representation:")));

    std::remove(filename.c_str());
}

TEST(HsrWriterIo, GammaFoldedHeaderKeepsCsrReadable)
{
    const double unit_conversion = 1.0;
    const double sparse_threshold = 1e-10;
    if (my_rank != 0)
    {
        return;
    }
    const std::string filename = "write_hs_r_gamma_folded.csr";
    const std::string representation_note
        = "gamma-only folded matrix; stored R-space contributions are summed into R = (0, 0, 0)";
    std::remove(filename.c_str());

    UnitCell ucell;
    init_unitcell(ucell);
    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    hamilt::HContainer<double> matrix(&pv);
    double values[4] = {1.0, 0.0, 0.5, 2.0};
    fill_matrix(matrix, pv, values);

    // label "H" without Fermi energy available: pass has_efermi = false
    const double no_efermi = 0.0;
    ModuleIO::write_hcontainer_csr(
        filename, &ucell, 5, &matrix, 0, false, 0, 1, "H", representation_note, no_efermi, false,
        false, unit_conversion, sparse_threshold);

    const std::string output = read_file(filename);
    EXPECT_THAT(output, testing::HasSubstr("# representation: " + representation_note + "\n"));
    EXPECT_THAT(output, testing::HasSubstr(" 1 # number of Bravais lattice vector R\n"));
    EXPECT_THAT(output, testing::HasSubstr(" 0 0 0 3\n"));
    // has_efermi = false: no Fermi annotation even though label is "H"
    EXPECT_THAT(output, testing::Not(testing::HasSubstr("E_Fermi")));

    ModuleIO::csrFileReader<double> reader(filename);
    ASSERT_EQ(reader.getNumberOfR(), 1);
    EXPECT_EQ(reader.getMatrixDimension(), 2);
    EXPECT_EQ(reader.getRCoordinate(0), std::vector<int>({0, 0, 0}));

    std::remove(filename.c_str());
}

TEST(HsrWriterIo, HContainerCsrAppendKeepsCurrentStepSections)
{
    const double unit_conversion = 1.0;
    const double sparse_threshold = 1e-10;
    if (my_rank != 0)
    {
        return;
    }
    const std::string filename = "write_hs_r_append_s.csr";
    std::remove(filename.c_str());

    UnitCell ucell;
    init_unitcell(ucell);
    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    hamilt::HContainer<double> matrix(&pv);
    double values[4] = {1.0, 0.0, 0.0, 1.0};
    fill_matrix(matrix, pv, values);

    // label "S": header carries no Fermi energy (has_efermi = false)
    const double ignored_efermi = 0.0;
    ModuleIO::write_hcontainer_csr(
        filename, &ucell, 4, &matrix, 0, false, 0, 1, "S", "", ignored_efermi, false,
        false, unit_conversion, sparse_threshold);
    ModuleIO::write_hcontainer_csr(
        filename, &ucell, 4, &matrix, 1, true, 0, 1, "S", "", ignored_efermi, false,
        false, unit_conversion, sparse_threshold);

    const std::string output = read_file(filename);
    EXPECT_EQ(count_substr(output, "Ionic_Step "), 2);
    EXPECT_THAT(output, testing::HasSubstr("Ionic_Step 1  # ABACUS version:"));
    EXPECT_THAT(output, testing::HasSubstr("Ionic_Step 2  # ABACUS version:"));
    EXPECT_EQ(count_substr(output, " # print S matrix in real space S(R)\n"), 2);
    // S(R) files must not contain a Fermi energy annotation
    EXPECT_THAT(output, testing::Not(testing::HasSubstr("E_Fermi")));

    std::remove(filename.c_str());
}

TEST(HsrWriterIo, HContainerCsrHeaderCarriesPerChannelFermi)
{
    const double unit_conversion = 1.0;
    const double sparse_threshold = 1e-10;
    if (my_rank != 0)
    {
        return;
    }
    UnitCell ucell;
    init_unitcell(ucell);
    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    hamilt::HContainer<double> matrix(&pv);
    double values[4] = {1.0, 0.0, 0.5, 2.0};
    fill_matrix(matrix, pv, values);

    // Each spin channel is written to its own file (write mode, istep=0)
    const double efermi_up_eV = 5.4321;
    const double efermi_dw_eV = 3.2109;
    const std::string filename_up = "write_hs_r_header_fermi_up.csr";
    const std::string filename_dw = "write_hs_r_header_fermi_dw.csr";
    std::remove(filename_up.c_str());
    std::remove(filename_dw.c_str());
    ModuleIO::write_hcontainer_csr(
        filename_up, &ucell, 5, &matrix, 0, false, 0, 2, "H", "", efermi_up_eV, true,
        false, unit_conversion, sparse_threshold);
    ModuleIO::write_hcontainer_csr(
        filename_dw, &ucell, 5, &matrix, 0, false, 1, 2, "H", "", efermi_dw_eV, true,
        false, unit_conversion, sparse_threshold);

    const std::string output_up = read_file(filename_up);
    const std::string output_dw = read_file(filename_dw);
    EXPECT_THAT(output_up, testing::HasSubstr(" 1 # spin index, E_Fermi = 5.4321 eV\n"));
    EXPECT_THAT(output_dw, testing::HasSubstr(" 2 # spin index, E_Fermi = 3.2109 eV\n"));

    std::remove(filename_up.c_str());
    std::remove(filename_dw.c_str());
}

// ---------------------------------------------------------------------------
// write_hcontainer_csr_binary: native binary layout
// ---------------------------------------------------------------------------

TEST(HsrWriterIo, HContainerBinaryWritesSortedAndEmptyRBlocks)
{
    if (my_rank != 0)
    {
        return;
    }
    const std::string filename = "write_hs_r_native_binary_real.dat";
    std::remove(filename.c_str());

    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    hamilt::HContainer<double> matrix(&pv);
    double empty_values[4] = {1e-12, 0.0, 0.0, -1e-12};
    double values[4] = {1.0, 1e-12, 0.0, -2.0};
    fill_matrix_at_R(matrix, pv, 1, 0, 0, empty_values);
    fill_matrix_at_R(matrix, pv, -1, 0, 0, values);

    ModuleIO::write_hcontainer_csr_binary(filename, &matrix, -1, false);

    std::ifstream ifs(filename.c_str(), std::ios::binary);
    ASSERT_TRUE(ifs.is_open());
    const NativeDoubleRecord record = read_native_double_record(ifs);
    // versioned record header: magic 'HSRB' followed by format version 2
    EXPECT_EQ(record.magic, 0x48535242);
    EXPECT_EQ(record.format_version, 2);
    // istep = -1 (single-point SCF) maps to one-based step 1
    EXPECT_EQ(record.step, 1);
    EXPECT_EQ(record.nbasis, 2);
    ASSERT_EQ(record.blocks.size(), 2);
    EXPECT_EQ(record.blocks[0].rx, -1);
    EXPECT_EQ(record.blocks[0].ry, 0);
    EXPECT_EQ(record.blocks[0].rz, 0);
    EXPECT_THAT(record.blocks[0].values, testing::ElementsAre(1.0, -2.0));
    EXPECT_THAT(record.blocks[0].columns, testing::ElementsAre(0, 1));
    EXPECT_THAT(record.blocks[0].row_ptr, testing::ElementsAre(0, 1, 2));
    EXPECT_EQ(record.blocks[1].rx, 1);
    EXPECT_EQ(record.blocks[1].ry, 0);
    EXPECT_EQ(record.blocks[1].rz, 0);
    EXPECT_TRUE(record.blocks[1].values.empty());
    EXPECT_TRUE(record.blocks[1].columns.empty());
    EXPECT_THAT(record.blocks[1].row_ptr, testing::ElementsAre(0, 0, 0));
    EXPECT_EQ(ifs.peek(), std::ifstream::traits_type::eof());

    std::remove(filename.c_str());
}

TEST(HsrWriterIo, HContainerBinaryWritesComplexValuesAsDoublePairs)
{
    if (my_rank != 0)
    {
        return;
    }
    const std::string filename = "write_hs_r_native_binary_complex.dat";
    std::remove(filename.c_str());

    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    hamilt::HContainer<std::complex<double>> matrix(&pv);
    std::complex<double> values[4] = {
        std::complex<double>(1.0, 2.0),
        std::complex<double>(0.0, 0.0),
        std::complex<double>(0.0, 0.0),
        std::complex<double>(-3.0, 4.0),
    };
    fill_matrix_at_R(matrix, pv, 0, 0, 0, values);

    ModuleIO::write_hcontainer_csr_binary(filename, &matrix, 4, false);

    std::ifstream ifs(filename.c_str(), std::ios::binary);
    ASSERT_TRUE(ifs.is_open());
    // versioned record header: magic 'HSRB', format version 2
    EXPECT_EQ(read_binary_value<int>(ifs), 0x48535242);
    EXPECT_EQ(read_binary_value<int>(ifs), 2);
    // istep = 4 -> one-based step 5 in the binary header
    EXPECT_EQ(read_binary_value<int>(ifs), 5);
    EXPECT_EQ(read_binary_value<int>(ifs), 2);
    EXPECT_EQ(read_binary_value<int>(ifs), 1);
    EXPECT_EQ(read_binary_value<int>(ifs), 0);
    EXPECT_EQ(read_binary_value<int>(ifs), 0);
    EXPECT_EQ(read_binary_value<int>(ifs), 0);
    EXPECT_EQ(read_binary_value<int>(ifs), 2);
    EXPECT_DOUBLE_EQ(read_binary_value<double>(ifs), 1.0);
    EXPECT_DOUBLE_EQ(read_binary_value<double>(ifs), 2.0);
    EXPECT_DOUBLE_EQ(read_binary_value<double>(ifs), -3.0);
    EXPECT_DOUBLE_EQ(read_binary_value<double>(ifs), 4.0);
    EXPECT_EQ(read_binary_value<int>(ifs), 0);
    EXPECT_EQ(read_binary_value<int>(ifs), 1);
    EXPECT_EQ(read_binary_value<long long>(ifs), 0);
    EXPECT_EQ(read_binary_value<long long>(ifs), 1);
    EXPECT_EQ(read_binary_value<long long>(ifs), 2);
    EXPECT_EQ(ifs.peek(), std::ifstream::traits_type::eof());

    std::remove(filename.c_str());
}

TEST(HsrWriterIo, HContainerBinaryAppendsAndCanOverwrite)
{
    if (my_rank != 0)
    {
        return;
    }
    const std::string filename = "write_hs_r_native_binary_append.dat";
    std::remove(filename.c_str());

    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    hamilt::HContainer<double> matrix(&pv);
    double values[4] = {1.0, 0.0, 0.0, 2.0};
    fill_matrix(matrix, pv, values);

    ModuleIO::write_hcontainer_csr_binary(filename, &matrix, 0, true);
    ModuleIO::write_hcontainer_csr_binary(filename, &matrix, 1, true);

    std::ifstream appended(filename.c_str(), std::ios::binary);
    ASSERT_TRUE(appended.is_open());
    // istep 0/1/2 -> one-based steps 1/2/3
    EXPECT_EQ(read_native_double_record(appended).step, 1);
    EXPECT_EQ(read_native_double_record(appended).step, 2);
    EXPECT_EQ(appended.peek(), std::ifstream::traits_type::eof());
    appended.close();

    ModuleIO::write_hcontainer_csr_binary(filename, &matrix, 2, false);
    std::ifstream replaced(filename.c_str(), std::ios::binary);
    ASSERT_TRUE(replaced.is_open());
    EXPECT_EQ(read_native_double_record(replaced).step, 3);
    EXPECT_EQ(replaced.peek(), std::ifstream::traits_type::eof());

    std::remove(filename.c_str());
}

TEST(HsrWriterIo, HContainerBinaryMpiGatherWritesCompleteFiles)
{
#ifndef __MPI
    GTEST_SKIP() << "MPI support is required.";
#else
    int mpi_size = 0;
    int mpi_rank = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    if (mpi_size != 2)
    {
        GTEST_SKIP() << "This test requires exactly two MPI ranks.";
    }

    const std::string hr_filename = "hrs1_nao.dat";
    const std::string sr_filename = "sr_nao.dat";
    if (mpi_rank == 0)
    {
        std::remove(hr_filename.c_str());
        std::remove(sr_filename.c_str());
    }
    MPI_Barrier(MPI_COMM_WORLD);

    UnitCell ucell;
    ucell.ntype = 1;
    ucell.nat = 1;
    ucell.atoms = new Atom[1];
    ucell.set_atom_flag = true;
    ucell.atoms[0].na = 1;
    ucell.atoms[0].nw = 2;
    ucell.iat2it.resize(1);
    ucell.iat2it[0] = 0;
    ucell.set_iat2iwt(1);
    const int* iat2iwt = ucell.get_iat2iwt();
    Parallel_Orbitals serial_pv;
    serial_pv.para_2d().set_serial(2, 2);
    serial_pv.set_atomic_trace(iat2iwt, 1, 2);
    Parallel_Orbitals parallel_pv;
    ASSERT_EQ(parallel_pv.para_2d().init(2, 2, 1, MPI_COMM_WORLD, false), 0);
    parallel_pv.set_atomic_trace(iat2iwt, 1, 2);

    hamilt::HContainer<double> hr_serial(ucell, &serial_pv);
    hamilt::HContainer<double> sr_serial(ucell, &serial_pv);
    double hr_values[4] = {1.0, 0.5, 0.0, 2.0};
    double sr_values[4] = {1.0, 0.0, 0.0, 1.0};
    if (mpi_rank == 0)
    {
        std::copy(hr_values, hr_values + 4, hr_serial.get_atom_pair(0).get_pointer(0));
        std::copy(sr_values, sr_values + 4, sr_serial.get_atom_pair(0).get_pointer(0));
    }

    hamilt::HContainer<double> hr_parallel(ucell, &parallel_pv);
    hamilt::HContainer<double> sr_parallel(ucell, &parallel_pv);
    hamilt::transferSerial2Parallels(hr_serial, &hr_parallel, 0);
    hamilt::transferSerial2Parallels(sr_serial, &sr_parallel, 0);

    init_sparse_output_globals();
    std::vector<hamilt::HContainer<double>*> hr_vec(1, &hr_parallel);
    elecstate::Efermi eferm;
    eferm.two_efermi = false;
    eferm.ef = 0.4; // Ry; used only for the H(R) header
    std::ofstream ofs_running_null; // not opened; test does not inspect the running log
    ModuleIO::write_hsr(
        hr_vec, &sr_parallel, &ucell, 2, 8, parallel_pv.para_2d(), true, true, iat2iwt, 1, 0, "./", eferm,
        ofs_running_null);
    MPI_Barrier(MPI_COMM_WORLD);

    if (mpi_rank == 0)
    {
        std::ifstream hr_stream(hr_filename.c_str(), std::ios::binary);
        ASSERT_TRUE(hr_stream.is_open());
        const NativeDoubleRecord hr_record = read_native_double_record(hr_stream);
        ASSERT_EQ(hr_record.blocks.size(), 1);
        EXPECT_THAT(hr_record.blocks[0].values, testing::ElementsAre(1.0, 0.5, 2.0));
        EXPECT_THAT(hr_record.blocks[0].columns, testing::ElementsAre(0, 1, 1));
        EXPECT_THAT(hr_record.blocks[0].row_ptr, testing::ElementsAre(0, 2, 3));

        std::ifstream sr_stream(sr_filename.c_str(), std::ios::binary);
        ASSERT_TRUE(sr_stream.is_open());
        const NativeDoubleRecord sr_record = read_native_double_record(sr_stream);
        ASSERT_EQ(sr_record.blocks.size(), 1);
        EXPECT_THAT(sr_record.blocks[0].values, testing::ElementsAre(1.0, 1.0));
        EXPECT_THAT(sr_record.blocks[0].columns, testing::ElementsAre(0, 1));
        EXPECT_THAT(sr_record.blocks[0].row_ptr, testing::ElementsAre(0, 1, 2));

        std::remove(hr_filename.c_str());
        std::remove(sr_filename.c_str());
    }
    delete[] ucell.atoms;
    ucell.atoms = nullptr;
    ucell.set_atom_flag = false;
#endif
}

// ---------------------------------------------------------------------------
// write_hsr: text CSR (out_type=1) threads per-spin Fermi energy from Efermi
// ---------------------------------------------------------------------------

TEST(HsrWriterIo, WriteHsrTextCsrCarriesPerSpinFermiFromEfermi)
{
    // Exercise the fix path inside write_hsr: eferm.get_efval(ispin) * Ry_to_eV
    // for a two-Fermi (nspin=2) case. The only existing write_hsr test uses
    // out_type=2 (binary), which skips the Fermi branch entirely.
    // out_app_flag=1 keeps a fixed filename (no g{step} suffix) and appends.
    const std::string hr_up_filename = "hrs1_nao.csr";
    const std::string hr_dw_filename = "hrs2_nao.csr";
    const std::string sr_filename = "sr_nao.csr";
    std::remove(hr_up_filename.c_str());
    std::remove(hr_dw_filename.c_str());
    std::remove(sr_filename.c_str());

    UnitCell ucell;
    init_unitcell(ucell);
    // The __MPI path in write_hsr calls set_atomic_trace and gatherParallels,
    // which require a real atom-to-orbital map; nullptr with nat=0 throws on
    // that path.
    ucell.iat2it.resize(1);
    ucell.iat2it[0] = 0;
    ucell.set_iat2iwt(1);
    const int* iat2iwt_ptr = ucell.get_iat2iwt();
    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    // gatherParallels reaches get_indexes_row(iat) on this source pv, which
    // dereferences iat2iwt_; init_serial_orbitals does not set it, so the
    // atomic trace must be installed explicitly.
    pv.set_atomic_trace(iat2iwt_ptr, 1, 2);

    hamilt::HContainer<double> hr_up(&pv);
    hamilt::HContainer<double> hr_dw(&pv);
    hamilt::HContainer<double> sr(&pv);
    double values[4] = {1.0, 0.0, 0.5, 2.0};
    double sr_values[4] = {1.0, 0.0, 0.0, 1.0};
    fill_matrix(hr_up, pv, values);
    fill_matrix(hr_dw, pv, values);
    fill_matrix(sr, pv, sr_values);

    init_sparse_output_globals();

    elecstate::Efermi eferm;
    eferm.two_efermi = true;
    eferm.ef_up = 0.5;   // Ry
    eferm.ef_dw = 0.3;   // Ry
    const double ef_up_eV = eferm.ef_up * ModuleBase::Ry_to_eV;   // 6.802849
    const double ef_dw_eV = eferm.ef_dw * ModuleBase::Ry_to_eV;   // 4.0817094

    std::vector<hamilt::HContainer<double>*> hr_vec;
    hr_vec.push_back(&hr_up);
    hr_vec.push_back(&hr_dw);

    std::ofstream ofs_running_null; // not opened; test does not inspect the running log
    // write_hsr is MPI-collective (it calls gatherParallels), so every rank
    // must enter it. Only rank 0 actually writes the files, so the subsequent
    // read-back and assertions are guarded to rank 0 to avoid a race where a
    // non-zero rank removes the file before rank 0 can inspect it.
    ModuleIO::write_hsr(
        hr_vec, &sr, &ucell, 1, 8, pv.para_2d(), true, true, iat2iwt_ptr, 1, 0, "./", eferm,
        ofs_running_null);

    if (my_rank == 0)
    {
        const std::string output_up = read_file(hr_up_filename);
        const std::string output_dw = read_file(hr_dw_filename);

        // write_hsr multiplies each spin's Fermi by Ry_to_eV and passes has_efermi=true
        std::ostringstream expected_up;
        expected_up << " 1 # spin index, E_Fermi = " << std::setprecision(6) << ef_up_eV << " eV\n";
        std::ostringstream expected_dw;
        expected_dw << " 2 # spin index, E_Fermi = " << std::setprecision(6) << ef_dw_eV << " eV\n";
        EXPECT_THAT(output_up, testing::HasSubstr(expected_up.str()));
        EXPECT_THAT(output_dw, testing::HasSubstr(expected_dw.str()));

        std::remove(hr_up_filename.c_str());
        std::remove(hr_dw_filename.c_str());
        std::remove(sr_filename.c_str());
    }
}

// ---------------------------------------------------------------------------
// write_hsr_compact: H(R) restricted to the S(R) sparse pattern (DeepH)
// ---------------------------------------------------------------------------

TEST(HsrWriterIo, WriteHsrCompactWritesOnlyBlocksPresentInSR)
{
    // HR has two R-blocks (R=0 and R=1); SR has only R=0. The compact output
    // must contain exactly the R=0 block with the HR values, and must not
    // contain the R=1 block that exists only in HR.
    const std::string scratch = testing::TempDir();
    const std::string out_dir = scratch + "/";
    const std::string hr_filename = scratch + "/hrs1_comp_nao.csr";
    const std::string sr_filename = scratch + "/sr_nao.csr";
    std::remove(hr_filename.c_str());

    UnitCell ucell;
    init_unitcell(ucell);
    ucell.iat2it.resize(1);
    ucell.iat2it[0] = 0;
    ucell.set_iat2iwt(1);
    const int* iat2iwt_ptr = ucell.get_iat2iwt();
    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    pv.set_atomic_trace(iat2iwt_ptr, 1, 2);

    // SR: single block at R = (0,0,0)
    hamilt::HContainer<double> sr(&pv);
    double sr_values[4] = {1.0, 0.0, 0.0, 1.0};
    fill_matrix(sr, pv, sr_values);

    // HR: blocks at R = (0,0,0) and R = (1,0,0); only the first must survive
    hamilt::HContainer<double> hr(&pv);
    double hr_r0[4] = {2.0, 0.5, 0.0, -3.0};
    double hr_r1[4] = {9.0, 9.0, 9.0, 9.0};
    fill_matrix_at_R(hr, pv, 0, 0, 0, hr_r0);
    fill_matrix_at_R(hr, pv, 1, 0, 0, hr_r1);

    init_sparse_output_globals();

    elecstate::Efermi eferm;
    eferm.two_efermi = false;
    eferm.ef = 0.4; // Ry

    std::vector<hamilt::HContainer<double>*> hr_vec(1, &hr);
    std::ofstream ofs_running_null;
    ModuleIO::write_hsr_compact(
        hr_vec, &sr, &ucell, 8, pv.para_2d(), my_rank, 0, false, iat2iwt_ptr, 1, 0, out_dir, eferm,
        ofs_running_null);

    if (my_rank == 0)
    {
        const std::string output = read_file(hr_filename);
        // Exactly one R block must be written (the one from SR)
        EXPECT_THAT(output, testing::HasSubstr(" 1 # number of Bravais lattice vector R\n"));
        EXPECT_THAT(output, testing::HasSubstr(" 0 0 0 3\n"));
        // The R=1 block must not appear
        EXPECT_THAT(output, testing::Not(testing::HasSubstr(" 1 0 0 ")));
        // Values come from the HR R=0 block: row0 = (2.0, 0.5), row1 = (0.0, -3.0).
        // CSR skips structural zeros, so the stored values are 2.0, 0.5, -3.0.
        EXPECT_THAT(output, testing::HasSubstr("2.00000000e+00 5.00000000e-01 -3.00000000e+00"));
        std::remove(hr_filename.c_str());

        // The overlap matrix must also be written alongside H(R) compact,
        // under the standard sr_nao.csr name (S(R) is complete overlap data).
        const std::string s_output = read_file(sr_filename);
        EXPECT_THAT(s_output, testing::HasSubstr(" # print S matrix in real space S(R)\n"));
        EXPECT_THAT(s_output, testing::HasSubstr(" 1 # number of Bravais lattice vector R\n"));
        std::remove(sr_filename.c_str());
    }
}

TEST(HsrWriterIo, WriteHsrCompactLeavesZeroWhenBlockMissingInHR)
{
    // SR has a block at R=(1,0,0) that HR does not have; the compact output
    // must still contain that R block (as structural zeros from H).
    const std::string scratch = testing::TempDir();
    const std::string out_dir = scratch + "/";
    const std::string hr_filename = scratch + "/hrs1_comp_nao.csr";
    const std::string sr_filename = scratch + "/sr_nao.csr";
    std::remove(hr_filename.c_str());

    UnitCell ucell;
    init_unitcell(ucell);
    ucell.iat2it.resize(1);
    ucell.iat2it[0] = 0;
    ucell.set_iat2iwt(1);
    const int* iat2iwt_ptr = ucell.get_iat2iwt();
    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    pv.set_atomic_trace(iat2iwt_ptr, 1, 2);

    // SR: blocks at R = (0,0,0) and R = (1,0,0)
    hamilt::HContainer<double> sr(&pv);
    double sr_r0[4] = {1.0, 0.0, 0.0, 1.0};
    double sr_r1[4] = {0.0, 0.5, 0.5, 0.0};
    fill_matrix_at_R(sr, pv, 0, 0, 0, sr_r0);
    fill_matrix_at_R(sr, pv, 1, 0, 0, sr_r1);

    // HR: only R = (0,0,0); the R=(1,0,0) block is missing
    hamilt::HContainer<double> hr(&pv);
    double hr_r0[4] = {2.0, 0.0, 0.0, -3.0};
    fill_matrix_at_R(hr, pv, 0, 0, 0, hr_r0);

    init_sparse_output_globals();

    elecstate::Efermi eferm;
    eferm.two_efermi = false;
    eferm.ef = 0.4; // Ry

    std::vector<hamilt::HContainer<double>*> hr_vec(1, &hr);
    std::ofstream ofs_running_null;
    ModuleIO::write_hsr_compact(
        hr_vec, &sr, &ucell, 8, pv.para_2d(), my_rank, 0, false, iat2iwt_ptr, 1, 0, out_dir, eferm,
        ofs_running_null);

    if (my_rank == 0)
    {
        const std::string output = read_file(hr_filename);
        // Both SR R blocks must appear in the output
        EXPECT_THAT(output, testing::HasSubstr(" 2 # number of Bravais lattice vector R\n"));
        // R = (0,0,0) carries the HR values (2.0, -3.0); 2 non-zeros
        EXPECT_THAT(output, testing::HasSubstr(" 0 0 0 2\n"));
        // R = (1,0,0) is missing in HR: written as an all-zero (empty CSR) block
        EXPECT_THAT(output, testing::HasSubstr(" 1 0 0 0\n"));
        std::remove(hr_filename.c_str());
        std::remove(sr_filename.c_str());
    }
}

TEST(HsrWriterIo, WriteHsrCompactSocSpinorComplex)
{
    // SOC path (nspin = 4): getHR_vector() yields a single
    // HContainer<std::complex<double>>; write_hsr_compact must emit the
    // complex super-matrix in the "(real,imag)" CSR form.  Use a scratch
    // directory instead of "./" so the test is hermetic (AGENTS rule 17).
    const std::string scratch = testing::TempDir();
    const std::string out_dir = scratch + "/";
    const std::string hr_filename = scratch + "/hrs1_comp_nao.csr";

    UnitCell ucell;
    init_unitcell(ucell);
    ucell.iat2it.resize(1);
    ucell.iat2it[0] = 0;
    ucell.set_iat2iwt(1);
    const int* iat2iwt_ptr = ucell.get_iat2iwt();
    Parallel_Orbitals pv;
    init_serial_orbitals(pv);
    pv.set_atomic_trace(iat2iwt_ptr, 1, 2);

    using Cx = std::complex<double>;
    hamilt::HContainer<Cx> sr(&pv);
    Cx sr_values[4] = {Cx(1.0, 0.0), Cx(0.0, 0.0), Cx(0.0, 0.0), Cx(1.0, 0.0)};
    fill_matrix_at_R(sr, pv, 0, 0, 0, sr_values);

    // HR spinor super-matrix with a genuine imaginary off-diagonal component.
    hamilt::HContainer<Cx> hr(&pv);
    Cx hr_r0[4] = {Cx(2.0, 0.0), Cx(0.5, 0.25), Cx(0.0, 0.0), Cx(-3.0, 0.0)};
    fill_matrix_at_R(hr, pv, 0, 0, 0, hr_r0);

    init_sparse_output_globals();

    elecstate::Efermi eferm;
    eferm.two_efermi = false;
    eferm.ef = 0.4; // Ry

    std::vector<hamilt::HContainer<Cx>*> hr_vec(1, &hr);
    std::ofstream ofs_running_null;
    ModuleIO::write_hsr_compact(
        hr_vec, &sr, &ucell, 8, pv.para_2d(), my_rank, 0, false, iat2iwt_ptr, 1, 0, out_dir, eferm,
        ofs_running_null);

    if (my_rank == 0)
    {
        const std::string output = read_file(hr_filename);
        // Single R block emitted in the complex "(real,imag)" value form.
        EXPECT_THAT(output, testing::HasSubstr(" 1 # number of Bravais lattice vector R\n"));
        // The imaginary off-diagonal component must survive: hr(0,1) = 0.5 + 0.25i.
        EXPECT_THAT(output, testing::HasSubstr("5.00000000e-01,2.50000000e-01"));
        // Real diagonal entries are written with a zero imaginary part.
        EXPECT_THAT(output, testing::HasSubstr("(2.00000000e+00,0.00000000e+00)"));
        std::remove(hr_filename.c_str());
        std::remove((scratch + "/sr_nao.csr").c_str());
    }
}

int main(int argc, char** argv)
{
#ifdef __MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &GlobalV::NPROC);
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    GlobalV::MY_RANK = my_rank;
#endif

    ::testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();

#ifdef __MPI
    MPI_Finalize();
#endif
    return result;
}
