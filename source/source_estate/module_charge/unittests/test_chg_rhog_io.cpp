#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "source_estate/module_charge/chg_rhog_io.h"
#include "source_base/module_parallel/para_world.h"
#include "source_base/module_parallel/para_tag.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/module_parallel/para_mpi_func.h"
#ifdef __MPI
#include "source_basis/module_pw/test/test_tool.h"
#include "mpi.h"
#endif
#include <array>
#include <cmath>
#include <complex>
#include <cstring>
#include <fstream>
#include <sstream>

/**
 * - Tested Functions:
 *  - read_rhog()
 *  - write_rhog()
 *
 * All binary inputs are generated inside the tests (either via write_rhog
 * round-trip or by hand-crafting the byte layout), so no support/*.dat file
 * is required. The hand-crafted case (ReadLegacyBinaryFormat) pins the
 * on-disk format against silent drift of the writer.
 */

class ReadRhogTest : public ::testing::Test
{
  protected:
    ModulePW::PW_Basis rhopw;
    std::vector<std::vector<std::complex<double>>> rhog_data;
    std::vector<std::complex<double>*> rhog;
    Parallel::ParaWorld pw_world = Parallel::make_pw_world();
    std::ofstream warning_stream;

    static ModuleBase::Matrix3 latvec()
    {
        return ModuleBase::Matrix3(-0.5, 0.0, 0.5,
                                   0.0, 0.5, 0.5,
                                   -0.5, 0.5, 0.0);
    }

    void setup_pw_basis(const bool gamma_only = false, const bool full_pw = false, const int ngrid = 8)
    {
#ifdef __MPI
        rhopw.initmpi(pw_world.size(), pw_world.rank(), pw_world.comm());
#endif
        // full_pw must be set before initgrids/initparameters so both the FFT
        // layout and the plane-wave set follow it; it keeps every FFT grid
        // point, including the Nyquist plane that a cutoff basis excludes.
        rhopw.setfullpw(full_pw, 0);
        // Small, explicitly-sized FFT grid: avoids the expensive automatic
        // grid search in initgrids(lat0, latvec, ecut) while still providing
        // a few dozen planewaves for meaningful IO tests.
        rhopw.initgrids(6.5, latvec(), ngrid, ngrid, ngrid);
        // For gamma_only=true the reduced FFT layout (fftnx = nx/2 + 1 with
        // xprime=true) is built here; merely flipping the gamma_only flag
        // afterwards would leave fftnx/fftny and all index maps unchanged.
        rhopw.initparameters(gamma_only, 120);
        rhopw.setuptransform();
        rhopw.collect_local_pw();
    }

    void open_warning(const std::string& path)
    {
        warning_stream.open(path);
    }

    void close_warning()
    {
        if (warning_stream.is_open())
        {
            warning_stream.close();
        }
    }

    std::string read_warning_file(const std::string& path)
    {
        std::ifstream ifs(path);
        std::stringstream ss;
        ss << ifs.rdbuf();
        ifs.close();
        return ss.str();
    }

    // Fill rhog_data with distinct, deterministic values for nspin channels.
    void fill_rhog(const int nspin)
    {
        rhog_data.assign(nspin, std::vector<std::complex<double>>(rhopw.npw));
        rhog.clear();
        for (int is = 0; is < nspin; ++is)
        {
            for (int ig = 0; ig < rhopw.npw; ++ig)
            {
                rhog_data[is][ig] = std::complex<double>((is + 1) * 1.0 * ig, (is + 1) * 0.1 * ig);
            }
            rhog.push_back(rhog_data[is].data());
        }
    }

    // Write a binary rhog file by hand (no write_rhog), keeping the exact
    // field order documented in chg_rhog_io.cpp:
    //   [3][gamma_only][npwtot][nspin][3]
    //   [9][b1..b3 (9 doubles)][9]
    //   [3*npwtot][miller ints][3*npwtot]
    //   per spin: [npwtot][complex doubles][npwtot]
    // Only rank 0 writes; call sites must ensure the data lives on rank 0.
    void write_binary_by_hand(const std::string& filename,
                              const int gamma_only_flag,
                              const int nspin_file,
                              const std::vector<std::array<int, 3>>& miller,
                              const std::vector<std::vector<std::complex<double>>>& values) const
    {
        if (pw_world.rank() != 0)
        {
            return;
        }
        const int npw_file = static_cast<int>(miller.size());
        std::ofstream ofs(filename, std::ios::binary);

        int size = 3;
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));
        ofs.write(reinterpret_cast<const char*>(&gamma_only_flag), sizeof(int));
        ofs.write(reinterpret_cast<const char*>(&npw_file), sizeof(int));
        ofs.write(reinterpret_cast<const char*>(&nspin_file), sizeof(int));
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));

        size = 9;
        const ModuleBase::Matrix3 GT = latvec().Inverse();
        const double b[9] = {GT.e11, GT.e12, GT.e13, GT.e21, GT.e22, GT.e23, GT.e31, GT.e32, GT.e33};
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));
        ofs.write(reinterpret_cast<const char*>(b), 9 * sizeof(double));
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));

        size = 3 * npw_file;
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));
        for (const std::array<int, 3>& m : miller)
        {
            ofs.write(reinterpret_cast<const char*>(m.data()), 3 * sizeof(int));
        }
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));

        size = npw_file;
        for (int is = 0; is < nspin_file; ++is)
        {
            ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));
            ofs.write(reinterpret_cast<const char*>(values[is].data()), npw_file * sizeof(std::complex<double>));
            ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));
        }
        ofs.close();
    }

    virtual void SetUp()
    {
        // Buffers are sized to the actual basis in each test via fill_rhog
        // after setup_pw_basis(); allocate a minimal placeholder here.
        rhog_data.resize(1, std::vector<std::complex<double>>(1));
        rhog.push_back(rhog_data[0].data());
    }

    virtual void TearDown()
    {
        close_warning();
    }
};

// Round-trip: write known data with write_rhog, read back, verify values.
// Replaces the old support/charge-density.dat based test.
TEST_F(ReadRhogTest, ReadRhog)
{
    setup_pw_basis();
    fill_rhog(1);

    const std::string tmpfile = "test_rhog_read.dat";
    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 1, latvec(), rhog.data(), pw_world, nullptr);
    ASSERT_TRUE(write_result);

    std::vector<std::complex<double>> read_back(rhopw.npw);
    std::complex<double>* read_ptr = read_back.data();
    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, &read_ptr, pw_world, nullptr);
    ASSERT_TRUE(read_result);

    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        EXPECT_DOUBLE_EQ(read_back[ig].real(), rhog_data[0][ig].real());
        EXPECT_DOUBLE_EQ(read_back[ig].imag(), rhog_data[0][ig].imag());
    }
    std::remove(tmpfile.c_str());
}

// Pin the on-disk binary format: hand-craft a file (without write_rhog)
// and check read_rhog maps values to the correct G-vectors.
TEST_F(ReadRhogTest, ReadLegacyBinaryFormat)
{
    setup_pw_basis();
    fill_rhog(1);

    // Use two well-separated G-vectors: the Gamma point and the first
    // non-zero planewave, so the Miller-index -> ig mapping is exercised.
    std::vector<std::array<int, 3>> miller(2);
    miller[0] = {0, 0, 0};
    const ModuleBase::Vector3<double> g1 = rhopw.gdirect[1];
    miller[1] = {static_cast<int>(g1.x), static_cast<int>(g1.y), static_cast<int>(g1.z)};

    std::vector<std::vector<std::complex<double>>> values(1, std::vector<std::complex<double>>(2));
    values[0][0] = std::complex<double>(1.5, -0.5);
    values[0][1] = std::complex<double>(2.5, 3.5);

    const std::string tmpfile = "test_rhog_legacy.dat";
    write_binary_by_hand(tmpfile, 0, 1, miller, values);

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, rhog.data(), pw_world, nullptr);
    ASSERT_TRUE(read_result);

    // ig_gge0 is the index of the Gamma point in the local basis.
    EXPECT_DOUBLE_EQ(rhog_data[0][rhopw.ig_gge0].real(), 1.5);
    EXPECT_DOUBLE_EQ(rhog_data[0][rhopw.ig_gge0].imag(), -0.5);
    // The second entry lands on gdirect[1]; find its ig via the Miller index.
    bool found = false;
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        if (static_cast<int>(rhopw.gdirect[ig].x) == miller[1][0] &&
            static_cast<int>(rhopw.gdirect[ig].y) == miller[1][1] &&
            static_cast<int>(rhopw.gdirect[ig].z) == miller[1][2])
        {
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].real(), 2.5);
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].imag(), 3.5);
            found = true;
        }
    }
    EXPECT_TRUE(found);
    std::remove(tmpfile.c_str());
}

// Test the read_rhog function when the file is not found
TEST_F(ReadRhogTest, NotFoundFile)
{
    setup_pw_basis();
    fill_rhog(1);
    std::string filename = "notfound.txt";

    open_warning("test_read_rhog.txt");
    bool result = module_charge::read_rhog(filename, &rhopw, 1, rhog.data(), pw_world, &warning_stream);
    close_warning();

    std::string expected_content = " module_charge::read_rhog  warning : Can't open file notfound.txt\n";
    EXPECT_FALSE(result);
    EXPECT_EQ(read_warning_file("test_read_rhog.txt"), expected_content);
    std::remove("test_read_rhog.txt");
}

// The file of a collinear run stores spin up and spin down; a noncollinear run
// must get the charge and a magnetization along z from it.
TEST_F(ReadRhogTest, CollinearFileIntoNoncollinearRun)
{
    setup_pw_basis();
    fill_rhog(2);
    const std::vector<std::vector<std::complex<double>>> stored = rhog_data;

    const std::string tmpfile = testing::TempDir() + "/test_rhog_collinear.dat";
    ASSERT_TRUE(module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 2, latvec(), rhog.data(), pw_world, nullptr));

    fill_rhog(4);
    ASSERT_TRUE(module_charge::read_rhog(tmpfile, &rhopw, 4, rhog.data(), pw_world, nullptr));
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        EXPECT_EQ(rhog[0][ig], stored[0][ig] + stored[1][ig]);
        EXPECT_EQ(rhog[1][ig], std::complex<double>(0.0, 0.0));
        EXPECT_EQ(rhog[2][ig], std::complex<double>(0.0, 0.0));
        EXPECT_EQ(rhog[3][ig], stored[0][ig] - stored[1][ig]);
    }
    if (pw_world.rank() == 0)
    {
        std::remove(tmpfile.c_str());
    }
}

// Test the read_rhog function when gamma_only is inconsistent: the read now
// succeeds and reconstructs the missing half sphere by conjugation
TEST_F(ReadRhogTest, InconsistentGammaOnly)
{
    setup_pw_basis();
    fill_rhog(2);

    // Self-generate a file with gamma_only=0, nspin=2.
    const std::string tmpfile = "test_rhog_gamma.dat";
    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 2, latvec(), rhog.data(), pw_world, nullptr);
    ASSERT_TRUE(write_result);

    // Flip gamma_only and shrink npwtot to trigger the warning branches.
    rhopw.gamma_only = true;
    rhopw.npwtot -= 1;

    open_warning("test_read_rhog.txt");
    bool result = module_charge::read_rhog(tmpfile, &rhopw, 2, rhog.data(), pw_world, &warning_stream);
    close_warning();

    std::string expected_content
        = " module_charge::read_rhog  warning : some planewaves in file are not used\n module_charge::read_rhog  warning : "
          "gamma_only read from file is inconsistent with INPUT, the missing half sphere is filled by conjugation\n";

    EXPECT_TRUE(result);
    EXPECT_EQ(read_warning_file("test_read_rhog.txt"), expected_content);
    std::remove(tmpfile.c_str());
    std::remove("test_read_rhog.txt");
}

// File stores the full G-sphere (gamma_only=0) while the current basis is
// gamma_only: modes in the stored half sphere must be mapped onto the current
// basis, either directly or through their conjugate partner. The basis here is
// a real gamma_only PW_Basis, so its FFT layout is reduced (fftnx = nx/2 + 1)
// and only the ix >= 0 half sphere is kept.
TEST_F(ReadRhogTest, ReadFullSphereIntoGammaOnlyBasis)
{
    setup_pw_basis(true);
    ASSERT_TRUE(rhopw.gamma_only);
    ASSERT_LT(rhopw.fftnx, rhopw.nx); // reduced gamma_only FFT layout

    // Hand-craft a full-sphere file with the Gamma point plus one pair of
    // conjugate modes located in opposite half spheres. gdirect differs per
    // rank and the file is written by rank 0, so rank 0 picks the probe mode
    // once and broadcasts it to keep every rank on the same file content. On
    // the gamma_only basis gdirect only holds ix >= 0 modes, so the probe has
    // mx > 0; keeping mx <= nx/2 - 1 makes the wrapped -G index land outside
    // the reduced grid, so only the guard, not a real mode, sees it.
    int mx = 0;
    int my = 0;
    int mz = 0;
    if (pw_world.rank() == 0)
    {
        for (int ig = 0; ig < rhopw.npw; ++ig)
        {
            const int gx = static_cast<int>(rhopw.gdirect[ig].x);
            if (gx != 0 && gx <= rhopw.nx / 2 - 1)
            {
                mx = gx;
                my = static_cast<int>(rhopw.gdirect[ig].y);
                mz = static_cast<int>(rhopw.gdirect[ig].z);
                break;
            }
        }
    }
    Parallel::bcast_int(mx, pw_world);
    Parallel::bcast_int(my, pw_world);
    Parallel::bcast_int(mz, pw_world);
    ASSERT_GT(mx, 0); // this mode must sit on the ix > 0 half sphere

    std::vector<std::array<int, 3>> miller = {{0, 0, 0}, {mx, my, mz}, {-mx, -my, -mz}};
    std::vector<std::vector<std::complex<double>>> values(1, std::vector<std::complex<double>>(3));
    values[0][0] = std::complex<double>(1.5, 0.0);
    values[0][1] = std::complex<double>(2.0, 0.5);
    values[0][2] = std::complex<double>(2.0, -0.5);

    const std::string tmpfile = testing::TempDir() + "test_rhog_full_to_gamma.dat";
    write_binary_by_hand(tmpfile, 0, 1, miller, values);
    Parallel::barrier(pw_world);

    fill_rhog(1);

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    // Check every local planewave, not just the probe: the Gamma point and the
    // probe mode must carry their values on whichever rank owns them, and all
    // other local coefficients must stay zero. Scanning the whole local set is
    // what catches cross-rank corruption (e.g. a conjugate landing on the
    // wrong mode on some rank).
    int n_probe = 0;
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        const int gx = static_cast<int>(rhopw.gdirect[ig].x);
        const int gy = static_cast<int>(rhopw.gdirect[ig].y);
        const int gz = static_cast<int>(rhopw.gdirect[ig].z);
        const bool is_gamma = (gx == 0 && gy == 0 && gz == 0);
        const bool is_probe = (gx == mx && gy == my && gz == mz);
        if (is_gamma)
        {
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].real(), 1.5);
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].imag(), 0.0);
        }
        else if (is_probe)
        {
            // reached directly from the file and through the conjugate of
            // (-mx,-my,-mz); both must agree at (2.0, 0.5)
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].real(), 2.0);
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].imag(), 0.5);
            ++n_probe;
        }
        else
        {
            EXPECT_EQ(rhog_data[0][ig], std::complex<double>(0.0, 0.0));
        }
    }
    // exactly one rank owns the probe mode, so the cross-rank reconstruction
    // is actually exercised by the multi-rank run
    Parallel::reduce_all(n_probe, pw_world);
    EXPECT_EQ(n_probe, 1);
    std::remove(tmpfile.c_str());
}

// A full-sphere restart file can carry modes whose wrapped FFT index exceeds
// the reduced gamma_only grid (fftnx = nx/2 + 1): (-1, 0, 0) wraps to
// ix = nx - 1 >= fftnx. The reader must skip such modes through its
// ix >= fftnx || iy >= fftny guard without touching out-of-range memory; the
// sentinel guard buffer makes a stray write visible even without ASan.
TEST_F(ReadRhogTest, GammaOnlyBasisSkipsModesOutsideReducedGrid)
{
    setup_pw_basis(true);
    ASSERT_TRUE(rhopw.gamma_only);
    ASSERT_EQ(rhopw.fftnx, rhopw.nx / 2 + 1);

    const std::string tmpfile = testing::TempDir() + "test_rhog_gamma_reduced_grid.dat";
    // Two out-of-half-sphere modes whose wrapped ix lands outside the reduced
    // gamma_only grid: (-1, 0, 0) -> ix = nx - 1 and (-3, 0, 0) -> ix = nx - 3,
    // both >= fftnx = nx/2 + 1. The latter is the conjugate partner of the
    // in-half-sphere (3, 0, 0); both must be dropped by the bounds guard.
    // (3, 0, 0) itself is beyond the PW cutoff, so its -G partner is absent
    // from the basis and no extra slot is legitimately written. The value of
    // (-1, 0, 0) is the conjugate of (1, 0, 0), so its synthesized partner
    // agrees with the direct (1, 0, 0) entry regardless of the file order.
    const std::vector<std::array<int, 3>> miller = {{0, 0, 0}, {-1, 0, 0}, {1, 0, 0}, {3, 0, 0}};
    const std::vector<std::vector<std::complex<double>>> values = {
        {{1.5, 0.0}, {3.0, -0.25}, {3.0, 0.25}, {4.0, 0.5}}};
    write_binary_by_hand(tmpfile, 0, 1, miller, values);
    Parallel::barrier(pw_world);

    const std::complex<double> sentinel(77.0, 88.0);
    std::vector<std::complex<double>> guarded(rhopw.npw + 2, sentinel);
    std::complex<double>* guarded_ptr[] = {guarded.data() + 1};

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, guarded_ptr, pw_world, nullptr);
    EXPECT_TRUE(read_result);
    EXPECT_EQ(guarded.front(), sentinel);
    EXPECT_EQ(guarded.back(), sentinel);

    // (-1, 0, 0) wraps to ix = nx - 1 >= fftnx and must be dropped by the
    // bounds guard; (-3, 0, 0) wraps to ix = nx - 3 >= fftnx and its conj
    // partner (4, -0.5) must likewise never be written. Either value would
    // otherwise corrupt the ix >= 0 half sphere or out-of-range memory.
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        EXPECT_NE(guarded[ig + 1], std::complex<double>(4.0, -0.5));
    }

    // (0, 0, 0) and the two in-half-sphere modes are assigned from the file;
    // the conjugate reconstruction also writes the partner of (1, 0, 0),
    // i.e. conj(3, 0.25) = (3, -0.25), at (-1, 0, 0) -- but that mode lies
    // outside the reduced grid and is dropped by the same guard. Only
    // (0, 0, 0), (1, 0, 0) and (3, 0, 0) end up populated on the basis.
    std::vector<bool> seen(rhopw.npw, false);
    int n_assigned = 0;
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        const int gx = static_cast<int>(rhopw.gdirect[ig].x);
        const int gy = static_cast<int>(rhopw.gdirect[ig].y);
        const int gz = static_cast<int>(rhopw.gdirect[ig].z);
        const bool is_gamma = (gx == 0 && gy == 0 && gz == 0);
        const bool is_x_mode = (gx == 1 && gy == 0 && gz == 0);
        const bool is_x3_mode = (gx == 3 && gy == 0 && gz == 0);
        if (is_gamma)
        {
            EXPECT_DOUBLE_EQ(guarded[ig + 1].real(), 1.5);
            EXPECT_DOUBLE_EQ(guarded[ig + 1].imag(), 0.0);
        }
        else if (is_x_mode)
        {
            EXPECT_DOUBLE_EQ(guarded[ig + 1].real(), 3.0);
            EXPECT_DOUBLE_EQ(guarded[ig + 1].imag(), 0.25);
        }
        else if (is_x3_mode)
        {
            EXPECT_DOUBLE_EQ(guarded[ig + 1].real(), 4.0);
            EXPECT_DOUBLE_EQ(guarded[ig + 1].imag(), 0.5);
        }
        if (is_gamma || is_x_mode || is_x3_mode)
        {
            seen[ig] = true;
            ++n_assigned;
        }
    }
    // The reader zeroes every planewave before assigning, so modes outside the
    // file coverage keep the zero fill.
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        if (!seen[ig])
        {
            EXPECT_EQ(guarded[ig + 1], std::complex<double>(0.0, 0.0));
        }
    }
    EXPECT_EQ(n_assigned, 3);
    std::remove(tmpfile.c_str());
}

// File stores only one half sphere (gamma_only=1) while the current basis
// holds the full sphere: the missing half must be reconstructed through
// rho(-G) = conj(rho(G)). With multiple ranks G and -G are commonly owned by
// different ranks, so this case is what exercises the cross-rank merge.
TEST_F(ReadRhogTest, ReadHalfSphereIntoFullBasis)
{
    setup_pw_basis();
    ASSERT_FALSE(rhopw.gamma_only);

    // Half-sphere file: the Gamma point and one off-plane mode. Its conjugate
    // partner is absent from the file and must be filled by the reader. Use a
    // fixed, low-|G| probe so every rank agrees on the file content (gdirect
    // differs per rank while the file is written by rank 0 only); (1,0,0) has
    // a distinct partner (-1,0,0) and both stay inside the cutoff.
    const int mx = 1;
    const int my = 0;
    const int mz = 0;
    std::vector<std::array<int, 3>> miller = {{0, 0, 0}, {mx, my, mz}};
    std::vector<std::vector<std::complex<double>>> values(1, std::vector<std::complex<double>>(2));
    values[0][0] = std::complex<double>(1.5, 0.0);
    values[0][1] = std::complex<double>(2.0, 0.5);

    const std::string tmpfile = testing::TempDir() + "test_rhog_half_to_full.dat";
    write_binary_by_hand(tmpfile, 1, 1, miller, values);
    Parallel::barrier(pw_world);

    fill_rhog(1);
    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    // Check every local planewave: the Gamma point, the stored probe and its
    // reconstructed conjugate must carry the right value on whichever rank
    // owns them, and all other local coefficients must stay zero. Scanning the
    // whole local set is what catches cross-rank corruption.
    int n_direct = 0;
    int n_conjugate = 0;
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        const int gx = static_cast<int>(rhopw.gdirect[ig].x);
        const int gy = static_cast<int>(rhopw.gdirect[ig].y);
        const int gz = static_cast<int>(rhopw.gdirect[ig].z);
        const bool is_gamma = (gx == 0 && gy == 0 && gz == 0);
        const bool is_direct = (gx == mx && gy == my && gz == mz);
        const bool is_conjugate = (gx == -mx && gy == -my && gz == -mz);
        if (is_gamma)
        {
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].real(), 1.5);
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].imag(), 0.0);
        }
        else if (is_direct)
        {
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].real(), 2.0);
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].imag(), 0.5);
            ++n_direct;
        }
        else if (is_conjugate)
        {
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].real(), 2.0);
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].imag(), -0.5);
            ++n_conjugate;
        }
        else
        {
            EXPECT_EQ(rhog_data[0][ig], std::complex<double>(0.0, 0.0));
        }
    }
    // exactly one rank owns each of G and -G; with more than one rank they are
    // usually different ranks, so the conjugate reconstruction is cross-rank
    Parallel::reduce_all(n_direct, pw_world);
    Parallel::reduce_all(n_conjugate, pw_world);
    EXPECT_EQ(n_direct, 1);
    EXPECT_EQ(n_conjugate, 1);
    std::remove(tmpfile.c_str());
}

// A half-sphere restart whose probe sits on the Nyquist plane must still get
// its conjugate partner: (-1,0,-nz/2) and (-1,0,+nz/2) are the same FFT grid
// point, so the synthesized endpoint has to be canonicalized before the
// Miller-index lower-bound check would reject -nz/2. full_pw keeps the
// Nyquist plane in the basis (an ordinary cutoff basis excludes it).
TEST_F(ReadRhogTest, HalfSphereNyquistFillsCanonicalPartner)
{
    setup_pw_basis(false, true);
    ASSERT_FALSE(rhopw.gamma_only);

    const int mx = 1;
    const int my = 0;
    const int mz = rhopw.nz / 2; // Nyquist plane

    bool has_probe = false;
    bool has_partner = false;
    bool has_noncanonical = false;
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        const int gx = static_cast<int>(rhopw.gdirect[ig].x);
        const int gy = static_cast<int>(rhopw.gdirect[ig].y);
        const int gz = static_cast<int>(rhopw.gdirect[ig].z);
        if (gx == mx && gy == my && gz == mz)
        {
            has_probe = true;
        }
        if (gx == -mx && gy == -my && gz == mz)
        {
            has_partner = true;
        }
        if (gx == -mx && gy == -my && gz == -mz)
        {
            has_noncanonical = true;
        }
    }
    ASSERT_TRUE(has_probe);
    ASSERT_TRUE(has_partner);
    ASSERT_FALSE(has_noncanonical); // -nz/2 is stored as +nz/2

    std::vector<std::array<int, 3>> miller = {{0, 0, 0}, {mx, my, mz}};
    std::vector<std::vector<std::complex<double>>> values(1, std::vector<std::complex<double>>(2));
    values[0][0] = std::complex<double>(1.5, 0.0);
    values[0][1] = std::complex<double>(2.0, 0.5);

    const std::string tmpfile = testing::TempDir() + "test_rhog_nyquist.dat";
    write_binary_by_hand(tmpfile, 1, 1, miller, values);
    Parallel::barrier(pw_world);

    fill_rhog(1);
    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    bool found_probe = false;
    bool found_partner = false;
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        const int gx = static_cast<int>(rhopw.gdirect[ig].x);
        const int gy = static_cast<int>(rhopw.gdirect[ig].y);
        const int gz = static_cast<int>(rhopw.gdirect[ig].z);
        if (gx == mx && gy == my && gz == mz)
        {
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].real(), 2.0);
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].imag(), 0.5);
            found_probe = true;
        }
        if (gx == -mx && gy == -my && gz == mz)
        {
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].real(), 2.0);
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].imag(), -0.5);
            found_partner = true;
        }
    }
    EXPECT_TRUE(found_probe);
    EXPECT_TRUE(found_partner);
    std::remove(tmpfile.c_str());
}

// On an odd grid the Nyquist canonicalization must not fire: (-3,0,0) is a
// regular mode (there is no Nyquist endpoint on a 7-point axis), so it must
// receive the conjugate value instead of being remapped onto (+3,0,0).
TEST_F(ReadRhogTest, OddGridConjugateKeepsRegularMode)
{
    setup_pw_basis(false, false, 7);
    ASSERT_FALSE(rhopw.gamma_only);
    ASSERT_EQ(rhopw.nx, 7);

    const int mx = 3;
    const int my = 0;
    const int mz = 0;

    bool has_probe = false;
    bool has_partner = false;
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        const int gx = static_cast<int>(rhopw.gdirect[ig].x);
        const int gy = static_cast<int>(rhopw.gdirect[ig].y);
        const int gz = static_cast<int>(rhopw.gdirect[ig].z);
        if (gx == mx && gy == my && gz == mz)
        {
            has_probe = true;
        }
        if (gx == -mx && gy == -my && gz == -mz)
        {
            has_partner = true;
        }
    }
    ASSERT_TRUE(has_probe);
    ASSERT_TRUE(has_partner);

    std::vector<std::array<int, 3>> miller = {{0, 0, 0}, {mx, my, mz}};
    std::vector<std::vector<std::complex<double>>> values(1, std::vector<std::complex<double>>(2));
    values[0][0] = std::complex<double>(1.5, 0.0);
    values[0][1] = std::complex<double>(2.0, 0.5);

    const std::string tmpfile = testing::TempDir() + "test_rhog_odd_grid.dat";
    write_binary_by_hand(tmpfile, 1, 1, miller, values);
    Parallel::barrier(pw_world);

    fill_rhog(1);
    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        const int gx = static_cast<int>(rhopw.gdirect[ig].x);
        const int gy = static_cast<int>(rhopw.gdirect[ig].y);
        const int gz = static_cast<int>(rhopw.gdirect[ig].z);
        if (gx == mx && gy == my && gz == mz)
        {
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].real(), 2.0);
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].imag(), 0.5);
        }
        else if (gx == -mx && gy == -my && gz == -mz)
        {
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].real(), 2.0);
            EXPECT_DOUBLE_EQ(rhog_data[0][ig].imag(), -0.5);
        }
    }
    std::remove(tmpfile.c_str());
}

// Test the read_rhog function when some planewaves in file are missing
TEST_F(ReadRhogTest, SomePWMissing)
{
    setup_pw_basis();
    fill_rhog(1);

    const std::string tmpfile = "test_rhog_missing.dat";
    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 1, latvec(), rhog.data(), pw_world, nullptr);
    ASSERT_TRUE(write_result);

    // Pretend the basis holds more planewaves than the file.
    rhopw.npwtot += 1;

    open_warning("test_read_rhog.txt");
    bool result = module_charge::read_rhog(tmpfile, &rhopw, 1, rhog.data(), pw_world, &warning_stream);
    close_warning();

    std::string expected_content = " module_charge::read_rhog  warning : some planewaves in file are missing\n";
    EXPECT_TRUE(result);
    EXPECT_EQ(read_warning_file("test_read_rhog.txt"), expected_content);
    std::remove(tmpfile.c_str());
    std::remove("test_read_rhog.txt");
}

// Test read_rhog with os_warning=nullptr (silent mode, must not crash)
TEST_F(ReadRhogTest, OsNullptrSilent)
{
    std::string filename = "notfound.txt";
    bool result = module_charge::read_rhog(filename, &rhopw, 1, rhog.data(), pw_world, nullptr);
    EXPECT_FALSE(result);
}

// Test write_rhog round-trip: write then read back, verify data consistency
TEST_F(ReadRhogTest, WriteRoundTrip)
{
    setup_pw_basis();
    fill_rhog(1);

    std::string tmpfile = "test_rhog_roundtrip.dat";

    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 1, latvec(), rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(write_result);

    std::vector<std::vector<std::complex<double>>> rhog_read_data(1, std::vector<std::complex<double>>(rhopw.npw));
    std::vector<std::complex<double>*> rhog_read;
    rhog_read.push_back(rhog_read_data[0].data());

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, rhog_read.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    int diff_count = 0;
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        if (std::abs(rhog[0][ig] - rhog_read[0][ig]) > 1e-10)
        {
            ++diff_count;
        }
    }
    EXPECT_EQ(diff_count, 0) << diff_count << " planewave values differ after round-trip";

    std::remove(tmpfile.c_str());
}

// Test write_rhog when the output path is not writable
TEST_F(ReadRhogTest, WriteFileFail)
{
    setup_pw_basis();
    fill_rhog(1);

    // try to write to a directory path (not a file) — should fail
    bool result = module_charge::write_rhog("/tmp", rhopw.gamma_only, &rhopw, 1, latvec(), rhog.data(), pw_world, nullptr);
    EXPECT_FALSE(result);
}

// Test write_rhog with nspin=2, round-trip both channels
TEST_F(ReadRhogTest, WriteRoundTripNspin2)
{
    setup_pw_basis();
    fill_rhog(2);

    std::string tmpfile = "test_rhog_roundtrip_nspin2.dat";

    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 2, latvec(), rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(write_result);

    std::vector<std::vector<std::complex<double>>> rhog_read_data(2, std::vector<std::complex<double>>(rhopw.npw));
    std::vector<std::complex<double>*> rhog_read;
    rhog_read.push_back(rhog_read_data[0].data());
    rhog_read.push_back(rhog_read_data[1].data());

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 2, rhog_read.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    int diff_count = 0;
    for (int is = 0; is < 2; ++is)
    {
        for (int ig = 0; ig < rhopw.npw; ++ig)
        {
            if (std::abs(rhog[is][ig] - rhog_read[is][ig]) > 1e-10)
            {
                ++diff_count;
            }
        }
    }
    EXPECT_EQ(diff_count, 0) << diff_count << " planewave values differ after nspin=2 round-trip";

    std::remove(tmpfile.c_str());
}

// Test write_rhog with nspin=4, round-trip all 4 channels
TEST_F(ReadRhogTest, WriteRoundTripNspin4)
{
    setup_pw_basis();
    fill_rhog(4);

    std::string tmpfile = "test_rhog_roundtrip_nspin4.dat";

    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 4, latvec(), rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(write_result);

    std::vector<std::vector<std::complex<double>>> rhog_read_data(4, std::vector<std::complex<double>>(rhopw.npw));
    std::vector<std::complex<double>*> rhog_read;
    for (int is = 0; is < 4; ++is)
    {
        rhog_read.push_back(rhog_read_data[is].data());
    }

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 4, rhog_read.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    int diff_count = 0;
    for (int is = 0; is < 4; ++is)
    {
        for (int ig = 0; ig < rhopw.npw; ++ig)
        {
            if (std::abs(rhog[is][ig] - rhog_read[is][ig]) > 1e-10)
            {
                ++diff_count;
            }
        }
    }
    EXPECT_EQ(diff_count, 0) << diff_count << " planewave values differ after nspin=4 round-trip";

    std::remove(tmpfile.c_str());
}

// Test the special path L173-181: file nspin=2 read as input nspin=4
// Expected behavior: rhog[0] preserved, rhog[1] and rhog[2] zeroed,
// rhog[3] <- old rhog[1]
TEST_F(ReadRhogTest, ReadRhogNspin2To4SpecialPath)
{
    setup_pw_basis();
    fill_rhog(2);

    // Override with simple, distinct values for this scenario.
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        rhog_data[0][ig] = std::complex<double>(10.0 + ig, 0.0);
        rhog_data[1][ig] = std::complex<double>(20.0 + ig, 0.0);
    }

    std::string tmpfile = "test_rhog_nspin2_to_4.dat";

    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 2, latvec(), rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(write_result);

    std::vector<std::vector<std::complex<double>>> rhog_read_data(4, std::vector<std::complex<double>>(rhopw.npw));
    std::vector<std::complex<double>*> rhog_read;
    for (int is = 0; is < 4; ++is)
    {
        rhog_read.push_back(rhog_read_data[is].data());
    }

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 4, rhog_read.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        EXPECT_NEAR(rhog_read_data[0][ig].real(), 10.0 + ig, 1e-10);
        EXPECT_NEAR(rhog_read_data[0][ig].imag(), 0.0, 1e-10);
        EXPECT_NEAR(rhog_read_data[1][ig].real(), 0.0, 1e-10);
        EXPECT_NEAR(rhog_read_data[1][ig].imag(), 0.0, 1e-10);
        EXPECT_NEAR(rhog_read_data[2][ig].real(), 0.0, 1e-10);
        EXPECT_NEAR(rhog_read_data[2][ig].imag(), 0.0, 1e-10);
        EXPECT_NEAR(rhog_read_data[3][ig].real(), 20.0 + ig, 1e-10);
        EXPECT_NEAR(rhog_read_data[3][ig].imag(), 0.0, 1e-10);
    }

    std::remove(tmpfile.c_str());
}

TEST_F(ReadRhogTest, RestartDensityTransformsEverySpin)
{
    setup_pw_basis();
    const std::string filename = testing::TempDir() + "lr_density_fft_test.restart";
    const std::vector<std::array<int, 3>> miller = {{{0, 0, 0}}};
    const std::vector<std::vector<std::complex<double>>> values = {{{0.25, 0.0}}, {{0.75, 0.0}}};
    write_binary_by_hand(filename, 0, 2, miller, values);
    Parallel::barrier(pw_world);
    fill_rhog(2);
    std::vector<double> up(rhopw.nrxx, -1.0);
    std::vector<double> down(rhopw.nrxx, -1.0);
    double* density[] = {up.data(), down.data()};
    std::ostringstream log;
    const bool loaded = module_charge::read_rho_from_binary(filename, rhopw, 2, rhog.data(), density, pw_world, log);
    EXPECT_TRUE(loaded);
    for (int ir = 0; ir < rhopw.nrxx; ++ir)
    {
        EXPECT_NEAR(up[ir], 0.25, 1e-12);
        EXPECT_NEAR(down[ir], 0.75, 1e-12);
    }
    if (pw_world.rank() == 0)
    {
        EXPECT_NE(log.str().find(filename), std::string::npos);
        std::remove(filename.c_str());
    }
}

TEST_F(ReadRhogTest, MissingRestartPreservesRealDensity)
{
    setup_pw_basis();
    fill_rhog(1);
    const std::string filename = testing::TempDir() + "lr_density_absent_test.restart";
    if (pw_world.rank() == 0) { std::remove(filename.c_str()); }
    Parallel::barrier(pw_world);
    std::vector<double> density(rhopw.nrxx, 0.125);
    double* channels[] = {density.data()};
    std::ostringstream log;
    const bool loaded = module_charge::read_rho_from_binary(filename, rhopw, 1, rhog.data(), channels, pw_world, log);
    EXPECT_FALSE(loaded);
    for (double value : density) { EXPECT_DOUBLE_EQ(value, 0.125); }
}


TEST_F(ReadRhogTest, RestartRejectsExcessSpinChannelsBeforeWriting)
{
    setup_pw_basis();
    const std::string filename = testing::TempDir() + "lr_density_spin_mismatch.restart";
    const std::vector<std::array<int, 3>> miller = {{{0, 0, 0}}};
    const std::vector<std::vector<std::complex<double>>> values = {{{0.25, 0.0}}, {{0.75, 0.0}}};
    write_binary_by_hand(filename, 0, 2, miller, values);
    Parallel::barrier(pw_world);
    fill_rhog(1); // Exactly one pointer, as allocated by an nspin=1 calculation.
    const std::vector<std::vector<std::complex<double>>> original = rhog_data;
    std::vector<double> density(rhopw.nrxx, 0.125);
    double* channels[] = {density.data()};
    std::ostringstream log;
    EXPECT_FALSE(module_charge::read_rho_from_binary(filename, rhopw, 1, rhog.data(), channels, pw_world, log));
    EXPECT_EQ(rhog_data, original);
    for (double value : density) { EXPECT_DOUBLE_EQ(value, 0.125); }
    Parallel::barrier(pw_world);
    if (pw_world.rank() == 0) { std::remove(filename.c_str()); }
}

TEST_F(ReadRhogTest, RestartRejectsMissingSpinChannelsBeforeWriting)
{
    setup_pw_basis();
    const std::string filename = testing::TempDir() + "lr_density_missing_spin.restart";
    const std::vector<std::array<int, 3>> miller = {{{0, 0, 0}}};
    const std::vector<std::vector<std::complex<double>>> values = {{{0.25, 0.0}}};
    write_binary_by_hand(filename, 0, 1, miller, values);
    Parallel::barrier(pw_world);
    fill_rhog(2);
    const std::vector<std::vector<std::complex<double>>> original = rhog_data;
    std::vector<double> up(rhopw.nrxx, 0.125);
    std::vector<double> down(rhopw.nrxx, 0.375);
    double* channels[] = {up.data(), down.data()};
    std::ostringstream log;
    EXPECT_FALSE(module_charge::read_rho_from_binary(filename, rhopw, 2, rhog.data(), channels, pw_world, log));
    EXPECT_EQ(rhog_data, original);
    for (double value : up) { EXPECT_DOUBLE_EQ(value, 0.125); }
    for (double value : down) { EXPECT_DOUBLE_EQ(value, 0.375); }
    Parallel::barrier(pw_world);
    if (pw_world.rank() == 0) { std::remove(filename.c_str()); }
}

TEST_F(ReadRhogTest, RestartSkipsModesOutsideSmallerCutoffOnOwnedStick)
{
#ifdef __MPI
    rhopw.initmpi(pw_world.size(), pw_world.rank(), pw_world.comm());
#endif
    rhopw.initgrids(6.5, latvec(), 8, 8, 8);
    rhopw.initparameters(false, 8.0); // Several sticks for MPI; (0,0,4) lies outside cutoff.
    rhopw.setuptransform();
    rhopw.collect_local_pw();
    ASSERT_GT(rhopw.npwtot, 1);
    const std::string filename = testing::TempDir() + "lr_density_smaller_cutoff.restart";
    const std::vector<std::array<int, 3>> miller = {{{0, 0, 0}}, {{0, 0, 1}}, {{0, 0, -1}}, {{0, 0, 4}}};
    const std::vector<std::vector<std::complex<double>>> values = {{{0.25, 0.0}, {0.1, 0.05}, {0.1, -0.05}, {9.0, 2.0}}};
    write_binary_by_hand(filename, 0, 1, miller, values);
    Parallel::barrier(pw_world);
    // Guard both ends: the former ig=-1 write is visible even without ASan.
    const std::complex<double> sentinel(77.0, 88.0);
    std::vector<std::complex<double>> guarded(rhopw.npw + 2, sentinel);
    std::complex<double>* reciprocal[] = {guarded.data() + 1};
    std::vector<double> density(rhopw.nrxx, -1.0);
    double* channels[] = {density.data()};
    std::ostringstream log;
    EXPECT_TRUE(module_charge::read_rho_from_binary(filename, rhopw, 1, reciprocal, channels, pw_world, log));
    EXPECT_EQ(guarded.front(), sentinel);
    EXPECT_EQ(guarded.back(), sentinel);
    const double two_pi = 2.0 * std::acos(-1.0);
    for (int ir = 0; ir < rhopw.nrxx; ++ir)
    {
        const int iz = ir % rhopw.nplane + rhopw.startz_current;
        const double phase = two_pi * iz / rhopw.nz;
        const double expected = 0.25 + 0.2 * std::cos(phase) - 0.1 * std::sin(phase);
        EXPECT_NEAR(density[ir], expected, 1e-12);
    }
    Parallel::barrier(pw_world);
    if (pw_world.rank() == 0) { std::remove(filename.c_str()); }
}


TEST_F(ReadRhogTest, CompleteCubeSetTakesPrecedenceOverRestart)
{
    const std::string directory = testing::TempDir() + "lr_cube_priority_";
    const std::string restart = directory + "ABACUS-CHARGE-DENSITY.restart";
    const std::string cube = directory + "chg.cube";
    const std::string up_cube = directory + "chgs1.cube";
    const std::string down_cube = directory + "chgs2.cube";
    const std::vector<std::array<int, 3>> miller = {{{0, 0, 0}}};
    const std::vector<std::vector<std::complex<double>>> values = {{{0.25, 0.0}}, {{0.75, 0.0}}};
    write_binary_by_hand(restart, 0, 2, miller, values);
    if (pw_world.rank() == 0)
    {
        std::ofstream(cube) << "cube fixture";
        std::ofstream(up_cube) << "cube fixture";
        std::ofstream(down_cube) << "cube fixture";
    }
    Parallel::barrier(pw_world);
    EXPECT_TRUE(module_charge::has_complete_charge_cubes(directory, 1, pw_world));
    EXPECT_TRUE(module_charge::has_complete_charge_cubes(directory, 2, pw_world));
    Parallel::barrier(pw_world);
    if (pw_world.rank() == 0)
    {
        std::remove(cube.c_str());
        std::remove(up_cube.c_str());
        std::remove(down_cube.c_str());
        std::remove(restart.c_str());
    }
}

TEST_F(ReadRhogTest, PartialCubeSetUsesRestartForEverySpin)
{
    setup_pw_basis();
    const std::string directory = testing::TempDir() + "lr_cube_partial_";
    const std::string restart = directory + "ABACUS-CHARGE-DENSITY.restart";
    const std::string up_cube = directory + "chgs1.cube";
    const std::string down_cube = directory + "chgs2.cube";
    const std::vector<std::array<int, 3>> miller = {{{0, 0, 0}}};
    const std::vector<std::vector<std::complex<double>>> values = {{{0.25, 0.0}}, {{0.75, 0.0}}};
    write_binary_by_hand(restart, 0, 2, miller, values);
    if (pw_world.rank() == 0)
    {
        std::ofstream(up_cube) << "cube fixture";
        std::remove(down_cube.c_str());
    }
    Parallel::barrier(pw_world);
    EXPECT_FALSE(module_charge::has_complete_charge_cubes(directory, 2, pw_world));
    fill_rhog(2);
    std::vector<double> up(rhopw.nrxx, -1.0);
    std::vector<double> down(rhopw.nrxx, -1.0);
    double* density[] = {up.data(), down.data()};
    std::ostringstream log;
    EXPECT_TRUE(module_charge::read_rho_from_binary(restart, rhopw, 2, rhog.data(), density, pw_world, log));
    for (double value : up) { EXPECT_NEAR(value, 0.25, 1e-12); }
    for (double value : down) { EXPECT_NEAR(value, 0.75, 1e-12); }
    Parallel::barrier(pw_world);
    if (pw_world.rank() == 0)
    {
        std::remove(up_cube.c_str());
        std::remove(restart.c_str());
    }
}

TEST_F(ReadRhogTest, NeitherDensitySourceIsAvailable)
{
    setup_pw_basis();
    const std::string directory = testing::TempDir() + "lr_cube_neither_";
    const std::string restart = directory + "ABACUS-CHARGE-DENSITY.restart";
    const std::string cube = directory + "chg.cube";
    if (pw_world.rank() == 0)
    {
        std::remove(cube.c_str());
        std::remove(restart.c_str());
    }
    Parallel::barrier(pw_world);
    EXPECT_FALSE(module_charge::has_complete_charge_cubes(directory, 1, pw_world));
    fill_rhog(1);
    std::vector<double> rho(rhopw.nrxx, 0.125);
    double* density[] = {rho.data()};
    std::ostringstream log;
    EXPECT_FALSE(module_charge::read_rho_from_binary(restart, rhopw, 1, rhog.data(), density, pw_world, log));
    for (double value : rho) { EXPECT_DOUBLE_EQ(value, 0.125); }
}

int main(int argc, char** argv)
{
#ifdef __MPI
    int nproc = 1;
    int myrank = 0;
    int nproc_in_pool = 1;
    int kpar = 1;
    int mypool = 0;
    int rank_in_pool = 0;
    setupmpi(argc, argv, nproc, myrank);
    divide_pools(nproc, myrank, nproc_in_pool, kpar, mypool, rank_in_pool);
#endif

    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();

#ifdef __MPI
    finishmpi();
#endif
    return result;
}
