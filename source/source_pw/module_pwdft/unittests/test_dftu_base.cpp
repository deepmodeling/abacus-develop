#include "dftu_base_test_fixture.h"
#include "source_cell/atom_spec.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_pw/module_pwdft/dftu_pw_tools.h"

#ifdef __MPI
#include <mpi.h>
#endif

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

DFTUTestDirectory::DFTUTestDirectory()
{
    const std::string path_template = testing::TempDir() + "abacus-dftu-XXXXXX";
    std::vector<char> writable_path(path_template.begin(), path_template.end());
    writable_path.push_back('\0');
    char *created = ::mkdtemp(writable_path.data());
    if (created == nullptr)
    {
        throw std::runtime_error("Could not create DFT+U test directory");
    }
    path_ = std::string(created) + "/";
}

DFTUTestDirectory::~DFTUTestDirectory()
{
    for (const std::string &filename : files_)
    {
        std::remove(filename.c_str());
    }
    ::rmdir(path_.c_str());
}

std::string DFTUTestDirectory::file(const std::string &name)
{
    const std::string filename = path_ + name;
    files_.push_back(filename);
    return filename;
}

void DFTUBaseTest::SetUp()
{
    // Minimal one-atom cell: d channel available (nwl = 2),
    // one chi for each of s / p / d, so nw = 1 + 3 + 5 = 9.
    const int nw = 9;

    ucell.ntype = 1;
    ucell.nat = 1;
    ucell.atoms = new Atom[ucell.ntype];
    ucell.iat2it.resize(ucell.nat);
    ucell.iat2ia.resize(ucell.nat);
    ucell.atoms[0].tau.resize(ucell.nat);
    ucell.atoms[0].taud.resize(ucell.nat);
    ucell.itia2iat.create(ucell.ntype, ucell.nat);
    for (int iat = 0; iat < ucell.nat; iat++)
    {
        ucell.iat2it[iat] = 0;
        ucell.iat2ia[iat] = iat;
        ucell.itia2iat(0, iat) = iat;
        ucell.atoms[0].tau[iat] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
        ucell.atoms[0].taud[iat] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    }
    ucell.atoms[0].na = 1;
    ucell.atoms[0].label = "Fe";
    ucell.atoms[0].nwl = 2;
    ucell.atoms[0].l_nchi = {1, 1, 1};
    ucell.atoms[0].nw = nw;
    ucell.atoms[0].iw2l.resize(nw);
    ucell.atoms[0].iw2n.resize(nw);
    ucell.atoms[0].iw2m.resize(nw);
    int iw = 0;
    for (int l = 0; l <= ucell.atoms[0].nwl; l++)
    {
        for (int m = 0; m < 2 * l + 1; m++)
        {
            ucell.atoms[0].iw2l[iw] = l;
            ucell.atoms[0].iw2n[iw] = 0;
            ucell.atoms[0].iw2m[iw] = m;
            iw++;
        }
    }
    ucell.set_iat2iwt(1);
}

void DFTUBaseTest::TearDown()
{
    // set_atom_flag is false, so ~UnitCell() skips atoms but frees
    // iat2it / iat2ia itself; only atoms must be deleted here.
    delete[] ucell.atoms;
}

/// Call init_base with the given Yukawa switch on a fresh d orbital
void DFTUBaseTest::init_dftu(Plus_U_Base &dftu, const bool yukawa_potential)
{
    init_dftu_for_spin(dftu, yukawa_potential, 2, 1, DFTU_BASE::SOC_LAYOUT_PAULI);
}

void DFTUBaseTest::init_dftu_for_spin(
    Plus_U_Base &dftu,
    const bool yukawa_potential,
    const int nspin,
    const int npol,
    const DFTU_BASE::OccmatSocLayout &soc_layout)
{
    const std::vector<int> l_channel = {2};
    const std::vector<double> hubbard_u = {0.0};
    dftu.init_base(
        ucell, npol, nspin, l_channel, yukawa_potential,
        0.5,    // yukawa_lambda
        "",     // global_readin_dir
        "",     // global_out_dir
        "none", // init_chg
        "cpu",  // device
        hubbard_u,
        0.0, // uramping
        0,   // init_occ_mat
        0,   // mixing_dftu
        0.4, // mixing_beta
        soc_layout);
}

/// Enabling Yukawa screening constructs its run-lifetime state.
TEST_F(DFTUBaseTest, InitBaseYukawaEnabledCreatesObject)
{
    Plus_U_Base dftu;

    init_dftu(dftu, true);
    EXPECT_TRUE(dftu.use_yukawa());
}

/// Disabling Yukawa screening leaves its optional state empty.
TEST_F(DFTUBaseTest, InitBaseYukawaDisabledLeavesObjectEmpty)
{
    Plus_U_Base dftu;

    init_dftu(dftu, false);
    EXPECT_FALSE(dftu.use_yukawa());
}

/// U-ramping starts from zero and advances toward the configured target.
TEST_F(DFTUBaseTest, InitBaseSeedsURampingState)
{
    Plus_U_Base dftu;
    const std::vector<int> l_channel = {2};
    const std::vector<double> hubbard_u = {5.0};

    dftu.init_base(
        ucell, 1, 2, l_channel, false, 0.5, "", "", "none", "cpu", hubbard_u, 0.5, 0, 0, 0.4, DFTU_BASE::SOC_LAYOUT_PAULI);

    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.0);
    dftu.uramping_update();
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.5);
    EXPECT_FALSE(dftu.u_converged());
    dftu.uramping_update();
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 1.0);
    EXPECT_FALSE(dftu.u_converged());
}


TEST_F(DFTUBaseTest, SmallPositiveRampClampsAndRequiresTarget)
{
    Plus_U_Base dftu;
    const std::vector<int> channels = {2};
    const std::vector<double> target = {0.005};
    dftu.init_base(ucell, 1, 2, channels, false, 0.5, "", "", "none", "cpu",
                   target, 0.002, 0, 0, 0.4, DFTU_BASE::SOC_LAYOUT_PAULI);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.0);
    EXPECT_FALSE(dftu.u_converged());
    dftu.uramping_update();
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.002);
    dftu.uramping_update();
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.004);
    EXPECT_FALSE(dftu.u_converged());
    dftu.uramping_update();
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.005);
    EXPECT_TRUE(dftu.u_converged());
    dftu.uramping_update();
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.005);
}

// PW can restart charge mixing while DeltaSpin still blocks U advancement.
// LCAO and unconstrained PW use the same stage interface with permission true.
TEST_F(DFTUBaseTest, URampingStageSeparatesRestartPermissionAndActualAdvance)
{
    Plus_U_Base dftu;
    const std::vector<int> channels = {2};
    const std::vector<double> target = {0.005};
    dftu.init_base(ucell, 1, 2, channels, false, 0.5, "", "", "none", "cpu",
                   target, 0.002, 0, 0, 0.4, DFTU_BASE::SOC_LAYOUT_PAULI);
    std::ostringstream notice;

    const Plus_U_Base::URampingStatus blocked = dftu.update_uramping_stage(true, false, notice);
    EXPECT_TRUE(blocked.active);
    EXPECT_FALSE(blocked.advanced);
    EXPECT_FALSE(blocked.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.0);
    EXPECT_TRUE(notice.str().empty());

    const Plus_U_Base::URampingStatus ordinary = dftu.update_uramping_stage(false, true, notice);
    EXPECT_TRUE(ordinary.active);
    EXPECT_FALSE(ordinary.advanced);
    EXPECT_FALSE(ordinary.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.0);
    EXPECT_TRUE(notice.str().empty());

    const Plus_U_Base::URampingStatus first = dftu.update_uramping_stage(true, true, notice);
    EXPECT_TRUE(first.advanced);
    EXPECT_FALSE(first.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.002);
    const std::string first_notice = notice.str();
    EXPECT_NE(first_notice.find(" U-Ramping! Current U = "), std::string::npos);

    const Plus_U_Base::URampingStatus paused = dftu.update_uramping_stage(true, false, notice);
    EXPECT_FALSE(paused.advanced);
    EXPECT_FALSE(paused.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.002);
    EXPECT_EQ(notice.str(), first_notice);

    const Plus_U_Base::URampingStatus second = dftu.update_uramping_stage(true, true, notice);
    EXPECT_TRUE(second.advanced);
    EXPECT_FALSE(second.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.004);
    const Plus_U_Base::URampingStatus final = dftu.update_uramping_stage(true, true, notice);
    EXPECT_TRUE(final.advanced);
    EXPECT_TRUE(final.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.005);
    const Plus_U_Base::URampingStatus unchanged = dftu.update_uramping_stage(true, true, notice);
    EXPECT_FALSE(unchanged.advanced);
    EXPECT_TRUE(unchanged.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.005);
}

TEST_F(DFTUBaseTest, DisabledURampingStageNeverUpdatesOrPrints)
{
    const std::vector<int> channels = {2};
    const std::vector<double> target = {0.005};
    for (const double increment : {0.0, -1.0})
    {
        Plus_U_Base dftu;
        dftu.init_base(ucell, 1, 2, channels, false, 0.5, "", "", "none", "cpu",
                       target, increment, 0, 0, 0.4, DFTU_BASE::SOC_LAYOUT_PAULI);
        std::ostringstream notice;
        dftu.write_uramping(notice);
        const Plus_U_Base::URampingStatus status = dftu.update_uramping_stage(true, true, notice);
        EXPECT_FALSE(status.active);
        EXPECT_FALSE(status.advanced);
        EXPECT_TRUE(status.at_target);
        EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.005);
        EXPECT_TRUE(notice.str().empty());
    }
}

/// init_base owns the flat potential offsets used by PW and the occupation
/// mixer. Check the real layout for unequal orbital sizes and all spin modes.
TEST_F(DFTUBaseTest, InitBaseComputesMixedOrbitalOffsetsForSpinModes)
{
    UnitCell multi_cell;
    multi_cell.ntype = 3;
    multi_cell.nat = 3;
    multi_cell.atoms = new Atom[multi_cell.ntype];
    multi_cell.set_atom_flag = true;
    const std::vector<int> l_channel = {1, 2, 1};
    for (int it = 0; it < multi_cell.ntype; ++it)
    {
        Atom &atom = multi_cell.atoms[it];
        const int l = l_channel[it];
        atom.na = 1;
        atom.nwl = l;
        atom.nw = 2 * l + 1;
        atom.l_nchi.assign(l + 1, 0);
        atom.l_nchi[l] = 1;
        atom.set_index();
    }
    multi_cell.set_iat2itia();
    multi_cell.itia2iat.create(multi_cell.ntype, 1);
    for (int it = 0; it < multi_cell.ntype; ++it)
    {
        multi_cell.itia2iat(it, 0) = it;
    }

    const std::vector<double> hubbard_u = {0.0, 0.0, 0.0};
    for (const int nspin : {1, 2, 4})
    {
        const int npol = nspin == 4 ? 2 : 1;
        multi_cell.set_iat2iwt(npol);
        Plus_U_Base dftu;
        dftu.init_base(
            multi_cell, npol, nspin, l_channel, false, 0.5, "", "", "none", "cpu", hubbard_u, 0.0, 0, 0, 0.4,
            DFTU_BASE::SOC_LAYOUT_PAULI);

        const std::vector<int> &index = dftu.get_uterm_mat_index();
        ASSERT_EQ(index.size(), 3u);
        EXPECT_EQ(index[0], 0);
        const int second_offset = nspin == 4 ? 36 : 9;
        const int third_offset = nspin == 4 ? 136 : 34;
        const int total_size = nspin == 4 ? 172 : (nspin == 2 ? 86 : 43);
        EXPECT_EQ(index[1], second_offset);
        EXPECT_EQ(index[2], third_offset);
        EXPECT_EQ(dftu.get_uterm_mat().size(), static_cast<size_t>(total_size));
    }
}

/// For init_occ_mat=1 the file-loaded occupation matrix must seed the
/// Hamiltonian at the first SCF step.  Before the fix the whole
/// iter_init_dftu_pw was skipped at the first step, so pot_onsite and
/// E_plusU stayed zero and the file matrix was overwritten by the
/// psi-reprojected matrix at iter=2 without ever entering the Hamiltonian.
/// This test verifies the mechanism: after init_base reads the file,
/// compute_pot_uterm_and_energy must produce a non-zero potential and
/// energy from the file-loaded matrix.
TEST_F(DFTUBaseTest, InitOccMat1BuildsPotentialFromFile)
{
    DFTUTestDirectory temp_dir;
    const std::string dir = temp_dir.path();
    const std::string fn = temp_dir.file("occ_mat.txt");

    // One Fe atom, L=2, nspin=2.  All 25 elements per spin set to a
    // constant so expected pot_onsite and energy are easy to compute.
    const double occ_up = 0.1;
    const double occ_dn = 0.2;
    {
        std::ofstream ofs(fn);
        ASSERT_TRUE(ofs.is_open());
        ofs << "# compact test fixture\n";
        ofs << " Fe Atom 1 L 2 mag 0.0\n";
        ofs << " spin 1 nelec 0.5\n";
        for (int m0 = 0; m0 < 5; ++m0)
        {
            for (int m1 = 0; m1 < 5; ++m1)
            {
                ofs << " " << occ_up;
            }
            ofs << "\n";
        }
        ofs << " spin 2 nelec 0.5\n";
        for (int m0 = 0; m0 < 5; ++m0)
        {
            for (int m1 = 0; m1 < 5; ++m1)
            {
                ofs << " " << occ_dn;
            }
            ofs << "\n";
        }
    }

    Plus_U_Base dftu;
    const std::vector<int> l_channel = {2};
    const std::vector<double> hubbard_u = {4.0};
    dftu.init_base(
        ucell,
        1, // npol
        2, // nspin
        l_channel,
        false,  // yukawa_potential
        0.5,    // yukawa_lambda
        dir,    // global_readin_dir
        "",     // global_out_dir
        "none", // init_chg
        "cpu",  // device
        hubbard_u,
        0.0, // uramping
        1,   // init_occ_mat
        0,   // mixing_dftu
        0.4, // mixing_beta
        DFTU_BASE::SOC_LAYOUT_PAULI);

    ASSERT_TRUE(dftu.is_occmat_ready());
    EXPECT_NEAR(dftu.occmat().get(0, 2, 0, 0, 0), occ_up, 1e-12);
    EXPECT_NEAR(dftu.occmat().get(0, 2, 1, 4, 4), occ_dn, 1e-12);

    // Before building the potential, uterm_mat is all zeros.
    const std::vector<std::complex<double>> &uterm0 = dftu.get_uterm_mat();
    for (size_t i = 0; i < uterm0.size(); ++i)
    {
        EXPECT_EQ(uterm0[i].real(), 0.0);
    }

    // Build pot_onsite and E_plusU from the file-loaded matrix — this is
    // the call the fix adds at the first SCF step for init_occ_mat=1.
    pw::compute_pot_uterm_and_energy(
        ucell,
        2, // nspin
        dftu.get_u_current_vec(), dftu.get_l_channel_vec(), dftu.get_uterm_mat_index(), dftu.occmat(),
        dftu.get_uterm_mat(), dftu.energy_ref());

    const double u_value = 4.0;
    const int m_size = 5;
    const int size = m_size * m_size; // 25
    const std::vector<std::complex<double>> &uterm = dftu.get_uterm_mat();
    ASSERT_EQ(uterm.size(), static_cast<size_t>(2 * size));

    // spin-up block [0 .. size): diagonal = U*(0.5 - occ_up) = 1.6
    // off-diagonal = U*(0 - occ_up) = -0.4
    for (int m = 0; m < m_size; ++m)
    {
        EXPECT_NEAR(uterm[m * m_size + m].real(), u_value * (0.5 - occ_up), 1e-12)
            << "spin-up diagonal mismatch at m=" << m;
    }
    EXPECT_NEAR(uterm[0 * m_size + 1].real(), -u_value * occ_up, 1e-12);
    EXPECT_NEAR(uterm[1 * m_size + 0].real(), -u_value * occ_up, 1e-12);

    // spin-down block [size .. 2*size): diagonal = U*(0.5 - occ_dn) = 1.2
    // off-diagonal = U*(0 - occ_dn) = -0.8
    for (int m = 0; m < m_size; ++m)
    {
        EXPECT_NEAR(uterm[size + m * m_size + m].real(), u_value * (0.5 - occ_dn), 1e-12)
            << "spin-down diagonal mismatch at m=" << m;
    }
    EXPECT_NEAR(uterm[size + 0 * m_size + 1].real(), -u_value * occ_dn, 1e-12);

    // E_U = U * 0.5 * 25 * (occ_up^2 + occ_dn^2)
    //     = 4.0 * 0.5 * 25 * (0.01 + 0.04) = 2.5
    const double expected_energy = u_value * 0.5 * size * (occ_up * occ_up + occ_dn * occ_dn);
    EXPECT_NEAR(dftu.get_energy(), expected_energy, 1e-12);
    EXPECT_GT(dftu.get_energy(), 0.0);
}

/// For init_occ_mat=2 the occupation matrix is fixed from the file
/// throughout the calculation.  Every SCF step must rebuild the potential
/// from the same matrix.  This test verifies that (1) the file matrix
/// produces a non-zero potential and energy, and (2) a second call with
/// the unchanged matrix reproduces the same results — the defining
/// property of mode 2 ("fixed matrix").
TEST_F(DFTUBaseTest, InitOccMat2BuildsPotentialFromFileAndIsStable)
{
    DFTUTestDirectory temp_dir;
    const std::string dir = temp_dir.path();
    const std::string fn = temp_dir.file("occ_mat.txt");

    const double occ_up = 0.1;
    const double occ_dn = 0.2;
    {
        std::ofstream ofs(fn);
        ASSERT_TRUE(ofs.is_open());
        ofs << "# compact test fixture\n";
        ofs << " Fe Atom 1 L 2 mag 0.0\n";
        ofs << " spin 1 nelec 0.5\n";
        for (int m0 = 0; m0 < 5; ++m0)
        {
            for (int m1 = 0; m1 < 5; ++m1)
            {
                ofs << " " << occ_up;
            }
            ofs << "\n";
        }
        ofs << " spin 2 nelec 0.5\n";
        for (int m0 = 0; m0 < 5; ++m0)
        {
            for (int m1 = 0; m1 < 5; ++m1)
            {
                ofs << " " << occ_dn;
            }
            ofs << "\n";
        }
    }

    Plus_U_Base dftu;
    const std::vector<int> l_channel = {2};
    const std::vector<double> hubbard_u = {4.0};
    dftu.init_base(
        ucell,
        1, // npol
        2, // nspin
        l_channel,
        false,  // yukawa_potential
        0.5,    // yukawa_lambda
        dir,    // global_readin_dir
        "",     // global_out_dir
        "none", // init_chg
        "cpu",  // device
        hubbard_u,
        0.0, // uramping
        2,   // init_occ_mat — mode 2: fixed matrix
        0,   // mixing_dftu
        0.4, // mixing_beta
        DFTU_BASE::SOC_LAYOUT_PAULI);

    ASSERT_TRUE(dftu.is_occmat_ready());

    // First call — build potential from the file-loaded matrix.
    pw::compute_pot_uterm_and_energy(
        ucell, 2, dftu.get_u_current_vec(), dftu.get_l_channel_vec(), dftu.get_uterm_mat_index(), dftu.occmat(),
        dftu.get_uterm_mat(), dftu.energy_ref());

    const double energy_first = dftu.get_energy();
    EXPECT_GT(energy_first, 0.0);

    // Snapshot the potential after the first build.
    const std::vector<std::complex<double>> uterm_first = dftu.get_uterm_mat();

    // Second call — mode 2 means the matrix never changes, so the
    // potential and energy must be identical.
    pw::compute_pot_uterm_and_energy(
        ucell, 2, dftu.get_u_current_vec(), dftu.get_l_channel_vec(), dftu.get_uterm_mat_index(), dftu.occmat(),
        dftu.get_uterm_mat(), dftu.energy_ref());

    const double energy_second = dftu.get_energy();
    EXPECT_NEAR(energy_first, energy_second, 1e-12);

    const std::vector<std::complex<double>> &uterm_second = dftu.get_uterm_mat();
    ASSERT_EQ(uterm_first.size(), uterm_second.size());
    for (size_t i = 0; i < uterm_first.size(); ++i)
    {
        EXPECT_NEAR(uterm_first[i].real(), uterm_second[i].real(), 1e-12) << "uterm mismatch at index " << i;
    }
}

// Reading the occupation-matrix file broadcasts on MPI_COMM_WORLD, so
// the test binary must initialize MPI even when ctest launches it as a
// single process.
int main(int argc, char **argv)
{
#ifdef __MPI
    MPI_Init(&argc, &argv);
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    MPI_Finalize();
#endif
    return result;
}

// The resolved beta belongs to DFT+U initialization, before any SCF charge setup.
TEST_F(DFTUBaseTest, UpdateOccupationUsesInitializedBetaAndIndependentSpinHistory)
{
    const std::vector<int> channels = {2};
    const std::vector<double> target = {1.0};
    for (const double beta : {0.25, 0.6})
    {
        Plus_U_Base dftu;
        dftu.init_base(ucell, 1, 2, channels, false, 0.5, "", "", "none", "cpu",
                       target, 0.0, 0, 1, beta, DFTU_BASE::SOC_LAYOUT_PAULI);
        std::vector<double> up(25, 0.2);
        std::vector<double> down(25, 0.6);
        dftu.update_occupation(0, 2, 0, up);
        dftu.update_occupation(0, 2, 1, down);
        EXPECT_DOUBLE_EQ(dftu.occmat().get(0, 2, 0, 0, 0), 0.2);
        EXPECT_DOUBLE_EQ(dftu.occmat().get(0, 2, 1, 0, 0), 0.6);

        up.assign(25, 0.8);
        down.assign(25, 0.2);
        dftu.update_occupation(0, 2, 0, up);
        dftu.update_occupation(0, 2, 1, down);
        for (int m = 0; m < 25; ++m)
        {
            EXPECT_NEAR(up[m], beta * 0.8 + (1.0 - beta) * 0.2, 1e-15);
            EXPECT_NEAR(down[m], beta * 0.2 + (1.0 - beta) * 0.6, 1e-15);
            EXPECT_DOUBLE_EQ(dftu.occmat().get(0, 2, 0, m / 5, m % 5), up[m]);
            EXPECT_DOUBLE_EQ(dftu.occmat().get(0, 2, 1, m / 5, m % 5), down[m]);
        }
    }
}

TEST_F(DFTUBaseTest, UpdateOccupationWithoutMixerCommitsRawBlock)
{
    Plus_U_Base dftu;
    init_dftu(dftu, false);
    ASSERT_FALSE(dftu.has_occ_mixer());
    std::vector<double> occupation(25, 0.7);
    dftu.update_occupation(0, 2, 0, occupation);
    occupation.assign(25, 0.3);
    dftu.update_occupation(0, 2, 0, occupation);
    EXPECT_DOUBLE_EQ(dftu.occmat().get(0, 2, 0, 0, 0), 0.3);
    EXPECT_DOUBLE_EQ(occupation[0], 0.3);
}

TEST_F(DFTUBaseTest, OccupationResidualLifecycleMeasuresRawOutputBeforeMixing)
{
    Plus_U_Base dftu;
    dftu.init_base(ucell, 1, 2, {2}, false, 0.5, "", "", "none", "cpu",
                   {0.0}, 0.0, 0, 1, 0.25, DFTU_BASE::SOC_LAYOUT_PAULI);
    std::vector<double> up(25, 0.0);
    std::vector<double> down(25, 0.0);
    dftu.begin_occ_residual(ucell);
    up[0] = 1.0;
    down[0] = 2.0;
    dftu.update_occupation(0, 2, 0, up);
    dftu.update_occupation(0, 2, 1, down);
    dftu.finish_occ_residual();
    EXPECT_FALSE(dftu.occ_residual_valid()); // No real previous input at the first projection.

    dftu.begin_occ_residual(ucell);
    up[0] = 4.0;
    up[1] = 4.0; // Raw up norm = sqrt(3^2+4^2) = 5.
    down[0] = 8.0; // Raw down norm = 6, larger than the up block.
    dftu.update_occupation(0, 2, 0, up);
    dftu.update_occupation(0, 2, 1, down);
    EXPECT_TRUE(dftu.occ_residual_valid());
    EXPECT_DOUBLE_EQ(dftu.get_occ_residual(), 6.0);
    EXPECT_DOUBLE_EQ(dftu.occmat().get(0, 2, 1, 0, 0), 3.5);
    EXPECT_DOUBLE_EQ(dftu.occmat().cal_residual(ucell, {2}), 1.5);
    dftu.finish_occ_residual();

    dftu.begin_occ_residual(ucell);
    EXPECT_FALSE(dftu.occ_residual_valid()); // No stale residual if this iteration never projects.
    EXPECT_DOUBLE_EQ(dftu.get_occ_residual(), 0.0);
    dftu.finish_occ_residual();
    EXPECT_FALSE(dftu.occ_residual_valid());
}

TEST_F(DFTUBaseTest, OccupationResidualAcceptsFileInputAndPwSample)
{
    Plus_U_Base dftu;
    init_dftu(dftu, false);
    dftu.set_occmat_ready(); // File-loaded input is already a valid reference.
    dftu.begin_occ_residual(ucell);
    dftu.record_occ_residual(0.125);
    dftu.finish_occ_residual();
    EXPECT_TRUE(dftu.occ_residual_valid());
    EXPECT_DOUBLE_EQ(dftu.get_occ_residual(), 0.125);
    dftu.begin_occ_residual(ucell);
    dftu.finish_occ_residual(); // Fixed occupation: no projection, hence no residual sample.
    EXPECT_FALSE(dftu.occ_residual_valid());
}
