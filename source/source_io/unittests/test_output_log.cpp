#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "source_io/module_parameter/parameter.h"
#include <unistd.h>
#include <cstdio>
#include <functional>
#include <iostream>
#include <sstream>
#include <vector>

#include "source_base/constants.h"
#include "source_base/global_variable.h"
#include "source_estate/fp_energy.h"
#include "source_io/module_output/output_log.h"

#ifdef __MPI
#include "source_basis/module_pw/test/test_tool.h"
#include "mpi.h"
#endif

/// @brief Friend helper to mutate PARAM private members in unit tests.
/// @details Parameter grants friend access to TestParameters so the test can
/// modify input/sys fields without `#define private public`. The class must
/// stay at global scope to match the friend declaration in parameter.h;
/// an anonymous-namespace class would not be the friend.
class TestParameters
{
  public:
    static Input_para& input() { return PARAM.input; }
    static System_para& sys() { return PARAM.sys; }
};

/**
 * - Tested Functions:
 *  - output_convergence_after_scf()
 *  - output_efermi()
*/

// Test the output_convergence_after_scf function
TEST(OutputConvergenceAfterSCFTest, TestConvergence) {
    bool convergence = true;
    double energy = 2.0;
    std::ofstream ofs_running("test_output_convergence.txt");
    ModuleIO::output_convergence_after_scf(convergence, energy, ofs_running);
    ofs_running.close();

    std::ifstream ifs_running("test_output_convergence.txt");
    std::stringstream ss;
    ss << ifs_running.rdbuf();
    std::string file_content = ss.str();
    ifs_running.close();

    std::string expected_content = " #SCF IS CONVERGED#\n #TOTAL ENERGY# 27.211396 eV\n";

    EXPECT_EQ(file_content, expected_content);
    //std::remove("test_output_convergence.txt");
}

TEST(OutputConvergenceAfterSCFTest, TestNotConvergence) {
    bool convergence = false;
    double energy = 2.0;
    std::ofstream ofs_running("test_output_convergence_noconvergence.txt");
    testing::internal::CaptureStdout();
    ModuleIO::output_convergence_after_scf(convergence, energy, ofs_running);
    std::string screen_output = testing::internal::GetCapturedStdout();
    ofs_running.close();

    std::ifstream ifs_running("test_output_convergence_noconvergence.txt");
    std::stringstream ss;
    ss << ifs_running.rdbuf();
    std::string file_content = ss.str();
    ifs_running.close();

    std::string expected_content = " !!SCF IS NOT CONVERGED!!\n";
    std::string expected_content_screen = " !!SCF IS NOT CONVERGED!!\n";

    EXPECT_EQ(file_content, expected_content);
    EXPECT_EQ(screen_output, expected_content_screen);
    //std::remove("test_output_convergence_noconvergence.txt");
}

// Test the output_efermi function
TEST(OutputAfterRelaxTest, TestConvergence)
{
    bool conv_ion = true;
    bool conv_esolver = false;
    std::ofstream ofs_running("test_output_after_relax.txt");
    ModuleIO::output_after_relax(conv_ion, conv_esolver, ofs_running);
    ofs_running.close();

    std::ifstream ifs_running("test_output_after_relax.txt");
    std::stringstream ss;
    ss << ifs_running.rdbuf();
    std::string file_content = ss.str();
    ifs_running.close();

    std::string expected_content
        = "\n%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n\n%%%%%%%%%%%%%%%%%%%%%%%%%%%%"
          "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n\n Relaxation is converged, but the SCF is unconverged! The "
          "results are unreliable.. \n\n It is suggested to increase the maximum SCF step and/or perform the "
          "relaxation again. "
          "\n\n%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n\n%%%%%%%%%%%%%%%%%%%%%%%%%%"
          "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n";

    EXPECT_EQ(file_content, expected_content);
    std::remove("test_output_after_relax.txt");
}

TEST(OutputEfermiTest, TestNotConvergence) {
    bool convergence = false;
    elecstate::Efermi eferm;
    eferm.ef = 1.0;
    std::ofstream ofs_running("test_output_efermi_noconvergence.txt");
    ModuleIO::output_efermi(convergence, eferm, ofs_running);
    ofs_running.close();

    std::ifstream ifs_running("test_output_efermi_noconvergence.txt");
    std::stringstream ss;
    ss << ifs_running.rdbuf();
    std::string file_content = ss.str();
    ifs_running.close();

    std::string expected_content = ""; // No output expected if convergence is false

    EXPECT_EQ(file_content, expected_content);
    std::remove("test_output_efermi_noconvergence.txt");
}

TEST(OutputEfermiTest, TestMOutputLevel) {
    bool convergence = true;
    elecstate::Efermi eferm;
    eferm.ef = 1.0;
    TestParameters::input().out_level = "m"; // Setting output level to "m"
    std::ofstream ofs_running("test_output_efermi_m_outputlevel.txt");
    ModuleIO::output_efermi(convergence, eferm, ofs_running);
    ofs_running.close();

    std::ifstream ifs_running("test_output_efermi_m_outputlevel.txt");
    std::stringstream ss;
    ss << ifs_running.rdbuf();
    std::string file_content = ss.str();
    ifs_running.close();

    std::string expected_content = ""; // No output expected if OUT_LEVEL is "m"

    EXPECT_EQ(file_content, expected_content);
    std::remove("test_output_efermi_m_outputlevel.txt");
}

TEST(OutputEfermiTest, TestSingleFermi) {
    bool convergence = true;
    elecstate::Efermi eferm;
    eferm.two_efermi = false;
    eferm.ef = 0.4; // in Ry
    TestParameters::input().out_level = "i";
    std::ofstream ofs_running("test_output_efermi_single.txt");
    ModuleIO::output_efermi(convergence, eferm, ofs_running);
    ofs_running.close();

    std::ifstream ifs_running("test_output_efermi_single.txt");
    std::stringstream ss;
    ss << ifs_running.rdbuf();
    std::string file_content = ss.str();
    ifs_running.close();

    EXPECT_THAT(file_content, testing::HasSubstr("#FERMI ENERGY# "));
    EXPECT_THAT(file_content, testing::HasSubstr("eV"));
    // 0.4 Ry * 13.605698 eV/Ry = 5.4422792 eV
    EXPECT_THAT(file_content, testing::HasSubstr("5.4422792"));
    std::remove("test_output_efermi_single.txt");
}

TEST(OutputEfermiTest, TestTwoFermi) {
    bool convergence = true;
    elecstate::Efermi eferm;
    eferm.two_efermi = true;
    eferm.ef_up = 0.3; // in Ry
    eferm.ef_dw = 0.5; // in Ry
    TestParameters::input().out_level = "i";
    std::ofstream ofs_running("test_output_efermi_two.txt");
    ModuleIO::output_efermi(convergence, eferm, ofs_running);
    ofs_running.close();

    std::ifstream ifs_running("test_output_efermi_two.txt");
    std::stringstream ss;
    ss << ifs_running.rdbuf();
    std::string file_content = ss.str();
    ifs_running.close();

    EXPECT_THAT(file_content, testing::HasSubstr("#FERMI ENERGY# "));
    EXPECT_THAT(file_content, testing::HasSubstr("two fermi energies (up, down)"));
    // 0.3 Ry * 13.605698 eV/Ry = 4.0817094 eV
    EXPECT_THAT(file_content, testing::HasSubstr("4.0817094"));
    // 0.5 Ry * 13.605698 eV/Ry = 6.802849 eV
    EXPECT_THAT(file_content, testing::HasSubstr("6.802849"));
    std::remove("test_output_efermi_two.txt");
}

UnitCell::UnitCell()
{
    ntype = 1;
    nat = 2;
    atoms = new Atom[ntype];

    latvec.e11 = latvec.e22 = latvec.e33 = 10;
    latvec.e12 = latvec.e13 = latvec.e23 = 0;
    latvec.e21 = latvec.e31 = latvec.e32 = 0;

    atoms[0].taud.resize(2);
    atoms[0].taud[0].set(0.5456, 0, 0.54275);
    atoms[0].taud[1].set(0.54, 0.8495, 0.34175);
}
UnitCell::~UnitCell()
{
    if (atoms != nullptr)
        delete[] atoms;
}

Magnetism::Magnetism()
{
}
Magnetism::~Magnetism()
{
}
Atom::Atom()
{
    na = 2;
    label = "Al";
}
Atom::~Atom()
{
}
Atom_pseudo::Atom_pseudo()
{
}
Atom_pseudo::~Atom_pseudo()
{
}
pseudo::pseudo()
{
}
pseudo::~pseudo()
{
}
SepPot::SepPot(){}
SepPot::~SepPot(){}
Sep_Cell::Sep_Cell() noexcept {}
Sep_Cell::~Sep_Cell() noexcept {}

TEST(OutputVacuumLevelTest, OutputVacuumLevel)
{
    Input_para input;
    UnitCell ucell;
    const int n = 50;
    const int size = n * n * n;
    std::vector<double> density(size);
    std::vector<double> potential(size);
    for (int ir = 0; ir < size; ++ir)
    {
        density[ir] = 0.01 * ir;
        potential[ir] = 0.02 * ir;
    }
    const double* rho = density.data();
    std::ostringstream log;
    ModuleIO::output_vacuum_level(&ucell, input, &rho, potential.data(), n, n, n, size, size, n, 0, log);
    EXPECT_EQ(log.str(), "The vacuum level is 2380.86 eV\n");
}

TEST(OutputVacuumLevelTest, RotatedSlabRequiresOnePlateau)
{
    UnitCell cell;
    cell.nat = 1;
    cell.atoms[0].na = 1;
    cell.atoms[0].taud[0].set(0.5, 0.5, 0.5);
    Input_para input;
    const int n = 8;
    const int size = n * n * n;
    std::vector<double> density(size);
    std::vector<double> potential(size);
    const double* rho = density.data();
    const double vacuum = 1.0 / ModuleBase::Ry_to_eV;
    for (const int axis : {2, 0})
    {
        input.assume_isolated = axis == 2 ? "mt_2d" : "pcc_2d";
        input.isolated_2d_axis = axis;
        cell.latvec = axis == 2 ? ModuleBase::Matrix3(0, 0, -5, 0, 5, 0, 20, 0, 0)
                                : ModuleBase::Matrix3(0, 0, -20, 0, 5, 0, 5, 0, 0);
        const std::function<std::string(double, double, int)> profile = [&](double step, double slope, int width) {
            for (int ir = 0; ir < size; ++ir)
            {
                const int plane = axis == 2 ? ir % n : ir / n / n;
                const bool slab = plane >= width && plane <= n - width;
                density[ir] = slab ? 0.01 : 0.0;
                potential[ir] = slab ? 0.0 : vacuum + (plane > n / 2 ? step : 0.0) + slope * plane;
            }
            std::ostringstream log;
            ModuleIO::output_vacuum_level(&cell, input, &rho, potential.data(), n, n, n, size, size, n, 0, log);
            return log.str();
        };
        const std::string no_plateau = "No single vacuum plateau along the open axis.\n";
        EXPECT_EQ(profile(0.0, 0.0, 3), "The vacuum level is 1 eV\n");
        EXPECT_EQ(profile(0.1, 0.0, 3), no_plateau);
        EXPECT_EQ(profile(0.0, 0.1, 3), no_plateau);
        EXPECT_EQ(profile(0.0, 0.0, 1), no_plateau);
    }
}

TEST(PrintForce, IsolationLabelsMatchTheSelectedMethod)
{
    UnitCell cell;
    PWForceResult result;
    result.shifted = true;
    result.local.create(cell.nat, 3);
    result.nonlocal.create(cell.nat, 3);
    result.core.create(cell.nat, 3);
    result.ion.create(cell.nat, 3);
    result.scc.create(cell.nat, 3);
    result.pcc.create(cell.nat, 3);
    result.pcc(0, 0) = 1.0;
    Input_para& input = TestParameters::input();
    const std::string saved_method = input.assume_isolated;
    const std::string path = testing::TempDir() + "force-parts-" + std::to_string(getpid());
    const std::string mt = "#MT       FORCE (eV/Angstrom)#";
    const std::string pcc = "#PCC      FORCE (eV/Angstrom)#";
    const std::string methods[] = {"mt_0d", "mt_2d", "pcc_0d", "pcc_2d", "none"};
    for (const std::string& method : methods)
    {
        SCOPED_TRACE(method);
        input.assume_isolated = method;
        for (const bool details : {true, false})
        {
            std::ofstream log(path);
            ModuleIO::out_force_parts(&log, cell, result, details);
            log.close();
            std::ifstream file(path);
            std::ostringstream contents;
            contents << file.rdbuf();
            const std::string output = contents.str();
            const bool is_mt = method == "mt_0d" || method == "mt_2d";
            const bool is_pcc = method == "pcc_0d" || method == "pcc_2d";
            EXPECT_EQ(output.find(mt) != std::string::npos, details && is_mt);
            EXPECT_EQ(output.find(pcc) != std::string::npos, details && is_pcc);
            EXPECT_EQ(output.find("25.7110532015") != std::string::npos, details && (is_mt || is_pcc));
        }
    }
    input.assume_isolated = saved_method;
    std::remove(path.c_str());
}

TEST(PrintForce, PrintForce)
{
    UnitCell ucell;
    TestParameters::input().test_force = 1;
    std::string name = "TOTAL-FORCE";
    ModuleBase::matrix force(2, 3);
    force(0, 0) = 1.0;
    force(0, 1) = 2.0;
    force(0, 2) = 3.0;
    force(1, 0) = 0.0;
    force(1, 1) = 0.0;
    force(1, 2) = 0.0;

    std::ofstream ofs("running_force.txt");
    ModuleIO::print_force(ofs, ucell, name, force, false);
    ofs.close();

    std::ifstream ifs("running_force.txt");
    std::string output_str;

    getline(ifs, output_str);
    getline(ifs, output_str); // mohan add 2025-06-22
    EXPECT_THAT(output_str, testing::HasSubstr("#TOTAL-FORCE#"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str,
                testing::HasSubstr("-------------------------------------------------------------------------"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str,
                testing::HasSubstr("    Atoms              Force_x              Force_y              Force_z"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str,
                testing::HasSubstr("-------------------------------------------------------------------------"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str,
                testing::HasSubstr("Al1        25.7110532015        51.4221064030        77.1331596044"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str,
                testing::HasSubstr("Al2         0.0000000000         0.0000000000         0.0000000000"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str,
                testing::HasSubstr("-------------------------------------------------------------------------"));

    ifs.close();
    std::remove("running_force.txt");
}

TEST(PrintStress, PrintStress)
{
    ModuleBase::matrix stress(3, 3);
    stress(0, 0) = 1.0;
    stress(0, 1) = 2.0;
    stress(0, 2) = 3.0;
    stress(1, 0) = 0.0;
    stress(1, 1) = 0.0;
    stress(1, 2) = 0.0;
    stress(2, 0) = 0.0;
    stress(2, 1) = 0.0;
    stress(2, 2) = 0.0;

    std::ofstream ofs("running_stress.txt");
    bool screen = false;
    ModuleIO::print_stress("TOTAL-STRESS", stress, screen, false, ofs);
    ofs.close();

    std::ifstream ifs("running_stress.txt");
    std::string output_str;
    getline(ifs, output_str);
    getline(ifs, output_str); // mohan add 2025-06-22
    EXPECT_THAT(output_str, testing::HasSubstr(" #TOTAL-STRESS (kbar)#"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("----------------------------------------------------------------"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("             Stress_x             Stress_y             Stress_z"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("----------------------------------------------------------------"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("   147105.2279754489    294210.4559508978    441315.6839263467"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("        0.0000000000         0.0000000000         0.0000000000"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("        0.0000000000         0.0000000000         0.0000000000"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("----------------------------------------------------------------"));

    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr(" #TOTAL-PRESSURE# (EXCLUDE KINETIC PART OF IONS): 49035.075992 kbar"));
    ifs.close();
    std::remove("running_stress.txt");
}

int main(int argc, char** argv)
{
#ifdef __MPI
    setupmpi(argc, argv, GlobalV::NPROC, GlobalV::MY_RANK);
    int kpar = 1;
    divide_pools(GlobalV::NPROC,
                 GlobalV::MY_RANK,
                 GlobalV::NPROC_IN_POOL,
                 kpar,
                 GlobalV::MY_POOL,
                 GlobalV::RANK_IN_POOL);
#endif

    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();

#ifdef __MPI
    finishmpi();
#endif
    return result;
}
