#include <string>
#include <cstdio>

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "source_cell/klist.h"
#include "source_estate/elecstate.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_pot/efield.h"
#include "source_estate/module_pot/gatefield.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/parameter.h"
#include "source_estate/elecstate_print.h"
/***************************************************************
 *  mock functions
 ****************************************************************/
namespace elecstate
{
const double* ElecState::getRho(int spin) const
{
    return &(this->eferm.ef);
} // just for mock
double Efield::etotefield = 1.1;
double elecstate::Gatefield::etotgatefield = 2.2;

} // namespace elecstate
UnitCell::UnitCell(){}
UnitCell::~UnitCell(){}
Magnetism::Magnetism(){}
Magnetism::~Magnetism(){}

Charge::Charge()
{
}
Charge::~Charge()
{
}
SepPot::SepPot(){}
SepPot::~SepPot(){}
Sep_Cell::Sep_Cell() noexcept {}
Sep_Cell::~Sep_Cell() noexcept {}

int XC_Functional::func_type = 0;
bool XC_Functional::ked_flag = false;

/***************************************************************
 *  unit test of functions in elecstate_print.cpp
 ****************************************************************/

/**
 * - Tested functions:
 *   - ElecState::print_format()
 */

class ElecStatePrintTest : public ::testing::Test
{
  protected:
    elecstate::ElecState elecstate;
    UnitCell ucell;
    /// print_etot() takes the INPUT parameters and the two-Fermi flag as
    /// arguments, so the fixture owns them instead of writing the global
    /// parameter singleton.
    Input_para inp;
    bool two_fermi = false;
    std::string output;
    std::ifstream ifs;
    std::ofstream ofs;
    K_Vectors* p_klist;
    void SetUp()
    {
        p_klist = new K_Vectors;
        p_klist->set_nks(2);
        p_klist->set_nkstot(2);
        p_klist->isk = {0, 1};
        p_klist->ngk = {100, 101};
        p_klist->kvec_c.resize(2);
        p_klist->kvec_c[0].set(0.1, 0.11, 0.111);
        p_klist->kvec_c[1].set(0.2, 0.22, 0.222);
        p_klist->ik2iktot.resize(2);
        p_klist->ik2iktot[0] = 0;
        p_klist->ik2iktot[1] = 1;
        // initialize klist of elecstate
        elecstate.klist = p_klist;
        // initialize ekb of elecstate
        elecstate.ekb.create(2, 2);
        elecstate.ekb(0, 0) = 1.0;
        elecstate.ekb(0, 1) = 2.0;
        elecstate.ekb(1, 0) = 3.0;
        elecstate.ekb(1, 1) = 4.0;
        // initialize wg of elecstate
        elecstate.wg.create(2, 2);
        elecstate.wg(0, 0) = 0.1;
        elecstate.wg(0, 1) = 0.2;
        elecstate.wg(1, 0) = 0.3;
        elecstate.wg(1, 1) = 0.4;
        ucell.magnet.tot_mag = 1.1;
        ucell.magnet.abs_mag = 2.2;
        ucell.magnet.tot_mag_nc[0] = 3.3;
        ucell.magnet.tot_mag_nc[1] = 4.4;
        ucell.magnet.tot_mag_nc[2] = 5.5;
        inp.ks_solver = "dav";
    }
    void TearDown()
    {
        delete p_klist;
    }
};

TEST_F(ElecStatePrintTest, PrintFormat)
{
    GlobalV::ofs_running.open("test.dat", std::ios::out);
    elecstate::print_format("test", 0.1);
    GlobalV::ofs_running.close();
    ifs.open("test.dat", std::ios::in);
    std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    EXPECT_THAT(str, testing::HasSubstr("test                          +0.1                      +1.36057"));
    ifs.close();
    std::remove("test.dat");
}

TEST_F(ElecStatePrintTest, PrintEtot)
{
    GlobalV::ofs_running.open("test.dat", std::ios::out);
    bool converged = false;
    int iter = 1;
    double scf_thr = 0.1;
    double scf_thr_kin = 0.0;
    double duration = 2.0;
    double pw_diag_thr = 0.1;
    int avg_iter = 2;
    bool print = true;
    elecstate.charge = new Charge;
    elecstate.charge->nrxx = 100;
    elecstate.charge->nxyz = 1000;
    inp.out_freq_elec = 1;
    inp.imp_sol = true;
    inp.efield_flag = true;
    inp.gate_flag = true;
    two_fermi = true;
    GlobalV::MY_RANK = 0;
    inp.basis_type = "pw";
    inp.nspin = 2;

    // iteration of different vdw_method
    std::vector<std::string> vdw_methods = {"d2", "d3_0", "d3_bj"};
    for (int i = 0; i < vdw_methods.size(); i++)
    {
        inp.vdw_method = vdw_methods[i];
        elecstate::print_etot(ucell.magnet,elecstate, converged, iter, inp.scf_nmax, scf_thr,
        scf_thr_kin, duration, inp, two_fermi, 0.0, false, pw_diag_thr, avg_iter, false);
    }

    // iteration of different ks_solver
    std::vector<std::string> ks_solvers = {"cg", "lapack", "genelpa", "dav", "scalapack_gvx", "cusolver"};
    for (int i = 0; i < ks_solvers.size(); i++)
    {
        inp.ks_solver = ks_solvers[i];
        testing::internal::CaptureStdout();

        elecstate::print_etot(ucell.magnet,elecstate,converged, iter, inp.scf_nmax, scf_thr,
        scf_thr_kin, duration, inp, two_fermi, 0.0, false, pw_diag_thr, avg_iter, print);

        output = testing::internal::GetCapturedStdout();
        if (inp.ks_solver == "cg")
        {
            EXPECT_THAT(output, testing::HasSubstr("CG"));
        }
        else if (inp.ks_solver == "lapack")
        {
            EXPECT_THAT(output, testing::HasSubstr("LA"));
        }
        else if (inp.ks_solver == "genelpa")
        {
            EXPECT_THAT(output, testing::HasSubstr("GE"));
        }
        else if (inp.ks_solver == "dav")
        {
            EXPECT_THAT(output, testing::HasSubstr("DA"));
        }
        else if (inp.ks_solver == "scalapack_gvx")
        {
            EXPECT_THAT(output, testing::HasSubstr("GV"));
        }
        else if (inp.ks_solver == "cusolver")
        {
            EXPECT_THAT(output, testing::HasSubstr("CU"));
        }
    }
    GlobalV::ofs_running.close();
    ifs.open("test.dat", std::ios::in);
    std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    EXPECT_THAT(str, testing::HasSubstr("Electron density deviation = 0.1"));
    EXPECT_THAT(str, testing::HasSubstr("Diago Threshold = 0.1"));
    EXPECT_THAT(str, testing::HasSubstr("E_KohnSham"));
    EXPECT_THAT(str, testing::HasSubstr("E_vdwD2"));
    EXPECT_THAT(str, testing::HasSubstr("E_vdwD3"));
    EXPECT_THAT(str, testing::HasSubstr("E_sol_el"));
    EXPECT_THAT(str, testing::HasSubstr("E_sol_cav"));
    EXPECT_THAT(str, testing::HasSubstr("E_efield"));
    EXPECT_THAT(str, testing::HasSubstr("E_gatefield"));
    ifs.close();
    delete elecstate.charge;
    std::remove("test.dat");
}

TEST_F(ElecStatePrintTest, PrintEtotColorS2)
{
    bool converged = false;
    int iter = 1;
    double scf_thr = 2.0;
    double scf_thr_kin = 0.0;
    double duration = 2.0;
    double pw_diag_thr = 0.1;
    int avg_iter = 2;
    bool print = true;
    elecstate.charge = new Charge;
    elecstate.charge->nrxx = 100;
    elecstate.charge->nxyz = 1000;

    inp.out_freq_elec = 1;
    inp.imp_sol = true;
    inp.efield_flag = true;
    inp.gate_flag = true;
    two_fermi = true;
    inp.nspin = 2;
    GlobalV::MY_RANK = 0;

    elecstate::print_etot(ucell.magnet,elecstate,converged, iter, inp.scf_nmax, scf_thr,
    scf_thr_kin, duration, inp, two_fermi, 0.0, false, pw_diag_thr, avg_iter, print);

    delete elecstate.charge;
}


TEST_F(ElecStatePrintTest, PrintEtotColorS4)
{
    bool converged = false;
    int iter = 1;
    double scf_thr = 0.1;
    double scf_thr_kin = 0.0;
    double duration = 2.0;
    double pw_diag_thr = 0.1;
    int avg_iter = 2;
    bool print = true;
    elecstate.charge = new Charge;
    elecstate.charge->nrxx = 100;
    elecstate.charge->nxyz = 1000;

    inp.out_freq_elec = 1;
    inp.imp_sol = true;
    inp.efield_flag = true;
    inp.gate_flag = true;
    two_fermi = true;
    inp.nspin = 4;
    inp.noncolin = true;
    GlobalV::MY_RANK = 0;

    elecstate::print_etot(ucell.magnet,elecstate, converged, iter, inp.scf_nmax, scf_thr, scf_thr_kin,
    duration, inp, two_fermi, 0.0, false, pw_diag_thr, avg_iter, print);

    delete elecstate.charge;
}

TEST_F(ElecStatePrintTest, PrintEtotSDFTPure)
{
    bool converged = false;
    int iter = 1;
    double scf_thr = 0.1;
    double scf_thr_kin = 0.0;
    double duration = 2.0;
    double pw_diag_thr = 0.1;
    int avg_iter = 2;
    bool print = true;
    elecstate.charge = new Charge;
    elecstate.charge->nrxx = 100;
    elecstate.charge->nxyz = 1000;

    inp.out_freq_elec = 1;
    inp.nspin = 1;
    GlobalV::MY_RANK = 0;
    // Pure SDFT: nbands=0, no KS diagonalization -> ITER column should show CT
    inp.esolver_type = "sdft";
    inp.nbands = 0;
    inp.ks_solver = "cg";

    testing::internal::CaptureStdout();
    elecstate::print_etot(ucell.magnet, elecstate, converged, iter, inp.scf_nmax, scf_thr,
                          scf_thr_kin, duration, inp, two_fermi, 0.0, false, pw_diag_thr, avg_iter, print);
    output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("CT"));

    delete elecstate.charge;
}

TEST_F(ElecStatePrintTest, PrintEtotSDFTMixed)
{
    bool converged = false;
    int iter = 1;
    double scf_thr = 0.1;
    double scf_thr_kin = 0.0;
    double duration = 2.0;
    double pw_diag_thr = 0.1;
    int avg_iter = 2;
    bool print = true;
    elecstate.charge = new Charge;
    elecstate.charge->nrxx = 100;
    elecstate.charge->nxyz = 1000;

    inp.out_freq_elec = 1;
    inp.nspin = 1;
    GlobalV::MY_RANK = 0;
    // Mixed SDFT: nbands>0, still diagonalizes KS orbitals -> ITER column shows ks_solver label
    inp.esolver_type = "sdft";
    inp.nbands = 5;
    inp.ks_solver = "dav";

    testing::internal::CaptureStdout();
    elecstate::print_etot(ucell.magnet, elecstate, converged, iter, inp.scf_nmax, scf_thr,
                          scf_thr_kin, duration, inp, two_fermi, 0.0, false, pw_diag_thr, avg_iter, print);
    output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("DA"));

    delete elecstate.charge;
}

TEST_F(ElecStatePrintTest, OccupationResidualLogOnlyForOnsiteDftu)
{
    const std::string path = testing::TempDir() + "abacus-occupation-residual-print.log";
    elecstate.charge = new Charge;
    elecstate.charge->nrxx = 100;
    elecstate.charge->nxyz = 1000;
    inp.out_freq_elec = 1;
    inp.nspin = 1;
    GlobalV::MY_RANK = 0;
    std::ofstream& running = GlobalV::ofs_running;
    running.open(path);
    for (const int method : {0, 1, 2})
    {
        inp.dft_plus_u = method;
        elecstate::print_etot(ucell.magnet, elecstate, false, 1, inp.scf_nmax, 0.1,
                              0.0, 0.0, inp, two_fermi, 0.125, true, 0.0, 0.0, false, -1.0);
    }
    inp.dft_plus_u = 1;
    elecstate::print_etot(ucell.magnet, elecstate, false, 1, inp.scf_nmax, 0.1,
                          0.0, 0.0, inp, two_fermi, 0.0, false, 0.0, 0.0, false, -1.0);
    running.close();
    std::ifstream log(path);
    std::string line;
    int residual_lines = 0;
    bool numeric = false;
    bool unavailable = false;
    while (std::getline(log, line))
    {
        if (line.find("DFT+U occupation residual") != std::string::npos)
        {
            ++residual_lines;
            numeric = numeric || line.find("0.125") != std::string::npos;
            unavailable = unavailable || line.find("N/A") != std::string::npos;
        }
    }
    EXPECT_EQ(residual_lines, 2);
    EXPECT_TRUE(numeric);
    EXPECT_TRUE(unavailable);
    log.close();
    std::remove(path.c_str());
    delete elecstate.charge;
}
