#include "lj_test_solver.h"
#include "source_cell/dom_decomp.h"
#include "source_md/nhchain.h"
#include "source_md/unittests/setcell.h"
#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <cmath>
#include <limits>
#define doublethreshold 1e-12
/************************************************
 *  unit test of functions in nhchain.h
 ***********************************************/

/**
 * - Tested Function
 *   - Nose_Hoover::setup
 *     - init before running md, calculate energy, force, and stress of the initial configuration.
 *
 *   - Nose_Hoover::first_half
 *     - the first half of equation of motion, update velocities and positions
 *
 *   - Nose_Hoover::second_half
 *     - the second half of equation of motion, update velocities
 *
 *   - Nose_Hoover::write_restart
 *     - write the information into files used for MD restarting
 *
 *   - Nose_Hoover::restart
 *     - restart MD when md_restart is true
 *
 *   - Nose_Hoover::print_md
 *     - output MD information such as energy, temperature, and pressure
 */
class NHC_test : public testing::Test
{
  protected:
    MD_base *mdrun;
    UnitCell ucell;
    MDCell mdcell;
    DomainDecomposition decomp;
    Input_para inp;
    ModuleESolver::ESolver *p_esolver;
    /// the md writers take the directory explicitly, so the test owns it
    const std::string out_dir = "./";
    const std::string readin_dir = "./";

    void SetUp()
    {
        Setcell::setupcell(ucell);
        Setcell::parameters(inp);

        p_esolver = make_lj_test_solver();
        inp.mdp.md_type = "npt";
        inp.mdp.md_pmode = "tri";
        inp.mdp.md_pfirst = 1;
        inp.mdp.md_plast = 1;
        mdcell = Setcell::setup_mdcell(ucell);
        decomp.init(ModuleBase::world_comm_domain(), mdcell.latvec(), mdcell.lat0(), 0.0, 0.0);
        p_esolver->before_all_runners(mdcell, inp);
        mdrun = new Nose_Hoover(inp.mdp, inp.cal_stress, inp.init_vel, /*my_rank=*/0, mdcell);
        mdrun->setup(p_esolver, readin_dir, decomp);
    }

    void TearDown()
    {
        delete mdrun;
        delete p_esolver;
    }

    // Keep the volume fixed and impose only a shear stress on the first step.
    std::string shear_step(const double frequency, const double shear_stress)
    {
        inp.mdp.md_pfreq = frequency;
        inp.mdp.md_pfirst = 0.0;
        inp.mdp.md_plast = 0.0;
        Nose_Hoover nhc(inp.mdp, inp.cal_stress, inp.init_vel, 0, mdcell);
        MD_base &runner = nhc;
        runner.setup(p_esolver, readin_dir, decomp);
        for (LocalAtom &atom : mdcell.owned_atoms())
        {
            atom.vel.set(0.0, 0.0, 0.0);
        }
        runner.virial.zero_out();
        runner.virial(0, 1) = shear_stress;
        runner.virial(1, 0) = shear_stress;
        runner.step_ = 1;
        runner.step_rst_ = 2;
        const std::string test_name = testing::UnitTest::GetInstance()->current_test_info()->name();
        const std::string log_path = testing::TempDir() + test_name + ".log";
        std::ofstream log(log_path);
        EXPECT_TRUE(log.is_open());
        runner.first_half(log);
        log.close();
        std::ifstream saved(log_path);
        std::string message;
        std::getline(saved, message);
        return message;
    }

    void run_barostat(const double thermostat_velocity, const double barostat_kinetic_energy)
    {
        Nose_Hoover *nhc = static_cast<Nose_Hoover *>(mdrun);
        inp.mdp.md_pchain = 1;
        inp.mdp.md_pmode = "iso";
        nhc->md_dt = 1.0;
        nhc->t_target = 1.0;
        nhc->mass_peta[0] = std::numeric_limits<double>::max();
        nhc->v_peta[0] = thermostat_velocity;
        nhc->v_peta[1] = 0.0;
        nhc->g_peta[0] = 0.0;

        // Isolate the first integration substep and one lattice component.
        std::fill(nhc->w, nhc->w + nhc->nys, 0.0);
        nhc->w[0] = 1.0;
        std::fill(nhc->pflag, nhc->pflag + 6, 0);
        nhc->pflag[0] = 1;
        nhc->mass_omega[0] = 1.0;
        nhc->v_omega[0] = std::sqrt(barostat_kinetic_energy);
        nhc->baro_thermo();
    }
};

TEST_F(NHC_test, BarostatRejectsZeroScale)
{
    // exp(-2000 / 2) underflows to zero.
    EXPECT_EXIT(run_barostat(2000.0, 1.0), testing::ExitedWithCode(1), "");
}

TEST_F(NHC_test, BarostatRejectsInfiniteScale)
{
    // exp(2000 / 2) overflows to infinity.
    EXPECT_EXIT(run_barostat(-2000.0, 1.0), testing::ExitedWithCode(1), "");
}

TEST_F(NHC_test, BarostatRejectsNaNScale)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_EXIT(run_barostat(nan, 1.0), testing::ExitedWithCode(1), "");
}

TEST_F(NHC_test, BarostatRejectsNonFiniteKineticEnergy)
{
    // The scale remains finite, but its square overflows the kinetic energy.
    const double energy = std::numeric_limits<double>::max() / 2.0;
    EXPECT_EXIT(run_barostat(-2.0, energy), testing::ExitedWithCode(1), "");
}

TEST_F(NHC_test, warns_on_large_shear_with_strong_pressure_coupling)
{
    const std::string output = shear_step(1.0, 2.0e-5);
    EXPECT_THAT(output, testing::HasSubstr("Large NPT cell deformation at MD step 4"));
    EXPECT_THAT(output, testing::HasSubstr("V_new/V_old = 1. Check"));
    EXPECT_THAT(output, testing::HasSubstr("md_pfreq = 1 fs^-1 (default 0.0025 fs^-1 for md_dt = 1 fs)"));
}

TEST_F(NHC_test, quiet_on_small_shear_with_strong_pressure_coupling)
{
    const std::string output = shear_step(1.0, 1.0e-7);
    EXPECT_THAT(output, testing::Not(testing::HasSubstr("Large NPT cell deformation")));
}

TEST_F(NHC_test, quiet_on_large_shear_with_default_pressure_coupling)
{
    const double default_pfreq = inp.mdp.default_pfreq();
    const double initial_length = mdcell.latvec().e11;
    const std::string output = shear_step(default_pfreq, 3.2);
    EXPECT_GT(mdcell.latvec().e21, 0.01 * initial_length);
    EXPECT_THAT(output, testing::Not(testing::HasSubstr("Large NPT cell deformation")));
}

TEST_F(NHC_test, setup)
{
    EXPECT_NEAR(mdrun->t_current * ModuleBase::Hartree_to_K, 299.99999999999994, doublethreshold);
    EXPECT_NEAR(mdrun->stress(0, 0), 6.0100555286436806e-06, doublethreshold);
    EXPECT_NEAR(mdrun->stress(0, 1), -1.4746713013791574e-06, doublethreshold);
    EXPECT_NEAR(mdrun->stress(0, 2), 1.5039983732220751e-06, doublethreshold);
    EXPECT_NEAR(mdrun->stress(1, 0), -1.4746713013791574e-06, doublethreshold);
    EXPECT_NEAR(mdrun->stress(1, 1), 3.4437172989317909e-06, doublethreshold);
    EXPECT_NEAR(mdrun->stress(1, 2), -1.251414906590483e-06, doublethreshold);
    EXPECT_NEAR(mdrun->stress(2, 0), 1.5039983732220751e-06, doublethreshold);
    EXPECT_NEAR(mdrun->stress(2, 1), -1.251414906590483e-06, doublethreshold);
    EXPECT_NEAR(mdrun->stress(2, 2), 1.6060561926126463e-06, doublethreshold);
}

TEST_F(NHC_test, BarostatChainDoesNotDependOnParticleThermostatFrequency)
{
    MDCell alternate_cell = Setcell::setup_mdcell(ucell);
    DomainDecomposition alternate_decomp;
    const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
    alternate_decomp.init(domain, alternate_cell.latvec(), alternate_cell.lat0(), 0.0, 0.0);
    p_esolver->before_all_runners(alternate_cell, inp);

    MD_para alternate_parameters = inp.mdp;
    alternate_parameters.md_tfreq *= 2.0;
    Nose_Hoover alternate(alternate_parameters, inp.cal_stress, inp.init_vel, 0, alternate_cell);
    MD_base& alternate_run = alternate;
    alternate_run.setup(p_esolver, readin_dir, alternate_decomp);

    const std::string log_file = testing::TempDir() + "nhc_barostat_chain.log";
    std::ofstream running_log(log_file.c_str());
    ASSERT_TRUE(running_log.good());
    mdrun->first_half(running_log);
    alternate_run.first_half(running_log);

    const Nose_Hoover* full_chain = dynamic_cast<const Nose_Hoover*>(mdrun);
    ASSERT_NE(full_chain, nullptr);
    for (int m = 0; m < inp.mdp.md_pchain; ++m)
    {
        EXPECT_NEAR(full_chain->get_v_peta()[m], alternate.get_v_peta()[m], 1.0e-12);
    }
    running_log.close();
    EXPECT_EQ(std::remove(log_file.c_str()), 0);
}

TEST_F(NHC_test, first_half)
{
    mdrun->first_half(GlobalV::ofs_running);

    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[0]).x, -0.00035596392702161582, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[0]).y, 0.00026566987683715606, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[0]).z, -6.4082739615824722e-05, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[1]).x, 0.00037007414441809518, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[1]).y, -0.00052501803299631633, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[1]).z, 0.00044091358349508534, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[2]).x, -0.00036876922955593201, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[2]).y, -2.6151466573228018e-05, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[2]).z, -0.00024731533582713971, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[3]).x, 0.00035465901216238645, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[3]).y, 0.00028549962273273618, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[3]).z, -0.00012951550805257814, doublethreshold);

    EXPECT_NEAR(mdcell.owned_atoms()[0].vel.x, -0.00010335325828338315, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[0].vel.y, 6.6973537793984337e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[0].vel.z, -1.4644123959592966e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[1].vel.x, 0.00010943331752057692, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[1].vel.y, -0.00013283409023334643, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[1].vel.z, 0.00010075713383789103, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[2].vel.x, -0.00010717693628353973, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[2].vel.y, -6.2046899135633754e-06, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[2].vel.z, -5.6516254714969195e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[3].vel.x, 0.00010109687704718878, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[3].vel.y, 7.2065242353013738e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[3].vel.z, -2.9596755163433345e-05, doublethreshold);
}

TEST_F(NHC_test, second_half)
{
    mdrun->first_half(GlobalV::ofs_running);
    mdrun->second_half();

    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[0]).x, -0.00035596392702161582, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[0]).y, 0.00026566987683715606, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[0]).z, -6.4082739615824722e-05, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[1]).x, 0.00037007414441809518, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[1]).y, -0.00052501803299631633, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[1]).z, 0.00044091358349508534, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[2]).x, -0.00036876922955593201, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[2]).y, -2.6151466573228018e-05, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[2]).z, -0.00024731533582713971, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[3]).x, 0.00035465901216238645, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[3]).y, 0.00028549962273273618, doublethreshold);
    EXPECT_NEAR(Setcell::fractional_displacement(mdcell.owned_atoms()[3]).z, -0.00012951550805257814, doublethreshold);

    EXPECT_NEAR(mdcell.owned_atoms()[0].vel.x, -8.4972683205367143e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[0].vel.y, 6.6834262571392232e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[0].vel.z, -1.6287026488367857e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[1].vel.x, 7.8726485842843947e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[1].vel.y, -0.00012727726730227848, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[1].vel.z, 0.00011206092711573642, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[2].vel.x, -9.0636235945876312e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[2].vel.y, -9.9771188254262979e-06, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[2].vel.z, -6.285672943672849e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[3].vel.x, 9.6882433309157637e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[3].vel.y, 7.0420123556394411e-05, doublethreshold);
    EXPECT_NEAR(mdcell.owned_atoms()[3].vel.z, -3.2917171190756263e-05, doublethreshold);
}

TEST_F(NHC_test, write_restart)
{
    mdrun->first_half(GlobalV::ofs_running);
    mdrun->second_half();

    mdrun->step_ = 1;
    mdrun->step_rst_ = 2;
    mdrun->write_restart(out_dir);

    std::ifstream ifs("Restart_md.txt");
    std::string output_str;
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("3"));
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("0.000950045"));
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("4"));
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("-0.0626326   -0.578523   -0.462472   -0.424503   "));
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("-0.00658882   -0.0304055   -0.0188618   -0.0175663   "));
    getline(ifs, output_str);
    EXPECT_THAT(
        output_str, testing::HasSubstr("0.0139364   -0.00254565   -0.0214115   -0.0151617   0.0149971   -0.011314   "));
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("4"));
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("-1.67084   1.24657   0.245237   -0.381581   "));
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr("-0.0105736   0.0450664   0.0585341   0.00205727   "));
    ifs.close();
}

TEST_F(NHC_test, restart)
{
    mdrun->restart(readin_dir);
    remove("Restart_md.txt");

    Nose_Hoover *nhc = dynamic_cast<Nose_Hoover *>(mdrun);
    EXPECT_EQ(mdrun->step_rst_, 3);
    EXPECT_EQ(inp.mdp.md_tchain, 4);
    EXPECT_EQ(inp.mdp.md_pchain, 4);
    EXPECT_EQ(nhc->get_eta()[0], -0.0626326);
    EXPECT_EQ(nhc->get_eta()[1], -0.578523);
    EXPECT_EQ(nhc->get_eta()[2], -0.462472);
    EXPECT_EQ(nhc->get_eta()[3], -0.424503);
    EXPECT_EQ(nhc->get_v_eta()[0], -0.00658882);
    EXPECT_EQ(nhc->get_v_eta()[1], -0.0304055);
    EXPECT_EQ(nhc->get_v_eta()[2], -0.0188618);
    EXPECT_EQ(nhc->get_v_eta()[3], -0.0175663);
    EXPECT_EQ(nhc->get_v_omega()[0], 0.0139364);
    EXPECT_EQ(nhc->get_v_omega()[1], -0.00254565);
    EXPECT_EQ(nhc->get_v_omega()[2], -0.0214115);
    EXPECT_EQ(nhc->get_v_omega()[3], -0.0151617);
    EXPECT_EQ(nhc->get_v_omega()[4], 0.0149971);
    EXPECT_EQ(nhc->get_v_omega()[5], -0.011314);
    EXPECT_EQ(nhc->get_peta()[0], -1.67084);
    EXPECT_EQ(nhc->get_peta()[1], 1.24657);
    EXPECT_EQ(nhc->get_peta()[2], 0.245237);
    EXPECT_EQ(nhc->get_peta()[3], -0.381581);
    EXPECT_EQ(nhc->get_v_peta()[0], -0.0105736);
    EXPECT_EQ(nhc->get_v_peta()[1], 0.0450664);
    EXPECT_EQ(nhc->get_v_peta()[2], 0.0585341);
    EXPECT_EQ(nhc->get_v_peta()[3], 0.00205727);
}

TEST_F(NHC_test, print_md)
{
    std::ofstream ofs("running_nhchain.log");
    mdrun->print_md(ofs, true);
    ofs.close();

    std::ifstream ifs("running_nhchain.log");
    std::string output_str;
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr(" MD STEP: 1"));
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr(" ELECTRONIC      PART OF STRESS: 0.24609992 kbar"));
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr(" IONIC (KINETIC) PART OF STRESS: 0.83853919 kbar"));
    getline(ifs, output_str);
    EXPECT_THAT(output_str, testing::HasSubstr(" MD PRESSURE (ELECTRONS+IONS)  : 1.0846391 kbar"));
    std::string stress_block;
    while (getline(ifs, output_str) && output_str.find(" ---") == std::string::npos)
    {
        stress_block += output_str + "\n";
    }
    EXPECT_THAT(stress_block, testing::HasSubstr(" VIRIAL (kbar):"));
    EXPECT_THAT(stress_block, testing::HasSubstr(" MD TOTAL STRESS (kbar):"));
    EXPECT_THAT(
        output_str,
        testing::HasSubstr(
            " ------------------------------------------------------------------------------------------------"));
    getline(ifs, output_str);
    EXPECT_THAT(
        output_str,
        testing::HasSubstr(
            " Energy (Ry)         Potential (Ry)      Kinetic (Ry)        Temperature (K)     Pressure (kbar)     "));
    getline(ifs, output_str);
    EXPECT_THAT(
        output_str,
        testing::HasSubstr(
            " -0.01536523561      -0.02391563725      0.008550401641      300                 1.0846391           "));
    getline(ifs, output_str);
    EXPECT_THAT(
        output_str,
        testing::HasSubstr(
            " ------------------------------------------------------------------------------------------------"));
    ifs.close();
    // remove("running_nhchain.log");
}
