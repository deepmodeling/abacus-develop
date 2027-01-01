#include "source_base/constants.h"
#include "source_base/parallel_global.h"
#include "source_estate/elecstate.h"
#include "source_estate/module_pot/efield.h"
#include "source_estate/module_pot/gatefield.h"
#include "source_estate/module_pot/h_hartree_pw.h"
#include "source_io/module_parameter/input_parameter.h"
#include "gtest/gtest.h"

#include "source_cell/klist.h"
#include <cmath>
#include <string>
#include <vector>

/***************************************************************
 *  unit test of functions in elecstate_energy.cpp
 ****************************************************************/

/**
 * - Tested functions:
 */

class ElecStateEnergyTest : public ::testing::Test
{
  protected:
    elecstate::ElecState *elecstate = nullptr;
    ModulePW::PW_Basis basis;
    UnitCell cell;
    Charge charge;
    std::vector<double> density;
    double *channel = nullptr;
    /// cal_energies() takes the flags that gate the optional energy terms
    /// explicitly, so the fixture owns them instead of staging them in the
    /// global parameter singleton. The values mirror the Input_para defaults,
    /// except sc_mag_switch, which the original fixture turned on.
    int imp_sol = 0;
    bool sc_mag_switch = true;
    int dft_plus_u = 0;
    std::string assume_isolated = "none";
    /// band count the bandgap cases build their ekb matrix with
    int nbands = 6;
    void SetUp() override
    {
        elecstate = new elecstate::ElecState;
        GlobalV::NPROC_IN_POOL = 1;
        basis.initmpi(1, 0, MPI_COMM_SELF);
        cell.lat0 = 12.0;
        cell.latvec = ModuleBase::Matrix3{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        basis.initgrids(cell.lat0, cell.latvec, 8, 8, 8);
        basis.initparameters(false, 4.0);
        basis.setuptransform();
        basis.collect_local_pw();
        cell.omega = basis.omega;
        density.assign(basis.nrxx, 1.0 / cell.omega);
        channel = density.data();
        charge.nspin = 1;
        charge.rho = &channel;
        charge.rhopw = &basis;
        elecstate->charge = &charge;
        elecstate->pot = new elecstate::Potential(
            &basis, &basis, &cell, nullptr, nullptr, nullptr, &elecstate->f_en.etxc, &elecstate->f_en.vtxc, nullptr);
        elecstate::H_Hartree_pw::hartree_energy = 0.1;
        elecstate::Efield::etotefield = 0.2;
        elecstate::Gatefield::etotgatefield = 0.3;
        surchem::Ael = 0.4;
        surchem::Acav = 0.5;
        elecstate->set_dftu_energy(0.6);
    }
    void TearDown() override { delete elecstate; }
};

TEST_F(ElecStateEnergyTest, CalEnergiesHarris)
{
    elecstate->f_en.deband_harris = 0.1;
    elecstate->cal_energies(1, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    // deband_harris + hatree + efiled + gatefield + escon
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot_harris, 0.7);
}

TEST_F(ElecStateEnergyTest, CalEnergiesHarrisImpSol)
{
    elecstate->f_en.deband_harris = 0.1;
    imp_sol = true;
    elecstate->cal_energies(1, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    // deband_harris + hatree + efiled + gatefield + esol_el + esol_cav + escon
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot_harris, 1.6);
}

TEST_F(ElecStateEnergyTest, CalEnergiesHarrisDFTU)
{
    elecstate->f_en.deband_harris = 0.1;
    dft_plus_u = 1;
    elecstate->cal_energies(1, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    // deband_harris + hatree + efiled + gatefield + edftu + escon
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot_harris, 1.3);
}

TEST_F(ElecStateEnergyTest, CalEnergiesEtot)
{
    elecstate->f_en.deband = 0.1;
    elecstate->cal_energies(2, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    // deband + hatree + efiled + gatefield + escon
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot, 0.7);
}

TEST_F(ElecStateEnergyTest, CalEnergiesEtotImpSol)
{
    elecstate->f_en.deband = 0.1;
    imp_sol = true;
    elecstate->cal_energies(2, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    // deband + hatree + efiled + gatefield + esol_el + esol_cav + escon
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot, 1.6);
}

TEST_F(ElecStateEnergyTest, CalEnergiesEtotDFTU)
{
    elecstate->f_en.deband = 0.1;
    dft_plus_u = 1;
    elecstate->cal_energies(2, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    // deband + hatree + efiled + gatefield + edftu + escon
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot, 1.3);
}

TEST_F(ElecStateEnergyTest, CalConverged)
{
    elecstate->cal_converged();
    EXPECT_TRUE(elecstate->vnew_exist);
    EXPECT_DOUBLE_EQ(elecstate->f_en.descf, 0.0);
}

TEST_F(ElecStateEnergyTest, ConstraintEnergyIsSuppliedAndReplaced)
{
    elecstate->f_en.deband_harris = 0.1;
    elecstate->f_en.deband = 0.1;
    elecstate->set_spin_constrain_energy(-0.2);
    elecstate->cal_energies(1, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    elecstate->cal_energies(2, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot_harris, 0.5);
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot, 0.5);

    // The next magnetic state replaces the contribution rather than accumulating it.
    elecstate->set_spin_constrain_energy(-0.4);
    elecstate->cal_energies(2, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    EXPECT_DOUBLE_EQ(elecstate->f_en.escon, -0.4);
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot, 0.3);

    sc_mag_switch = false;
    elecstate->cal_energies(1, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    elecstate->cal_energies(2, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    EXPECT_DOUBLE_EQ(elecstate->f_en.escon, 0.0);
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot_harris, 0.7);
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot, 0.7);
}

TEST_F(ElecStateEnergyTest, CalBandgapTrivial)
{
    elecstate->cal_bandgap();
    EXPECT_DOUBLE_EQ(elecstate->bandgap, 0.0);
}

TEST_F(ElecStateEnergyTest, CalBandgap)
{
    K_Vectors *klist = new K_Vectors;
    klist->set_nks(5);
    elecstate->klist = klist;
    elecstate->ekb.create(klist->get_nks(), nbands);
    for (int ik = 0; ik < klist->get_nks(); ik++)
    {
        for (int ib = 0; ib < nbands; ib++)
        {
            elecstate->ekb(ik, ib) = ib;
        }
    }
    elecstate->eferm.ef = 2.5;
    elecstate->cal_bandgap();
    EXPECT_DOUBLE_EQ(elecstate->bandgap, 1.0);
}

TEST_F(ElecStateEnergyTest, CalBandgapUpDwTrivial)
{
    elecstate->cal_bandgap_updw();
    EXPECT_DOUBLE_EQ(elecstate->bandgap_up, 0.0);
    EXPECT_DOUBLE_EQ(elecstate->bandgap_dw, 0.0);
}

TEST_F(ElecStateEnergyTest, CalBandgapUpDw)
{
    K_Vectors *klist = new K_Vectors;
    klist->set_nks(6);
    klist->isk.resize(6);
    for (int ik = 0; ik < klist->get_nks(); ik++)
    {
        if (ik < 3)
        {
            klist->isk[ik] = 0;
        }
        else
        {
            klist->isk[ik] = 1;
        }
    }
    elecstate->klist = klist;
    elecstate->ekb.create(klist->get_nks(), nbands);
    for (int ik = 0; ik < klist->get_nks(); ik++)
    {
        for (int ib = 0; ib < nbands; ib++)
        {
            if (ik < 3)
            {
                elecstate->ekb(ik, ib) = ib;
            }
            else
            {
                elecstate->ekb(ik, ib) = 0.5 * ib;
            }
        }
    }
    elecstate->eferm.ef_up = 0.5;
    elecstate->eferm.ef_dw = 2.1;
    elecstate->cal_bandgap_updw();
    EXPECT_DOUBLE_EQ(elecstate->bandgap_up, 1.0);
    EXPECT_DOUBLE_EQ(elecstate->bandgap_dw, 0.5);
}

TEST_F(ElecStateEnergyTest, CalBandgapBoundaryConditions)
{
    K_Vectors *klist = new K_Vectors;
    klist->set_nks(1);
    elecstate->klist = klist;
    elecstate->ekb.create(1, 1);

    // Case 1: Only VBM found (all bands below Fermi level)
    elecstate->ekb(0, 0) = -5.0;
    elecstate->eferm.ef = 0.0;
    elecstate->cal_bandgap();
    // Only VBM found, CBM is set to eferm.ef, so bandgap should be eferm.ef - vbm
    EXPECT_DOUBLE_EQ(elecstate->bandgap, 5.0);

    // Case 2: Only CBM found (all bands above Fermi level)
    elecstate->ekb(0, 0) = 5.0;
    elecstate->eferm.ef = 0.0;
    elecstate->cal_bandgap();
    // Only CBM found, VBM is set to eferm.ef, so bandgap should be cbm - eferm.ef
    EXPECT_DOUBLE_EQ(elecstate->bandgap, 5.0);
}

TEST_F(ElecStateEnergyTest, CalBandgapUpDwBoundaryConditions)
{
    K_Vectors *klist = new K_Vectors;
    klist->set_nks(2);
    klist->isk.resize(2);
    klist->isk[0] = 0; // spin up
    klist->isk[1] = 1; // spin down
    elecstate->klist = klist;
    elecstate->ekb.create(2, 1); // 2 k-points, 1 band

    // Spin UP: Only VBM (band < ef)
    elecstate->ekb(0, 0) = -5.0;
    elecstate->eferm.ef_up = 0.0;
    // Spin DW: Only CBM (band > ef)
    elecstate->ekb(1, 0) = 5.0;
    elecstate->eferm.ef_dw = 0.0;
    elecstate->cal_bandgap_updw();
    // up: Only VBM found, CBM is set to eferm.ef_up, so gap should be eferm.ef_up - vbm_up
    // dw: Only CBM found, VBM is set to eferm.ef_dw, so gap should be cbm_dw - eferm.ef_dw
    EXPECT_DOUBLE_EQ(elecstate->bandgap_up, 5.0);
    EXPECT_DOUBLE_EQ(elecstate->bandgap_dw, 5.0);
}

TEST_F(ElecStateEnergyTest, SlabProjectsExternalPressure)
{
    Input_para input;
    input.press1 = 2.0;
    input.press3 = 5.0;
    const double to_kbar = ModuleBase::RYDBERG_SI / std::pow(ModuleBase::BOHR_RADIUS_SI, 3) * 1.0e-8;
    ModuleBase::matrix stress(3, 3);
    elecstate->pot->subtract_external_pressure(input, stress);
    EXPECT_NEAR(stress(2, 2) * to_kbar, -5.0, 1.e-12);

    input.assume_isolated = "mt_2d";
    input.isolated_2d_axis = 2;
    cell.tpiba = basis.tpiba;
    elecstate->pot->pot_register({input.assume_isolated}, input);
    elecstate->pot->update_from_charge(&charge, &cell);
    stress.zero_out();
    elecstate->pot->correct_isolated_stress(stress);
    const double xx = stress(0, 0);
    elecstate->pot->subtract_external_pressure(input, stress);
    EXPECT_NEAR((stress(0, 0) - xx) * to_kbar, -2.0, 1.e-12);
    EXPECT_DOUBLE_EQ(stress(2, 2), 0.0);
}

TEST_F(ElecStateEnergyTest, AddsSccsEnergyOnceAndResetsVacuum)
{
    ModulePW::PW_Basis basis;
    basis.initmpi(1, 0, MPI_COMM_SELF);
    const ModuleBase::Matrix3 lattice{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    basis.initgrids(12.0, lattice, 16, 16, 16);
    basis.initparameters(false, 12.0);
    basis.setuptransform();
    basis.collect_local_pw();
    UnitCell cell;
    cell.lat0 = 12.0;
    cell.latvec = lattice;
    cell.omega = basis.omega;
    cell.tpiba = ModuleBase::TWO_PI / cell.lat0;
    cell.tpiba2 = cell.tpiba * cell.tpiba;
    cell.ntype = 1;
    cell.nat = 1;
    cell.atoms = new Atom[1];
    cell.atoms[0].na = 1;
    cell.atoms[0].mass = 1.0;
    cell.atoms[0].ncpp.zv = 1.0;
    cell.atoms[0].tau = {ModuleBase::Vector3<double>{0.25, 0.25, 0.25}};
    cell.atoms[0].taud = cell.atoms[0].tau;
    std::vector<double> density(basis.nrxx, 1.0 / cell.omega);
    double *channel = density.data();
    Charge charge;
    charge.nspin = 1;
    charge.rho = &channel;
    charge.rhopw = &basis;
    elecstate::Potential potential(&basis, &basis, &cell, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
    Input_para input;
    input.nelec = 1.0;
    input.sccs_epsilon = 5.0;
    input.sccs_pressure = 0.01;
    potential.pot_register({"sccs"}, input);
    potential.update_from_charge(&charge, &cell);
    double electrostatic = 0.0;
    double cavity = 0.0;
    potential.sum_sol_energy(electrostatic, cavity);
    EXPECT_LT(electrostatic, 0.0);
    EXPECT_GT(cavity, 0.0);
    delete elecstate->pot;
    elecstate->pot = &potential;
    elecstate->charge = &charge;
    elecstate->f_en.deband = 0.1;
    imp_sol = 2;
    elecstate->cal_energies(2, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    EXPECT_DOUBLE_EQ(elecstate->f_en.esol_el, electrostatic);
    EXPECT_DOUBLE_EQ(elecstate->f_en.esol_cav, cavity);
    EXPECT_NEAR(elecstate->f_en.etot, 0.7 + electrostatic + cavity, 1e-12);
    imp_sol = 0;
    elecstate->cal_energies(2, imp_sol, sc_mag_switch, dft_plus_u, assume_isolated);
    EXPECT_DOUBLE_EQ(elecstate->f_en.esol_el, 0.0);
    EXPECT_DOUBLE_EQ(elecstate->f_en.esol_cav, 0.0);
    EXPECT_DOUBLE_EQ(elecstate->f_en.etot, 0.7);
    elecstate->pot = nullptr;
}

int main(int argc, char **argv)
{
    int nproc = 1;
    int nthread = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, nproc, nthread, rank);
    POOL_WORLD = MPI_COMM_SELF;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    POOL_WORLD = MPI_COMM_NULL;
    Parallel_Global::finalize_mpi();
    return result;
}
