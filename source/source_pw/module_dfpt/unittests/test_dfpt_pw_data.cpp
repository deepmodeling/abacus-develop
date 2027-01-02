#include "dfpt_stru_tool.h"
#include "source_base/global_variable.h"
#include "source_base/parallel_global.h"
#include "source_cell/atom_pseudo.h"
#include "source_cell/atom_spec.h"
#include "source_cell/magnetism.h"
#include "source_cell/pseudo.h"
#include "source_cell/qlist.h"
#include "source_cell/unitcell.h"
#include "source_pw/module_dfpt/dfpt_pw_data.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <complex>
#include <iostream>
#include <streambuf>
#include <vector>

// ctor/dtor stubs for the cell/spepot link closures live in the shared
// dfpt_test_mocks.cpp compiled into every DFPT test binary.

/************************************************
 *  unit test of DFPT_PW_Data (Phase 4 wiring; B4
 *  absorbed the retired DFPT_IrrepData adapter)
 ***********************************************/

/**
 * - Tested Functions:
 *   - DFPT_PW_Data::position_leg() / field_leg() / disp_leg()
 *     - borrow response bands and distinguish missing bands from zero local width
 *   - DFPT_PW_Data::get_nq() / get_nirr() / get_irrep_modes()
 *     - delegates to the QList irrep data
 *   - DFPT_PW_Data::set/get_dpsi, drho_r, drho_g, dv_r
 *     - per-q storage round trip and out-of-range safety
 *   - DFPT_PW_Data::set/get_converged, add/get_residuals,
 *     set/get_current_iter
 *     - per-(q, irrep) SCF ledger (B4: sunk from DFPT_IrrepData)
 */

TEST(DFPTGammaTest, CanonicalizesOnlyFractionalGamma)
{
    const ModuleBase::Vector3<double> q_tiny(3e-11, 4e-11, 0);
    const ModuleBase::Vector3<double> q_diag(8e-11, 8e-11, 0);
    const ModuleBase::Vector3<double> q_boundary(0, 0, 1e-10);
    const ModuleBase::Vector3<double> q_finite(0, 0, 1e-8);
    ModuleCell::QList qlist;
    qlist.kvec_d = {q_tiny, q_diag, q_boundary, q_finite};
    qlist.nkstot = 4;
    const int nk = 1;
    const int nbands = 1;
    const int npw_max = 1;
    const int nrxx = 1;
    const int nspin = 1;
    const int nat = 1;
    ModuleDFPT::DFPT_PW_Data response;
    response.init(&qlist, nk, nbands, npw_max, nrxx, nspin, nat, nullptr);
    const int first_q = 0;
    const ModuleBase::Vector3<double> q_raw = qlist.get_q(first_q);
    EXPECT_EQ(q_raw, q_tiny);
    const ModuleBase::Vector3<double> gamma;
    const ModuleBase::Vector3<double> canonical_q[] = {gamma, q_diag, q_boundary, q_finite};
    for (int iq = 0; iq < qlist.nkstot; ++iq)
    {
        const ModuleBase::Vector3<double> q_frac = response.get_qvec(iq);
        EXPECT_EQ(q_frac, canonical_q[iq]);
    }
    const bool compute_q0 = true;
    EXPECT_NO_THROW(ModuleDFPT::validate_q_ordering(qlist, compute_q0));

    qlist.kvec_d[first_q] = q_boundary;
    const int exit_code = 1;
    const ::testing::ExitedWithCode failed(exit_code);
    EXPECT_EXIT(
        {
            std::streambuf *diagnostic = std::cerr.rdbuf();
            std::cout.rdbuf(diagnostic);
            ModuleDFPT::validate_q_ordering(qlist, compute_q0);
        },
        failed, "requires Gamma .* as the FIRST q point");
}

class DFPT_PW_DataTest : public ::testing::Test
{
  protected:
    UnitCell ucell;
    ModuleCell::QList qlist;
    ModuleDFPT::DFPT_PW_Data data;
    std::ifstream ifs;
    std::ofstream ofs;
    std::ofstream ofs_running;
    std::string output;

    // build a reduced 2x2x2 q-mesh (4 irreducible q-points for O_h)
    void init_qlist()
    {
        const dfpt_test::stru_ stru = dfpt_test::cubic_carbon_stru();
        dfpt_test::construct_ucell(ucell, stru);
        ofs_running.open("tmp_dfpt_qlist");
        ModuleSymmetry::Symmetry symm;
        const int cal_symm_repr[2] = {0, 6};
        symm.analy_sys(
            ucell.lat, ucell.atoms, ucell.nat, ucell.ntype, ucell.iat2it, ucell.iat2ia, ucell.itia2iat, ofs_running,
            1e-6, 1, "scf", cal_symm_repr);
        qlist.generate_mesh(ucell, symm, {2, 2, 2}, true);
        data.init(&qlist, 1, 2, 3, 0, 1, 1, nullptr);
    }

    void clear_qlist()
    {
        data.clean();
        ofs_running.close();
        delete[] ucell.atoms;
        ucell.atoms = nullptr;
        remove("tmp_dfpt_qlist");
    }
};

TEST_F(DFPT_PW_DataTest, DelegatesToQList)
{
    init_qlist();

    EXPECT_EQ(data.get_nq(), qlist.get_nq());
    EXPECT_EQ(data.get_nq(), 4);
    for (int q_idx = 0; q_idx < data.get_nq(); ++q_idx)
    {
        EXPECT_EQ(data.get_nirr(q_idx), 1);
        EXPECT_TRUE(data.get_irrep_modes(q_idx, 0).empty());
    }

    // the first irreducible q-point must be Gamma
    EXPECT_DOUBLE_EQ(qlist.get_q(0).x, 0.0);
    EXPECT_DOUBLE_EQ(qlist.get_q(0).y, 0.0);
    EXPECT_DOUBLE_EQ(qlist.get_q(0).z, 0.0);

    clear_qlist();
}

TEST_F(DFPT_PW_DataTest, AccessorsAreBoundSafe)
{
    init_qlist();

    const int nq = data.get_nq();

    // out-of-range access must be safe and return empty containers
    EXPECT_TRUE(data.get_irrep_modes(-1, 0).empty());
    EXPECT_TRUE(data.get_irrep_modes(nq, 0).empty());
    EXPECT_TRUE(data.get_dpsi(-1, 0, 0).empty());
    EXPECT_TRUE(data.get_drho_r(0, 5).empty());
    EXPECT_TRUE(data.get_drho_g(0, 5).empty());
    EXPECT_TRUE(data.get_dv_r(0, 5).empty());

    clear_qlist();
}

TEST_F(DFPT_PW_DataTest, SetterRoundTrip)
{
    init_qlist();

    // dpsi / drho / dv storage went live with C1 (dv) and C3 (drho):
    // reads must return what was written through the per-q slots
    std::vector<std::complex<double>> psi(3, std::complex<double>(1.0, 2.0));
    data.set_dpsi(0, 0, 0, psi);
    std::vector<double> rho(2, 3.0);
    data.set_drho_r(0, 0, rho);
    data.set_drho_g(0, 0, std::vector<std::complex<double>>(2, std::complex<double>(1.0, 0.0)));
    data.set_dv_r(0, 0, rho);

    EXPECT_FALSE(data.get_dpsi(0, 0, 0).empty());
    EXPECT_FALSE(data.get_drho_r(0, 0).empty());
    EXPECT_FALSE(data.get_drho_g(0, 0).empty());
    EXPECT_FALSE(data.get_dv_r(0, 0).empty());

    clear_qlist();
}

TEST_F(DFPT_PW_DataTest, PerIrrepScfLedger)
{
    init_qlist();

    // the ledger must be independent per (q_idx, irrep) — the shape DFPT_PW
    // ::run drives and the stage-A irrep implementation will fill (B4:
    // absorbed from the retired DFPT_IrrepData adapter)
    data.set_converged(0, 0, false);
    data.set_converged(1, 0, true);
    EXPECT_FALSE(data.get_converged(0, 0));
    EXPECT_TRUE(data.get_converged(1, 0));

    data.add_residual(0, 0, 1e-3);
    data.add_residual(0, 0, 2e-4);
    data.add_residual(1, 0, 9e-5);
    EXPECT_EQ(data.get_residuals(0, 0).size(), 2);
    EXPECT_EQ(data.get_residuals(1, 0).size(), 1);
    EXPECT_NEAR(data.get_residuals(0, 0)[1], 2e-4, 1e-12);

    data.set_current_iter(0, 0, 3);
    EXPECT_EQ(data.get_current_iter(0, 0), 3);
    EXPECT_EQ(data.get_current_iter(1, 0), 0); // untouched key defaults to 0
    EXPECT_FALSE(data.get_converged(2, 0));    // untouched key defaults to false
    EXPECT_TRUE(data.get_residuals(2, 0).empty());

    // clean() drops the whole ledger
    data.clean();
    data.init(&qlist, 1, 2, 3, 0, 1, 1, nullptr);
    EXPECT_TRUE(data.get_residuals(0, 0).empty());
    EXPECT_EQ(data.get_current_iter(0, 0), 0);
    EXPECT_FALSE(data.get_converged(1, 0));

    clear_qlist();
}

TEST(DFPTBandShape, DistinguishesMissingBandsFromZeroCoefficientsAndEmptySlices)
{
    const int npw_local = 3;
    const int first_band = 0;
    const int second_band = 1;
    const int empty_slice = 0;
    const std::vector<std::complex<double>> zero_g(npw_local);
    std::vector<std::vector<std::complex<double>>> bands_g{zero_g};
    EXPECT_TRUE(ModuleDFPT::has_pw_band(bands_g, first_band, npw_local));
    EXPECT_FALSE(ModuleDFPT::has_pw_band(bands_g, second_band, empty_slice));
    bands_g.emplace_back();
    EXPECT_TRUE(ModuleDFPT::has_pw_band(bands_g, second_band, empty_slice));
    EXPECT_FALSE(ModuleDFPT::has_pw_band(bands_g, second_band, npw_local));
    bands_g[first_band].pop_back();
    EXPECT_FALSE(ModuleDFPT::has_pw_band(bands_g, first_band, npw_local));
}

TEST_F(DFPT_PW_DataTest, LinSolverKnobsInheritByDefault)
{
    init_qlist();

    // unset linear knobs must track the outer mixing values in any setter
    // order (the historical single-knob behavior); explicit values take
    // precedence and must survive later changes of the outer knobs
    data.set_conv_thr(1e-6);
    data.set_max_iter(25);
    EXPECT_DOUBLE_EQ(data.get_lin_conv_thr(), 1e-6);
    EXPECT_EQ(data.get_lin_max_iter(), 25);

    // late outer changes keep propagating while the lin knobs are unset
    data.set_conv_thr(1e-10);
    data.set_max_iter(40);
    EXPECT_DOUBLE_EQ(data.get_lin_conv_thr(), 1e-10);
    EXPECT_EQ(data.get_lin_max_iter(), 40);

    // explicit lin values decouple from the outer knobs permanently
    data.set_lin_conv_thr(1e-7);
    data.set_lin_max_iter(12);
    EXPECT_DOUBLE_EQ(data.get_lin_conv_thr(), 1e-7);
    EXPECT_EQ(data.get_lin_max_iter(), 12);

    data.set_conv_thr(1e-12);
    data.set_max_iter(80);
    EXPECT_DOUBLE_EQ(data.get_lin_conv_thr(), 1e-7);
    EXPECT_EQ(data.get_lin_max_iter(), 12);

    // resetting an explicit override back to the sentinel resumes
    // inheritance immediately (the getter-side fallback has no memory)
    data.set_lin_conv_thr(-1.0);
    EXPECT_DOUBLE_EQ(data.get_lin_conv_thr(), 1e-12);
    data.set_lin_max_iter(0);
    EXPECT_EQ(data.get_lin_max_iter(), 80);

    // and the resumed inheritance keeps tracking later outer changes
    data.set_conv_thr(1e-9);
    data.set_max_iter(45);
    EXPECT_DOUBLE_EQ(data.get_lin_conv_thr(), 1e-9);
    EXPECT_EQ(data.get_lin_max_iter(), 45);

    // one knob may inherit while the other stays pinned
    data.set_lin_conv_thr(5e-8);
    EXPECT_DOUBLE_EQ(data.get_lin_conv_thr(), 5e-8);
    EXPECT_EQ(data.get_lin_max_iter(), 45);
    data.set_max_iter(60);
    EXPECT_EQ(data.get_lin_max_iter(), 60);
    EXPECT_DOUBLE_EQ(data.get_lin_conv_thr(), 5e-8);

    clear_qlist();
}

TEST_F(DFPT_PW_DataTest, DftuReservationWithNullProvider)
{
    init_qlist();

    // no Plus_U wired -> with_u()/u_active() must both be false and docc
    // reads must return empty, so the no-DFT+U path is untouched (U0)
    EXPECT_FALSE(data.with_u());
    EXPECT_FALSE(data.u_active());
    EXPECT_EQ(data.get_dftu(), nullptr);
    EXPECT_TRUE(data.get_docc(0).empty());

    // docc storage is independent of the provider: roundtrip works even
    // with a null provider, out-of-range reads stay safe (U0)
    std::vector<std::complex<double>> occ(4, std::complex<double>(0.5, 0.0));
    data.set_docc(0, occ);
    data.set_docc(2, occ);
    ASSERT_EQ(data.get_docc(0).size(), 4);
    EXPECT_DOUBLE_EQ(data.get_docc(0)[1].real(), 0.5);
    EXPECT_DOUBLE_EQ(data.get_docc(0)[1].imag(), 0.0);
    EXPECT_TRUE(data.get_docc(1).empty());
    EXPECT_TRUE(data.get_docc(-1).empty());
    EXPECT_TRUE(data.get_docc(7).empty());

    clear_qlist();
}

TEST_F(DFPT_PW_DataTest, DftuReservationProviderUsability)
{
    init_qlist();

    // U0 reservation semantics after the Plus_U_Base migration: with_u()
    // reports the wiring, u_active() follows the occupation-matrix state of
    // the provider. A default-constructed provider (occupation matrices not
    // initialized, e.g. no DFT+U ran in the ground state) stays inactive;
    // once the provider marks its occupation matrices initialized (a real
    // ground-state DFT+U run), the reservation turns active. DFPT_PW::init
    // rejects a wired provider outright; this pins the data-level contract.
    Plus_U_Base dftu;
    data.init(&qlist, 1, 2, 3, 0, 1, 1, &dftu);
    EXPECT_TRUE(data.with_u());
    EXPECT_FALSE(data.u_active());
    ASSERT_NE(data.get_dftu(), nullptr);

    dftu.set_occmat_ready();
    EXPECT_TRUE(data.u_active());

    data.clean();
    // clean() resets the response storage but keeps the provider wiring
    EXPECT_TRUE(data.with_u());

    clear_qlist();
}

TEST(DFPTPolarData, BorrowsResponseColumnsUntilDiscarded)
{
    ModuleDFPT::DFPT_PW_Data response;
    const int x = 0;
    const int y = 1;
    const int z = 2;
    const int atom = 1;
    const std::vector<std::vector<std::vector<std::complex<double>>>> position = {{{{1.0, 2.0}}}};
    const std::vector<std::vector<std::vector<std::complex<double>>>> field = {{{{3.0, 4.0}}}, {{}}};
    const std::vector<std::vector<std::vector<std::complex<double>>>> displacement = {{{{5.0, 6.0}}}};
    response.set_pos_resp(y, position);
    response.set_dpsi_efield(z, field);
    response.set_dpsi_disp(atom, x, displacement);

    const ModuleDFPT::DFPT_PW_Data &polar = response;
    const ModuleDFPT::DFPT_PW_Data::DpsiView field_view = polar.field_leg(z);
    const std::vector<std::complex<double>> *pos_band = polar.position_leg(y).band(0, 0);
    const std::vector<std::complex<double>> *field_band = field_view.band(0, 0);
    const std::vector<std::complex<double>> *disp_band = polar.disp_leg(atom, x).band(0, 0);
    EXPECT_THAT(pos_band, ::testing::Pointee(position[0][0]));
    EXPECT_THAT(field_band, ::testing::Pointee(field[0][0]));
    EXPECT_THAT(disp_band, ::testing::Pointee(displacement[0][0]));
    EXPECT_EQ(pos_band, polar.position_leg(y).band(0, 0));
    EXPECT_EQ(field_band, polar.field_leg(z).band(0, 0));
    EXPECT_EQ(disp_band, polar.disp_leg(atom, x).band(0, 0));

    EXPECT_FALSE(polar.position_leg(z).has_shape(1, 1));
    EXPECT_EQ(polar.field_leg(x).band(0, 0), nullptr);
    EXPECT_EQ(polar.disp_leg(0, x).band(0, 0), nullptr);
    EXPECT_EQ(polar.disp_leg(0, 3).band(0, 0), nullptr); // Must not alias atom 1, direction x.
    EXPECT_TRUE(field_view.has_shape(2, 1));
    EXPECT_FALSE(field_view.has_shape(2, 2));
    EXPECT_THAT(field_view.band(1, 0), ::testing::Pointee(::testing::IsEmpty()));
    EXPECT_EQ(field_view.band(2, 0), nullptr);
    EXPECT_EQ(field_view.band(0, -1), nullptr);

    const std::vector<std::vector<std::vector<std::complex<double>>>> snapshot = response.get_pos_resp(y);
    response.discard_responses();
    EXPECT_EQ(polar.position_leg(y).band(0, 0), nullptr);
    EXPECT_EQ(polar.field_leg(z).band(0, 0), nullptr);
    EXPECT_EQ(polar.disp_leg(atom, x).band(0, 0), nullptr);
    EXPECT_EQ(snapshot, position);
}
