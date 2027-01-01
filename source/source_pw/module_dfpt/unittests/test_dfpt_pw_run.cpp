#include "dfpt_stru_tool.h"
#include "source_base/global_variable.h"
#include "source_base/parallel_global.h"
#include "source_cell/atom_pseudo.h"
#include "source_cell/atom_spec.h"
#include "source_cell/magnetism.h"
#include "source_cell/pseudo.h"
#include "source_cell/qlist.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/chg_mix.h"
#include "source_pw/module_dfpt/dfpt_pw.h"
#include "source_pw/module_dfpt/dfpt_pw_data.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <iostream>
#include <streambuf>

// ctor/dtor stubs for the cell/spepot/charge link closures live in the
// shared dfpt_test_mocks.cpp compiled into every DFPT test binary.

// With no PW bases the driver still tracks each displacement, assembles
// zero force constants and diagonalizes the matrix at each irreducible q.
class DFPT_PWRunTest : public ::testing::Test
{
  protected:
    UnitCell ucell;
    ModuleDFPT::DFPT_PW dfpt;
    std::ofstream ofs_running;
    std::string output;

    void SetUp() override
    {
        const dfpt_test::stru_ stru = dfpt_test::cubic_carbon_stru();
        dfpt_test::construct_ucell(ucell, stru);
        ofs_running.open("tmp_dfpt_run");
        ModuleSymmetry::Symmetry symm;
        const int cal_symm_repr[2] = {0, 6};
        symm.analy_sys(
            ucell.lat, ucell.atoms, ucell.nat, ucell.ntype, ucell.iat2it, ucell.iat2ia, ucell.itia2iat, ofs_running,
            1e-6, 1, "scf", cal_symm_repr);
        ucell.symm = symm;
    }

    void init_unwired(int mesh_dim)
    {
        dfpt.set_qmesh(mesh_dim, mesh_dim, mesh_dim);
        const psi::Psi<std::complex<double>> gs_psi;
        const std::vector<double> veff_r;
        const ModuleBase::matrix wg;
        const ModuleBase::matrix eig_ry;
        const double nelec = 1.0;
        const double cutoff_ry = 15.0;
        const int rank = 0;
        dfpt.init(
            ucell, gs_psi, nullptr, nullptr, nullptr, veff_r, wg, eig_ry, nullptr, nelec, cutoff_ry, nullptr, rank);
    }

    // The cubic 2x2x2 mesh has four irreducible q points. A failed run invalidates them all.
    void expect_q_modes(int nmodes) const
    {
        const bool complete = nmodes > 0;
        const std::vector<double> zero_freq(nmodes);
        const ModuleDFPT::DFPT_PW_Data &response = dfpt.get_data();
        const int nq = dfpt.get_nq();
        const int irrep = 0;
        EXPECT_EQ(nq, 4);
        for (int q_idx = 0; q_idx < nq; ++q_idx)
        {
            EXPECT_EQ(response.get_converged(q_idx, irrep), complete);
            EXPECT_EQ(response.has_dynmat_raw(q_idx), complete);
            EXPECT_EQ(response.get_dynmat(q_idx).nr, nmodes);
            EXPECT_EQ(dfpt.get_phonon_freq(q_idx), zero_freq);
        }
    }

    void TearDown() override
    {
        ofs_running.close();
        delete[] ucell.atoms;
        ucell.atoms = nullptr;
        remove("tmp_dfpt_run");
    }
};

TEST_F(DFPT_PWRunTest, FailedRunRetry)
{
    const int mesh_dim = 2;
    init_unwired(mesh_dim);
    const ModuleDFPT::DFPT_PW::ResponseResult first_run = dfpt.run_report();
    ASSERT_TRUE(first_run.ok) << first_run.message;
    const int nmodes = 3 * ucell.nat;
    expect_q_modes(nmodes);

    // A failure at the first q must also invalidate later q points that were never revisited.
    const int saved_nat = ucell.nat;
    ucell.nat = 0;
    const ModuleDFPT::DFPT_PW::ResponseResult failed_run = dfpt.run_report();
    ucell.nat = saved_nat;
    ASSERT_FALSE(failed_run.ok);
    EXPECT_THAT(failed_run.message, ::testing::HasSubstr("stage=phonon_spectrum q_index=0"));
    const int no_modes = 0;
    expect_q_modes(no_modes);

    const ModuleDFPT::DFPT_PW::ResponseResult retry_status = dfpt.run_report();
    ASSERT_TRUE(retry_status.ok) << retry_status.message;
    expect_q_modes(nmodes);
}

TEST_F(DFPT_PWRunTest, RunsPerIrrepLoopForAllQ)
{
    const int mesh_dim = 2;
    const int max_iter = 10;
    dfpt.set_max_iter(max_iter);
    init_unwired(mesh_dim);
    dfpt.run();
    const int nmodes = 3 * ucell.nat;
    expect_q_modes(nmodes);
}

TEST_F(DFPT_PWRunTest, DielectricAndBornAreExposed)
{
    const int gamma_mesh = 1;
    init_unwired(gamma_mesh);
    dfpt.run();

    // design-phase stubs return default-constructed matrices
    ModuleBase::matrix eps = dfpt.get_dielectric_tensor();
    ModuleBase::matrix born = dfpt.get_born_charges(0);
    EXPECT_EQ(eps.nr, 0);
    EXPECT_EQ(eps.nc, 0);
    EXPECT_EQ(born.nr, 0);
    EXPECT_EQ(born.nc, 0);
}

TEST_F(DFPT_PWRunTest, DftuReservationWithProviderRejectsInit)
{
    // the preceding irrep-loop tests run OpenMP regions, so the default
    // "fast" fork-based death test can deadlock in the multithreaded child
    // (CI: OMP_NUM_THREADS=2); use the fork+exec style instead
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    // DFT+U reservation (U0): the ground state wires a provider when
    // dft_plus_u is enabled upstream, and PW-basis DFT+U actually runs in
    // the ground state now. Since every DFPT U hook (cal_docc, build_dv_u,
    // dftu_onsite, born/docc contractions) is a no-op reservation, running
    // anyway would converge cleanly while silently dropping the whole
    // first-order U response; init() must therefore reject the run
    // explicitly (same fail-loud pattern as the metallic-sampling guard).
    // The accessor semantics (with_u true, u_active following the
    // occupation-matrix state) are pinned separately in
    // DFPT_PW_DataTest.DftuReservationProviderUsability.
    Plus_U_Base dftu;
    dfpt.set_qmesh(1, 1, 1);
    psi::Psi<std::complex<double>> psi;
    // death tests match the child's stderr, while WARNING_QUIT writes the
    // NOTICE block to std::cout; bridge the two inside the statement
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            dfpt.init(
                ucell, psi, nullptr, nullptr, nullptr, std::vector<double>(), ModuleBase::matrix(),
                ModuleBase::matrix(), nullptr, 1.0, 15.0, &dftu, 0);
        },
        ::testing::ExitedWithCode(1), "DFT\\+U with DFPT is not supported");
}

TEST(DFPT_PWForwarding, LinKnobsReachDataLayer)
{
    // Public-forwarding check of the dedicated Sternheimer knobs: the
    // setters only touch Impl::data_ and DFPT_PW constructs its Impl in
    // the default constructor, so the whole path is inspectable before
    // init() with no basis or pseudopotential setup (the data-layer
    // inheritance semantics themselves are pinned by
    // DFPT_PW_DataTest.LinSolverKnobsInheritByDefault).
    ModuleDFPT::DFPT_PW dfpt;
    // unset knobs inherit the outer values through the public path
    dfpt.set_conv_thr(1e-8);
    dfpt.set_max_iter(100);
    EXPECT_DOUBLE_EQ(dfpt.get_data().get_lin_conv_thr(), 1e-8);
    EXPECT_EQ(dfpt.get_data().get_lin_max_iter(), 100);

    // explicit pins survive later outer changes (getter-side fallback
    // without memory: sentinel reset is covered at the data layer)
    dfpt.set_lin_conv_thr(1e-6);
    dfpt.set_lin_max_iter(30);
    EXPECT_DOUBLE_EQ(dfpt.get_data().get_lin_conv_thr(), 1e-6);
    EXPECT_EQ(dfpt.get_data().get_lin_max_iter(), 30);
    dfpt.set_conv_thr(1e-10);
    dfpt.set_max_iter(45);
    EXPECT_DOUBLE_EQ(dfpt.get_data().get_conv_thr(), 1e-10);
    EXPECT_EQ(dfpt.get_data().get_max_iter(), 45);
    EXPECT_DOUBLE_EQ(dfpt.get_data().get_lin_conv_thr(), 1e-6);
    EXPECT_EQ(dfpt.get_data().get_lin_max_iter(), 30);
}
