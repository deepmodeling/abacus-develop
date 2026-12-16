#include "source_base/constants.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_global.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_pw/module_pwdft/op_pw_exx.h"

#include <array>
#include <cmath>
#include <complex>
#include <gtest/gtest.h>

namespace exx_test
{
void fill_orbitals(
    const ModulePW::PW_Basis_K &basis, psi::Psi<std::complex<double>, base_device::DEVICE_CPU> *orbitals,
    ModuleBase::matrix *weights)
{
    orbitals->zero_out();
    for (int ik = 0; ik < 3; ++ik)
    {
        for (int ib = 0; ib < 2; ++ib)
        {
            // Disjoint G_y supports make the two bands orthogonal.
            const ModuleBase::Vector3<double> g0(0.0, ib, 0.0);
            const ModuleBase::Vector3<double> g1(1.0, ib, 0.0);
            int ig0 = -1;
            int ig1 = -1;
            for (int ig = 0; ig < basis.npwk[ik]; ++ig)
            {
                const ModuleBase::Vector3<double> g = basis.getgdirect(ik, ig);
                if ((g - g0).norm2() < 1.0e-12)
                {
                    ig0 = ig;
                }
                if ((g - g1).norm2() < 1.0e-12)
                {
                    ig1 = ig;
                }
            }
            ASSERT_GE(ig0, 0) << "k point " << ik << ", band " << ib;
            ASSERT_GE(ig1, 0) << "k point " << ik << ", band " << ib;
            const double theta = 0.3 + 0.13 * ik + 0.09 * ib;
            const double phase = 0.17 + 0.21 * ik;
            (*orbitals)(ik, ib, ig0) = std::cos(theta);
            (*orbitals)(ik, ib, ig1) = std::polar(std::sin(theta), phase);
            // Weighted occupations include the twofold spin degeneracy.
            (*weights)(ik, ib) = (2.0 / 3.0) * (0.83 - 0.12 * ib - 0.07 * ik);
        }
    }
}
} // namespace exx_test

TEST(EXXPW, KShiftInvariantEnergy)
{
    UnitCell cell;
    cell.lat0 = 6.0;
    cell.latvec = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    cell.omega = 216.0;
    cell.tpiba = ModuleBase::TWO_PI / cell.lat0;
    cell.tpiba2 = cell.tpiba * cell.tpiba;

    ModulePW::PW_Basis rho_basis("cpu", "double");
#ifdef __MPI
    rho_basis.initmpi(1, 0, POOL_WORLD);
#endif
    rho_basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
    rho_basis.initparameters(false, 24.0);
    rho_basis.setuptransform();
    rho_basis.collect_local_pw();

    General_Exx_Info exx_info;
    exx_info.hybrid_alpha = 1.0;
    exx_info.exxace = false;
    exx_info.gamma_extrapolation = false;
    exx_info.ecut_exx = 24.0;
    exx_info.coulomb_param[Conv_Coulomb_Pot_K::Coulomb_Type::Fock] = {
        {{"alpha", "1.0"}, {"singularity_correction", "gygi"}}};

    // Start with a shifted grid so an incorrect process-wide correction cache
    // cannot inherit the correct Gamma-centered value and hide the regression.
    const std::array<double, 3> shifts = {{1.0 / 6.0, 0.0, 1.0 / 12.0}};
    std::array<double, 3> energies = {{0.0, 0.0, 0.0}};
    // Independent finite convolution of the prescribed plane-wave coefficients,
    // including the auxiliary-function singularity correction, in Ry.
    constexpr double reference = -0.9024368862928905;
    constexpr double tolerance = 1.0e-11;
    for (std::size_t is = 0; is < shifts.size(); ++is)
    {
        SCOPED_TRACE(testing::Message() << "k-point shift = " << shifts[is]);
        K_Vectors points;
        points.set_nks(3);
        points.set_nkstot(3);
        points.set_nkstot_nospin(3);
        points.set_spin_mult(1);
        points.kvec_d = {
            {shifts[is], 0.0, 0.0}, {1.0 / 3.0 + shifts[is], 0.0, 0.0}, {-1.0 / 3.0 + shifts[is], 0.0, 0.0}};
        points.kvec_c = points.kvec_d;
        points.wk.assign(3, 2.0 / 3.0);
        points.isk.assign(3, 0);
        points.para_k.kinfo(points.nkstot, 1, 0, 0, 1, 1);

        ModulePW::PW_Basis_K basis("cpu", "double");
#ifdef __MPI
        basis.initmpi(1, 0, POOL_WORLD);
#endif
        basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
        basis.initparameters(false, 6.0, 3, points.kvec_d.data());
        basis.setuptransform();
        basis.collect_local_pw();
        points.ngk.assign(basis.npwk, basis.npwk + 3);

        psi::Psi<std::complex<double>, base_device::DEVICE_CPU> orbitals(3, 2, basis.npwk_max, points.ngk, true);
        ModuleBase::matrix weights(3, 2);
        ASSERT_NO_FATAL_FAILURE(exx_test::fill_orbitals(basis, &orbitals, &weights));
        hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> exchange(
            points.isk.data(), &basis, &rho_basis, &points, &cell, exx_info, 1, 1, 0, 0);
        exchange.set_psi(orbitals);
        exchange.set_wg(&weights);
        energies[is] = exchange.cal_exx_energy(&orbitals);
        EXPECT_NEAR(energies[is], reference, tolerance);
    }
    // Holding the periodic orbitals fixed leaves every k-q transfer unchanged.
    EXPECT_NEAR(energies[0], energies[1], tolerance);
    EXPECT_NEAR(energies[2], energies[1], tolerance);
}

int main(int argc, char **argv)
{
    int process_count = 1;
    int process_rank = 0;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, process_count, threads, process_rank);
#ifdef __MPI
    int bnd_size = 1;
    int bnd_rank = 0;
    int bnd_group = 0;
    int pool_size = 1;
    int pool_rank = 0;
    int pool = 0;
    Parallel_Global::init_pools(
        process_count, process_rank, 1, 1, bnd_size, bnd_rank, bnd_group, pool_size, pool_rank, pool);
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
