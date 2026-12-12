#include "source_base/constants.h"
#include "source_base/parallel_comm.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_pw/module_pwdft/op_pw_exx.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <gtest/gtest.h>
#include <vector>

namespace exx_test
{
void fill_cutoff_orbs(
    const ModulePW::PW_Basis_K &basis,
    const K_Vectors &points,
    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> *orbitals,
    ModuleBase::matrix *weights)
{
    // The first band's product contains G_x = +/-4, which folds to -/+1 on the old five-point grid.
    // Disjoint G_y supports keep the two bands orthogonal.
    const ModuleBase::Vector3<double> support[2][2] = {
        {{-2.0, 0.0, 0.0}, {2.0, 0.0, 0.0}}, {{0.0, 1.0, 0.0}, {1.0, 1.0, 0.0}}};
    orbitals->zero_out();
    for (int ik = 0; ik < 6; ++ik)
    {
        const int spin = ik / 3;
        const int k = ik % 3;
        for (int ib = 0; ib < 2; ++ib)
        {
            SCOPED_TRACE(testing::Message() << "k point " << k << ", spin " << spin << ", band " << ib);
            const double theta = 0.5 + 0.13 * k + 0.09 * ib + 0.04 * spin;
            const double phase = 0.17 + 0.21 * k;
            const std::complex<double> coeffs[2] = {std::cos(theta), std::polar(std::sin(theta), phase)};
            for (int ic = 0; ic < 2; ++ic)
            {
                int index = -1;
                for (int ig = 0; ig < basis.npwk[ik]; ++ig)
                {
                    const ModuleBase::Vector3<double> g = basis.getgdirect(ik, ig);
                    if ((g - support[ib][ic]).norm2() < 1.0e-12)
                    {
                        index = ig;
                        break;
                    }
                }
                ASSERT_GE(index, 0);
                (*orbitals)(ik, ib, index) = coeffs[ic];
            }
            (*weights)(ik, ib) = points.wk[ik] * (0.83 - 0.12 * ib - 0.07 * k - 0.05 * spin);
        }
    }
}
} // namespace exx_test

TEST(EXXPWAce, ReducedCutoffEnergy)
{
    using Complex = std::complex<double>;
    using CPU = base_device::DEVICE_CPU;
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

    K_Vectors points;
    points.set_nkstot(3);
    points.para_k.kinfo(points.nkstot, 1, 0, 0, 1, 2);
    points.set_nkstot(6);
    points.set_nkstot_nospin(3);
    points.set_spin_mult(2);
    points.set_nks(6);
    points.kvec_d = {{0.0, 0.0, 0.0}, {0.0, 0.0, 1.0 / 3.0}, {0.0, 0.0, -1.0 / 3.0}, {0.0, 0.0, 0.0},
        {0.0, 0.0, 1.0 / 3.0}, {0.0, 0.0, -1.0 / 3.0}};
    points.kvec_c = points.kvec_d;
    points.wk = {0.2, 0.3, 0.5, 0.2, 0.3, 0.5};
    points.isk = {0, 0, 0, 1, 1, 1};

    ModulePW::PW_Basis_K basis("cpu", "double");
#ifdef __MPI
    basis.initmpi(1, 0, POOL_WORLD);
#endif
    basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
    basis.initparameters(false, 6.0, 6, points.kvec_d.data());
    basis.setuptransform();
    basis.collect_local_pw();
    points.ngk.assign(basis.npwk, basis.npwk + 6);

    psi::Psi<Complex, CPU> orbitals(6, 2, basis.npwk_max, points.ngk, true);
    ModuleBase::matrix weights(6, 2);
    ASSERT_NO_FATAL_FAILURE(exx_test::fill_cutoff_orbs(basis, points, &orbitals, &weights));

    General_Exx_Info exx_info;
    exx_info.hybrid_alpha = 0.25;
    exx_info.exxace = true;
    exx_info.separate_loop = true;
    exx_info.gamma_extrapolation = false;
    exx_info.ecut_exx = 6.0;
    exx_info.coulomb_param[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc] = {
        {{"alpha", "1.0"}, {"omega", "0.6"}, {"singularity_correction", "limits"}}};
    hamilt::OperatorEXXPW<Complex, CPU> exchange(
        points.isk.data(), &basis, &rho_basis, &points, &cell, exx_info, 2, 1, 0, 0);
    exchange.first_iter = false;
    exchange.set_psi(orbitals);
    exchange.set_wg(&weights);
    exchange.construct_ace();

    // Independent finite convolution of the prescribed coefficients at ecutexx = 6 Ry.
    // The screened Coulomb sum gives this energy in Ry before applying the hybrid fraction.
    constexpr double reference = -0.08835397843673862;
    const double energy = exchange.cal_exx_energy(&orbitals);
    EXPECT_NEAR(energy, reference, 1.0e-11);
}

TEST(EXXPWAce, EmptySpinRebuild)
{
    using Complex = std::complex<double>;
    using CPU = base_device::DEVICE_CPU;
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

    K_Vectors points;
    points.set_nkstot(1);
    points.para_k.kinfo(points.nkstot, 1, 0, 0, 1, 2);
    points.set_nkstot(2);
    points.set_nkstot_nospin(1);
    points.set_spin_mult(2);
    points.set_nks(2);
    points.kvec_d.assign(2, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    points.kvec_c = points.kvec_d;
    points.wk.assign(2, 1.0);
    points.isk = {0, 1};

    ModulePW::PW_Basis_K basis("cpu", "double");
#ifdef __MPI
    basis.initmpi(1, 0, POOL_WORLD);
#endif
    basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
    basis.initparameters(false, 6.0, 2, points.kvec_d.data());
    basis.setuptransform();
    basis.collect_local_pw();
    points.ngk.assign(basis.npwk, basis.npwk + 2);

    // One normalized G=0 orbital in each spin channel at Gamma.
    psi::Psi<Complex, CPU> orbitals(2, 1, basis.npwk_max, points.ngk, true);
    orbitals.zero_out();
    int ig0 = -1;
    for (int ig = 0; ig < basis.npwk[0]; ++ig)
    {
        if (basis.getgdirect(0, ig).norm2() < 1e-12)
        {
            ig0 = ig;
        }
    }
    ASSERT_GE(ig0, 0);
    orbitals(0, 0, ig0) = 1.0;
    orbitals(1, 0, ig0) = 1.0;
    ModuleBase::matrix weights(2, 1);
    weights(0, 0) = 1.0;
    weights(1, 0) = 1.0;

    General_Exx_Info info;
    info.hybrid_alpha = 0.25;
    info.exxace = true;
    info.separate_loop = true;
    info.gamma_extrapolation = false;
    info.ecut_exx = 24.0;
    info.coulomb_param[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc] = {
        {{"alpha", "1.0"}, {"omega", "0.6"}, {"singularity_correction", "limits"}}};
    hamilt::OperatorEXXPW<Complex, CPU> exchange(
        points.isk.data(), &basis, &rho_basis, &points, &cell, info, 2, 1, 0, 0);
    exchange.first_iter = false;
    exchange.set_psi(orbitals);
    exchange.set_wg(&weights);
    ASSERT_NO_THROW(exchange.construct_ace());

    std::vector<Complex> before(basis.npwk_max, Complex(0.0, 0.0));
    exchange.init(0);
    orbitals.fix_kb(0, 0);
    exchange.act(1, basis.npwk_max, 1, orbitals.get_pointer(), before.data(), basis.npwk[0], false);
    ASSERT_LT(before[ig0].real(), 0.0);

    // Rebuilding must clear the old down-spin ACE while preserving up-spin exchange.
    weights(1, 0) = 0.0;
    ASSERT_NO_THROW(exchange.construct_ace());
    const Complex initial(0.13, -0.07);
    std::vector<Complex> result(basis.npwk_max, initial);
    for (int spin = 0; spin < 2; ++spin)
    {
        SCOPED_TRACE(spin);
        std::fill(result.begin(), result.end(), initial);
        exchange.init(spin);
        orbitals.fix_kb(spin, 0);
        exchange.act(1, basis.npwk_max, 1, orbitals.get_pointer(), result.data(), basis.npwk[spin], false);
        for (int ig = 0; ig < basis.npwk_max; ++ig)
        {
            if (spin == 0)
            {
                EXPECT_NEAR(std::abs(result[ig] - initial - before[ig]), 0.0, 1e-12);
            }
            else
            {
                EXPECT_EQ(result[ig], initial);
            }
        }
    }
}
