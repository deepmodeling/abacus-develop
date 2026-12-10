#include "source_base/constants.h"
#include "source_base/parallel_comm.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_pw/module_pwdft/op_pw_exx.h"

#include <algorithm>
#include <complex>
#include <gtest/gtest.h>
#include <vector>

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
