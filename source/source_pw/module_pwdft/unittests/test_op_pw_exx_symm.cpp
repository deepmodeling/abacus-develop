#include "source_base/constants.h"
#include "source_base/parallel_comm.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_pw/module_pwdft/op_pw_exx.h"

#include <cmath>
#include <complex>
#include <vector>
#include <gtest/gtest.h>

namespace
{
// Build a simple cubic 1D 2-point pair (+k, -k) with exact time-reversal / inversion Bloch wavefunctions
// psi_{-k}(r) = conj(psi_k(r)) (so u_{-k}(G) = conj(u_k(-G))).
void populate_tr_pair_orbitals(
    const ModulePW::PW_Basis_K& basis,
    const std::vector<int>& k_indices,
    const std::vector<bool>& conjugated,
    psi::Psi<std::complex<double>, base_device::DEVICE_CPU>* psi_out)
{
    psi_out->zero_out();
    const ModuleBase::Vector3<double> g0(0.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> g1(1.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> g2(0.0, 1.0, 0.0);
    const std::complex<double> c0(0.8, 0.1);
    const std::complex<double> c1(0.4, -0.3);
    const std::complex<double> c2(-0.2, 0.25);

    for (std::size_t idx = 0; idx < k_indices.size(); ++idx)
    {
        const int ik = k_indices[idx];
        const bool is_conj = conjugated[idx];
        const double sgn = is_conj ? -1.0 : 1.0;
        for (int ig = 0; ig < basis.npwk[ik]; ++ig)
        {
            const ModuleBase::Vector3<double> g = basis.getgdirect(ik, ig);
            if ((g - g0 * sgn).norm2() < 1.0e-12)
            {
                (*psi_out)(ik, 0, ig) = is_conj ? std::conj(c0) : c0;
            }
            if ((g - g1 * sgn).norm2() < 1.0e-12)
            {
                (*psi_out)(ik, 0, ig) = is_conj ? std::conj(c1) : c1;
            }
            if ((g - g2 * sgn).norm2() < 1.0e-12)
            {
                (*psi_out)(ik, 0, ig) = is_conj ? std::conj(c2) : c2;
            }
        }
    }
}

void build_test_cell(UnitCell* cell)
{
    cell->lat0 = 6.0;
    cell->latvec = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    cell->G = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    cell->omega = 216.0;
    cell->tpiba = ModuleBase::TWO_PI / cell->lat0;
    cell->tpiba2 = cell->tpiba * cell->tpiba;
    cell->symm.nrotk = 1;
    cell->symm.gmatrix[0] = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    cell->symm.kgmatrix[0] = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    cell->symm.gtrans[0] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
}
} // namespace

TEST(EXXPWSymm, ReducedKStarsAndTimeReversalMatchFullMesh)
{
    UnitCell cell;
    build_test_cell(&cell);

    ModulePW::PW_Basis rho_basis("cpu", "double");
#ifdef __MPI
    rho_basis.initmpi(1, 0, POOL_WORLD);
#endif
    rho_basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
    rho_basis.initparameters(false, 24.0);
    rho_basis.setuptransform();
    rho_basis.collect_local_pw();

    // Full 2-point mesh: k0 = (0.25, 0, 0), k1 = (-0.25, 0, 0).
    K_Vectors full_kv;
    full_kv.set_nks(2);
    full_kv.set_nkstot(2);
    full_kv.set_nkstot_nospin(2);
    full_kv.set_spin_mult(1);
    full_kv.is_mp = true;
    full_kv.nmp[0] = 4;
    full_kv.nmp[1] = 1;
    full_kv.nmp[2] = 1;
    full_kv.kvec_d = {{0.25, 0.0, 0.0}, {-0.25, 0.0, 0.0}};
    full_kv.kvec_c = full_kv.kvec_d;
    full_kv.wk = {1.0, 1.0};
    full_kv.isk = {0, 0};
    full_kv.para_k.kinfo(full_kv.nkstot, 1, 0, 0, 1, 1);

    ModulePW::PW_Basis_K full_basis("cpu", "double");
#ifdef __MPI
    full_basis.initmpi(1, 0, POOL_WORLD);
#endif
    full_basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
    full_basis.initparameters(false, 6.0, 2, full_kv.kvec_d.data());
    full_basis.setuptransform();
    full_basis.collect_local_pw();
    full_kv.ngk.assign(full_basis.npwk, full_basis.npwk + 2);

    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> full_psi(
        2, 1, full_basis.npwk_max, full_kv.ngk, true);
    populate_tr_pair_orbitals(full_basis, {0, 1}, {false, true}, &full_psi);
    ModuleBase::matrix full_wg(2, 1);
    full_wg(0, 0) = 1.0;
    full_wg(1, 0) = 1.0;

    // Reduced 1-point IBZ mesh using kstars (symmetry=1) AND time-reversal-only (symmetry=0).
    K_Vectors red_kv_kstars;
    red_kv_kstars.set_nks(1);
    red_kv_kstars.set_nkstot(1);
    red_kv_kstars.set_nkstot_nospin(2);
    red_kv_kstars.set_spin_mult(1);
    red_kv_kstars.is_mp = true;
    red_kv_kstars.nmp[0] = 4;
    red_kv_kstars.nmp[1] = 1;
    red_kv_kstars.nmp[2] = 1;
    red_kv_kstars.kvec_d = {{0.25, 0.0, 0.0}};
    red_kv_kstars.kvec_c = red_kv_kstars.kvec_d;
    red_kv_kstars.wk = {2.0};
    red_kv_kstars.isk = {0};
    red_kv_kstars.kstars = {{{0, {0.25, 0.0, 0.0}}, {1, {-0.25, 0.0, 0.0}}}};
    red_kv_kstars.para_k.kinfo(red_kv_kstars.nkstot, 1, 0, 0, 1, 1);

    K_Vectors red_kv_tr;
    red_kv_tr = red_kv_kstars;
    red_kv_tr.kstars.clear();

    ModulePW::PW_Basis_K red_basis("cpu", "double");
#ifdef __MPI
    red_basis.initmpi(1, 0, POOL_WORLD);
#endif
    red_basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
    red_basis.initparameters(false, 6.0, 1, red_kv_kstars.kvec_d.data());
    red_basis.setuptransform();
    red_basis.collect_local_pw();
    red_kv_kstars.ngk.assign(red_basis.npwk, red_basis.npwk + 1);
    red_kv_tr.ngk = red_kv_kstars.ngk;

    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> red_psi(
        1, 1, red_basis.npwk_max, red_kv_kstars.ngk, true);
    populate_tr_pair_orbitals(red_basis, {0}, {false}, &red_psi);
    ModuleBase::matrix red_wg(1, 1);
    red_wg(0, 0) = 2.0;

    for (int use_ace = 0; use_ace < 2; ++use_ace)
    {
        General_Exx_Info exx_info;
        exx_info.hybrid_alpha = 0.25;
        exx_info.exxace = (use_ace == 1);
        exx_info.gamma_extrapolation = false;
        exx_info.ecut_exx = 24.0;
        exx_info.coulomb_param[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc] = {
            {{"alpha", "1.0"}, {"omega", "0.11"}, {"singularity_correction", "gygi"}}};

        hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> op_full(
            full_kv.isk.data(), &full_basis, &rho_basis, &full_kv, &cell, exx_info, 1, 0);
        double e_full = 0.0;
        op_full.update_source(full_psi, full_wg, &e_full);

        hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> op_kstars(
            red_kv_kstars.isk.data(), &red_basis, &rho_basis, &red_kv_kstars, &cell, exx_info, 1, 0);
        double e_kstars = 0.0;
        op_kstars.update_source(red_psi, red_wg, &e_kstars);

        hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> op_tr(
            red_kv_tr.isk.data(), &red_basis, &rho_basis, &red_kv_tr, &cell, exx_info, 1, 0);
        double e_tr = 0.0;
        op_tr.update_source(red_psi, red_wg, &e_tr);

        EXPECT_NEAR(e_kstars, e_full, 1.0e-11);
        EXPECT_NEAR(e_tr, e_full, 1.0e-11);
    }
}
