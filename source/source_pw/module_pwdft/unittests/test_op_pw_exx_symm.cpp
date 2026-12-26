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

void init_test_wfc_basis(
    const UnitCell& cell,
    const int ngrid,
    const double ecutwfc,
    K_Vectors* kv,
    ModulePW::PW_Basis_K* basis)
{
#ifdef __MPI
    basis->initmpi(1, 0, POOL_WORLD);
#endif
    basis->initgrids(cell.lat0, cell.latvec, ngrid, ngrid, ngrid);
    basis->initparameters(false, ecutwfc, kv->get_nks(), kv->kvec_d.data());
    basis->setuptransform();
    basis->collect_local_pw();
    int* const npwk_end = basis->npwk + kv->get_nks();
    kv->ngk.assign(basis->npwk, npwk_end);
}

General_Exx_Info make_erfc_exx_info(const bool use_ace, const double ecut_exx, const bool user_set)
{
    General_Exx_Info exx_info;
    exx_info.hybrid_alpha = 0.25;
    exx_info.exxace = use_ace;
    exx_info.gamma_extrapolation = false;
    exx_info.ecut_exx = ecut_exx;
    exx_info.ecutexx_user_set = user_set;
    exx_info.coulomb_param[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc] = {
        {{"alpha", "1.0"}, {"omega", "0.11"}, {"singularity_correction", "gygi"}}};
    return exx_info;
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
    init_test_wfc_basis(cell, 12, 6.0, &full_kv, &full_basis);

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
    init_test_wfc_basis(cell, 12, 6.0, &red_kv_kstars, &red_basis);
    red_kv_tr.ngk = red_kv_kstars.ngk;

    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> red_psi(
        1, 1, red_basis.npwk_max, red_kv_kstars.ngk, true);
    populate_tr_pair_orbitals(red_basis, {0}, {false}, &red_psi);
    ModuleBase::matrix red_wg(1, 1);
    red_wg(0, 0) = 2.0;

    for (int use_ace = 0; use_ace < 2; ++use_ace)
    {
        const General_Exx_Info exx_info = make_erfc_exx_info(use_ace == 1, 24.0, false);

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

TEST(EXXPWSymm, NonsymmorphicUmklappEnergyAndStressMatchFullMesh)
{
    UnitCell cell;
    build_test_cell(&cell);
    // 4-fold screw group C4 along z with nonsymmorphic fractional translation t = (0, 0, 0.5) on odd powers.
    const ModuleBase::Matrix3 id(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Matrix3 c4(0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Matrix3 c2(-1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Matrix3 c4_inv(0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0);
    cell.symm.nrotk = 4;
    cell.symm.gmatrix[0] = id;
    cell.symm.gmatrix[1] = c4;
    cell.symm.gmatrix[2] = c2;
    cell.symm.gmatrix[3] = c4_inv;
    cell.symm.kgmatrix[0] = id;
    cell.symm.kgmatrix[1] = c4;
    cell.symm.kgmatrix[2] = c2;
    cell.symm.kgmatrix[3] = c4_inv;
    cell.symm.gtrans[0] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    cell.symm.gtrans[1] = ModuleBase::Vector3<double>(0.0, 0.0, 0.5);
    cell.symm.gtrans[2] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    cell.symm.gtrans[3] = ModuleBase::Vector3<double>(0.0, 0.0, 0.5);
    cell.lat.latvec = cell.latvec;
    cell.lat.G = cell.G;

    ModulePW::PW_Basis rho_basis("cpu", "double");
#ifdef __MPI
    rho_basis.initmpi(1, 0, POOL_WORLD);
#endif
    rho_basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
    rho_basis.initparameters(false, 24.0);
    rho_basis.setuptransform();
    rho_basis.collect_local_pw();

    // Star of k_ibz = (0.5, 0.25, 0.0) under C4 includes nonzero umklapp vectors for c2 and c4_inv.
    const ModuleBase::Vector3<double> k_ibz(0.5, 0.25, 0.0);
    const std::vector<ModuleBase::Vector3<double>> k_full = {
        {0.5, 0.25, 0.0}, {-0.25, 0.5, 0.0}, {0.5, -0.25, 0.0}, {0.25, 0.5, 0.0}};

    K_Vectors full_kv;
    full_kv.set_nks(4);
    full_kv.set_nkstot(4);
    full_kv.set_nkstot_nospin(4);
    full_kv.set_spin_mult(1);
    full_kv.is_mp = false;
    full_kv.kvec_d = k_full;
    full_kv.kvec_c = k_full;
    full_kv.wk = {0.5, 0.5, 0.5, 0.5};
    full_kv.isk = {0, 0, 0, 0};
    full_kv.para_k.kinfo(full_kv.nkstot, 1, 0, 0, 1, 1);

    ModulePW::PW_Basis_K full_basis("cpu", "double");
    init_test_wfc_basis(cell, 12, 6.0, &full_kv, &full_basis);

    // Seed an IBZ orbital with nonzero z-component so the fractional translation t_z = 0.5 actively flips phases.
    const std::vector<ModuleBase::Vector3<double>> seed_g = {
        {0.0, 0.0, 0.0}, {-1.0, 0.0, 1.0}, {0.0, -1.0, 1.0}, {-1.0, 0.0, 0.0}};
    const std::vector<std::complex<double>> seed_c = {
        {0.65, 0.12}, {0.35, -0.22}, {-0.18, 0.28}, {0.24, 0.15}};

    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> full_psi(
        4, 1, full_basis.npwk_max, full_kv.ngk, true);
    full_psi.zero_out();
    for (int ik = 0; ik < 4; ++ik)
    {
        const ModuleBase::Matrix3& r = cell.symm.gmatrix[ik];
        const ModuleBase::Vector3<double>& t = cell.symm.gtrans[ik];
        const ModuleBase::Vector3<double> rk(
            k_ibz.x * r.e11 + k_ibz.y * r.e12 + k_ibz.z * r.e13,
            k_ibz.x * r.e21 + k_ibz.y * r.e22 + k_ibz.z * r.e23,
            k_ibz.x * r.e31 + k_ibz.y * r.e32 + k_ibz.z * r.e33);
        const ModuleBase::Vector3<double> g0 = rk - k_full[ik];
        for (std::size_t m = 0; m < seed_g.size(); ++m)
        {
            const ModuleBase::Vector3<double>& g = seed_g[m];
            const ModuleBase::Vector3<double> rot_g(
                g.x * r.e11 + g.y * r.e12 + g.z * r.e13 + g0.x,
                g.x * r.e21 + g.y * r.e22 + g.z * r.e23 + g0.y,
                g.x * r.e31 + g.y * r.e32 + g.z * r.e33 + g0.z);
            const double phase_arg = ModuleBase::TWO_PI
                                     * ((k_ibz.x + g.x) * t.x + (k_ibz.y + g.y) * t.y + (k_ibz.z + g.z) * t.z);
            const std::complex<double> phase(std::cos(phase_arg), std::sin(phase_arg));
            for (int ig = 0; ig < full_basis.npwk[ik]; ++ig)
            {
                if ((full_basis.getgdirect(ik, ig) - rot_g).norm2() < 1.0e-12)
                {
                    full_psi(ik, 0, ig) = phase * seed_c[m];
                }
            }
        }
    }
    ModuleBase::matrix full_wg(4, 1);
    for (int ik = 0; ik < 4; ++ik)
    {
        full_wg(ik, 0) = 0.5;
    }

    K_Vectors red_kv;
    red_kv.set_nks(1);
    red_kv.set_nkstot(1);
    red_kv.set_nkstot_nospin(4);
    red_kv.set_spin_mult(1);
    red_kv.is_mp = false;
    red_kv.kvec_d = {k_ibz};
    red_kv.kvec_c = {k_ibz};
    red_kv.wk = {2.0};
    red_kv.isk = {0};
    red_kv.kstars = {{{0, k_full[0]}, {1, k_full[1]}, {2, k_full[2]}, {3, k_full[3]}}};
    red_kv.para_k.kinfo(red_kv.nkstot, 1, 0, 0, 1, 1);

    ModulePW::PW_Basis_K red_basis("cpu", "double");
    init_test_wfc_basis(cell, 12, 6.0, &red_kv, &red_basis);

    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> red_psi(
        1, 1, red_basis.npwk_max, red_kv.ngk, true);
    red_psi.zero_out();
    for (int ig = 0; ig < red_basis.npwk[0]; ++ig)
    {
        red_psi(0, 0, ig) = full_psi(0, 0, ig);
    }
    ModuleBase::matrix red_wg(1, 1);
    red_wg(0, 0) = 2.0;

    for (int use_ace = 0; use_ace < 2; ++use_ace)
    {
        const General_Exx_Info exx_info = make_erfc_exx_info(use_ace == 1, 24.0, false);

        hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> op_full(
            full_kv.isk.data(), &full_basis, &rho_basis, &full_kv, &cell, exx_info, 1, 0);
        double e_full = 0.0;
        op_full.update_source(full_psi, full_wg, &e_full);
        const ModuleBase::matrix s_full = op_full.cal_exx_stress(full_psi, full_wg);

        hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> op_red(
            red_kv.isk.data(), &red_basis, &rho_basis, &red_kv, &cell, exx_info, 1, 0);
        double e_red = 0.0;
        op_red.update_source(red_psi, red_wg, &e_red);
        const ModuleBase::matrix s_red = op_red.cal_exx_stress(red_psi, red_wg);

        EXPECT_NEAR(e_red, e_full, 1.0e-11);
        for (int a = 0; a < 3; ++a)
        {
            for (int b = 0; b < 3; ++b)
            {
                EXPECT_NEAR(s_red(a, b), s_full(a, b), 1.0e-11);
            }
        }
    }
}

TEST(EXXPWSymm, ReducedEcutexxAvoidsAliasingAndTrOnlySkipsSpaceGroupStress)
{
    UnitCell cell;
    build_test_cell(&cell);
    // Use lat0 = 2*pi so tpiba = 1 and |k+G|^2 <= ecutwfc = 25.5 gives G in [-5, +4] at k = (0.25, 0.25, 0.25).
    cell.lat0 = ModuleBase::TWO_PI;
    cell.omega = cell.lat0 * cell.lat0 * cell.lat0;
    cell.tpiba = 1.0;
    cell.tpiba2 = 1.0;
    // Populate a C4 space group in cell.symm to verify TR-only mode (empty kstars) does NOT apply it to stress.
    cell.symm.nrotk = 4;
    cell.symm.gmatrix[0] = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    cell.symm.gmatrix[1] = ModuleBase::Matrix3(0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0);
    cell.symm.gmatrix[2] = ModuleBase::Matrix3(-1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0);
    cell.symm.gmatrix[3] = ModuleBase::Matrix3(0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0);
    cell.lat.latvec = cell.latvec;
    cell.lat.G = cell.G;

    ModulePW::PW_Basis rho_basis("cpu", "double");
#ifdef __MPI
    rho_basis.initmpi(1, 0, POOL_WORLD);
#endif
    rho_basis.initgrids(cell.lat0, cell.latvec, 24, 24, 24);
    rho_basis.initparameters(false, 102.0);
    rho_basis.setuptransform();
    rho_basis.collect_local_pw();

    K_Vectors full_kv;
    full_kv.set_nks(2);
    full_kv.set_nkstot(2);
    full_kv.set_nkstot_nospin(2);
    full_kv.set_spin_mult(1);
    full_kv.is_mp = true;
    full_kv.nmp[0] = 2;
    full_kv.nmp[1] = 2;
    full_kv.nmp[2] = 2;
    full_kv.kvec_d = {{0.25, 0.25, 0.25}, {-0.25, -0.25, -0.25}};
    full_kv.kvec_c = full_kv.kvec_d;
    full_kv.wk = {1.0, 1.0};
    full_kv.isk = {0, 0};
    full_kv.para_k.kinfo(full_kv.nkstot, 1, 0, 0, 1, 1);

    ModulePW::PW_Basis_K full_basis("cpu", "double");
    init_test_wfc_basis(cell, 24, 25.5, &full_kv, &full_basis);

    // Populate the boundary mode G = (-5, 0, 0) that aliases modulo 15 if rotated source bounds are omitted.
    const ModuleBase::Vector3<double> g_edge(-5.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> g_zero(0.0, 0.0, 0.0);
    const std::complex<double> c_zero(0.75, 0.1);
    const std::complex<double> c_edge(0.55, -0.2);

    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> full_psi(
        2, 1, full_basis.npwk_max, full_kv.ngk, true);
    full_psi.zero_out();
    for (int ik = 0; ik < 2; ++ik)
    {
        const bool is_conj = (ik == 1);
        const double sgn = is_conj ? -1.0 : 1.0;
        for (int ig = 0; ig < full_basis.npwk[ik]; ++ig)
        {
            const ModuleBase::Vector3<double> g = full_basis.getgdirect(ik, ig);
            if ((g - g_zero * sgn).norm2() < 1.0e-12)
            {
                full_psi(ik, 0, ig) = is_conj ? std::conj(c_zero) : c_zero;
            }
            if ((g - g_edge * sgn).norm2() < 1.0e-12)
            {
                full_psi(ik, 0, ig) = is_conj ? std::conj(c_edge) : c_edge;
            }
        }
    }
    ModuleBase::matrix full_wg(2, 1);
    full_wg(0, 0) = 1.0;
    full_wg(1, 0) = 1.0;

    K_Vectors red_kv;
    red_kv.set_nks(1);
    red_kv.set_nkstot(1);
    red_kv.set_nkstot_nospin(2);
    red_kv.set_spin_mult(1);
    red_kv.is_mp = true;
    red_kv.nmp[0] = 2;
    red_kv.nmp[1] = 2;
    red_kv.nmp[2] = 2;
    red_kv.kvec_d = {{0.25, 0.25, 0.25}};
    red_kv.kvec_c = red_kv.kvec_d;
    red_kv.wk = {2.0};
    red_kv.isk = {0};
    red_kv.para_k.kinfo(red_kv.nkstot, 1, 0, 0, 1, 1);

    ModulePW::PW_Basis_K red_basis("cpu", "double");
    init_test_wfc_basis(cell, 24, 25.5, &red_kv, &red_basis);

    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> red_psi(
        1, 1, red_basis.npwk_max, red_kv.ngk, true);
    red_psi.zero_out();
    for (int ig = 0; ig < red_basis.npwk[0]; ++ig)
    {
        red_psi(0, 0, ig) = full_psi(0, 0, ig);
    }
    ModuleBase::matrix red_wg(1, 1);
    red_wg(0, 0) = 2.0;

    const General_Exx_Info exx_info = make_erfc_exx_info(true, 25.5, true);

    hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> op_full(
        full_kv.isk.data(), &full_basis, &rho_basis, &full_kv, &cell, exx_info, 1, 0);
    double e_full = 0.0;
    op_full.update_source(full_psi, full_wg, &e_full);
    const ModuleBase::matrix s_full = op_full.cal_exx_stress(full_psi, full_wg);

    hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> op_tr(
        red_kv.isk.data(), &red_basis, &rho_basis, &red_kv, &cell, exx_info, 1, 0);
    double e_tr = 0.0;
    op_tr.update_source(red_psi, red_wg, &e_tr);
    const ModuleBase::matrix s_tr = op_tr.cal_exx_stress(red_psi, red_wg);

    EXPECT_NEAR(e_tr, e_full, 1.0e-11);
    const double stress_aniso = std::abs(s_full(0, 0) - s_full(1, 1));
    EXPECT_GT(stress_aniso, 1.0e-6);
    for (int a = 0; a < 3; ++a)
    {
        for (int b = 0; b < 3; ++b)
        {
            EXPECT_NEAR(s_tr(a, b), s_full(a, b), 1.0e-11);
        }
    }
}
