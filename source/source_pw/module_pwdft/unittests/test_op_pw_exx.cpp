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
int find_g_index(const ModulePW::PW_Basis_K &basis, const int ik, const ModuleBase::Vector3<double> &g)
{
    for (int ig = 0; ig < basis.npwk[ik]; ++ig)
    {
        if ((basis.getgdirect(ik, ig) - g).norm2() < 1.0e-12)
        {
            return ig;
        }
    }
    return -1;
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
            points.isk.data(), &basis, &rho_basis, &points, &cell, exx_info, 1, 0);
        exchange.update_source(orbitals, weights, nullptr);
        energies[is] = exchange.cal_exx_energy(orbitals, weights);
        EXPECT_NEAR(energies[is], reference, tolerance);
    }
    // Holding the periodic orbitals fixed leaves every k-q transfer unchanged.
    EXPECT_NEAR(energies[0], energies[1], tolerance);
    EXPECT_NEAR(energies[2], energies[1], tolerance);
}

TEST(EXXPW, TimeReversalReductionMatchesFullMesh)
{
    UnitCell cell;
    cell.lat0 = 6.0;
    cell.latvec = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    cell.G = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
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

    // 2x4x1 mesh: 4 TRIM points + 2 TR pairs (one with tr_shift=(0,0,0), one with (1,0,0)).
    const std::vector<ModuleBase::Vector3<double>> full_kpts = {
        {0.0, 0.0, 0.0},
        {0.0, 0.5, 0.0},
        {0.5, 0.0, 0.0},
        {0.5, 0.5, 0.0},
        {0.0, 0.25, 0.0},
        {0.0, -0.25, 0.0},
        {0.5, 0.25, 0.0},
        {0.5, -0.25, 0.0}};
    const std::vector<ModuleBase::Vector3<double>> ibz_kpts = {
        {0.0, 0.0, 0.0},
        {0.0, 0.5, 0.0},
        {0.5, 0.0, 0.0},
        {0.5, 0.5, 0.0},
        {0.0, 0.25, 0.0},
        {0.5, 0.25, 0.0}};
    const std::vector<double> ibz_mult = {1.0, 1.0, 1.0, 1.0, 2.0, 2.0};
    // Maps each IBZ k-point to its index in full_kpts (first) and partner if any (second, else -1).
    const int full_index[6] = {0, 1, 2, 3, 4, 6};
    const int partner_index[6] = {-1, -1, -1, -1, 5, 7};
    const ModuleBase::Vector3<double> partner_shift[6] = {
        {0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0},
        {1.0, 0.0, 0.0}};

    const int nfull = static_cast<int>(full_kpts.size());
    const int nibz = static_cast<int>(ibz_kpts.size());
    const int nbands = 2;
    const double ecutwfc = 6.0;

    for (const int nspin : {1, 2})
    {
        const int spin_mult = nspin == 2 ? 2 : 1;
        const double spin_deg = nspin == 1 ? 2.0 : 1.0;

        K_Vectors full_points;
        full_points.is_mp = true;
        full_points.nmp[0] = 2;
        full_points.nmp[1] = 4;
        full_points.nmp[2] = 1;
        full_points.set_nkstot(nfull * spin_mult);
        full_points.set_nkstot_nospin(nfull);
        full_points.set_spin_mult(spin_mult);
        full_points.set_nks(nfull * spin_mult);
        full_points.kvec_c_full = full_kpts;
        for (int spin = 0; spin < spin_mult; ++spin)
        {
            for (int ik = 0; ik < nfull; ++ik)
            {
                full_points.kvec_d.push_back(full_kpts[ik]);
                full_points.kvec_c.push_back(full_kpts[ik]);
                full_points.wk.push_back(spin_deg / static_cast<double>(nfull));
                full_points.isk.push_back(spin);
            }
        }
        int nfull_mut = nfull;
        full_points.para_k.kinfo(nfull_mut, 1, 0, 0, 1, nspin);

        ModulePW::PW_Basis_K full_basis("cpu", "double");
#ifdef __MPI
        full_basis.initmpi(1, 0, POOL_WORLD);
#endif
        full_basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
        full_basis.initparameters(false, ecutwfc, nfull * spin_mult, full_points.kvec_d.data());
        full_basis.setuptransform();
        full_basis.collect_local_pw();
        full_points.ngk.assign(full_basis.npwk, full_basis.npwk + nfull * spin_mult);

        K_Vectors ibz_points;
        ibz_points.is_mp = true;
        ibz_points.nmp[0] = 2;
        ibz_points.nmp[1] = 4;
        ibz_points.nmp[2] = 1;
        ibz_points.set_nkstot(nibz * spin_mult);
        ibz_points.set_nkstot_nospin(nfull);
        ibz_points.set_spin_mult(spin_mult);
        ibz_points.set_nks(nibz * spin_mult);
        ibz_points.kvec_c_full = full_kpts;
        for (int spin = 0; spin < spin_mult; ++spin)
        {
            for (int ik = 0; ik < nibz; ++ik)
            {
                ibz_points.kvec_d.push_back(ibz_kpts[ik]);
                ibz_points.kvec_c.push_back(ibz_kpts[ik]);
                ibz_points.wk.push_back(ibz_mult[ik] * spin_deg / static_cast<double>(nfull));
                ibz_points.isk.push_back(spin);
            }
        }
        int nibz_mut = nibz;
        ibz_points.para_k.kinfo(nibz_mut, 1, 0, 0, 1, nspin);

        ModulePW::PW_Basis_K ibz_basis("cpu", "double");
#ifdef __MPI
        ibz_basis.initmpi(1, 0, POOL_WORLD);
#endif
        ibz_basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
        ibz_basis.initparameters(false, ecutwfc, nibz * spin_mult, ibz_points.kvec_d.data());
        ibz_basis.setuptransform();
        ibz_basis.collect_local_pw();
        ibz_points.ngk.assign(ibz_basis.npwk, ibz_basis.npwk + nibz * spin_mult);

        psi::Psi<std::complex<double>, base_device::DEVICE_CPU> full_psi(
            nfull * spin_mult, nbands, full_basis.npwk_max, full_points.ngk, true);
        psi::Psi<std::complex<double>, base_device::DEVICE_CPU> ibz_psi(
            nibz * spin_mult, nbands, ibz_basis.npwk_max, ibz_points.ngk, true);
        full_psi.zero_out();
        ibz_psi.zero_out();
        ModuleBase::matrix full_wg(nfull * spin_mult, nbands);
        ModuleBase::matrix ibz_wg(nibz * spin_mult, nbands);

        // Populate IBZ states and construct exact time-reversal partners at -q + G0.
        // At TRIM points (2k in Z^3), use time-reversal invariant orbitals u(r) = exp(-i 2k.r) u*(r).
        const ModuleBase::Vector3<double> trim_g0[4][2] = {
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            {{0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}},
            {{0.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}}};
        const ModuleBase::Vector3<double> pair_g[2][2] = {
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            {{0.0, 1.0, 0.0}, {0.0, -1.0, 0.0}}};
        for (int spin = 0; spin < spin_mult; ++spin)
        {
            for (int k = 0; k < nibz; ++k)
            {
                const int ik_ibz = spin * nibz + k;
                const int ik_full = spin * nfull + full_index[k];
                const int ik_tr = partner_index[k] >= 0 ? spin * nfull + partner_index[k] : -1;
                for (int ib = 0; ib < nbands; ++ib)
                {
                    const double occ = 0.85 - 0.15 * ib - 0.05 * k - 0.04 * spin;
                    ibz_wg(ik_ibz, ib) = ibz_points.wk[ik_ibz] * occ;
                    full_wg(ik_full, ib) = full_points.wk[ik_full] * occ;
                    if (ik_tr >= 0)
                    {
                        full_wg(ik_tr, ib) = full_points.wk[ik_tr] * occ;
                    }
                    const double theta = 0.4 + 0.11 * k + 0.08 * ib + 0.05 * spin;
                    const double phase = 0.19 + 0.13 * k + 0.07 * ib;
                    if (ik_tr < 0)
                    {
                        // TRIM point: c(g0) and c(-g0 - 2k) are conjugates (with g0 == 0 real).
                        const ModuleBase::Vector3<double> g0 = trim_g0[k][ib];
                        const ModuleBase::Vector3<double> g1 = -g0 - 2.0 * ibz_kpts[k];
                        const bool same_g = (g0 - g1).norm2() < 1.0e-12;
                        const std::complex<double> c0 =
                            same_g ? std::complex<double>(1.0, 0.0)
                                   : std::polar(std::sqrt(0.5), phase);
                        const int ig_ibz0 = exx_test::find_g_index(ibz_basis, ik_ibz, g0);
                        const int ig_full0 = exx_test::find_g_index(full_basis, ik_full, g0);
                        ASSERT_GE(ig_ibz0, 0);
                        ASSERT_GE(ig_full0, 0);
                        ibz_psi(ik_ibz, ib, ig_ibz0) = c0;
                        full_psi(ik_full, ib, ig_full0) = c0;
                        if (!same_g)
                        {
                            const int ig_ibz1 = exx_test::find_g_index(ibz_basis, ik_ibz, g1);
                            const int ig_full1 = exx_test::find_g_index(full_basis, ik_full, g1);
                            ASSERT_GE(ig_ibz1, 0);
                            ASSERT_GE(ig_full1, 0);
                            ibz_psi(ik_ibz, ib, ig_ibz1) = std::conj(c0);
                            full_psi(ik_full, ib, ig_full1) = std::conj(c0);
                        }
                    }
                    else
                    {
                        const std::complex<double> coeffs[2] = {
                            std::cos(theta), std::polar(std::sin(theta), phase)};
                        for (int ic = 0; ic < 2; ++ic)
                        {
                            const ModuleBase::Vector3<double> &g = pair_g[ib][ic];
                            const int ig_ibz = exx_test::find_g_index(ibz_basis, ik_ibz, g);
                            const int ig_full = exx_test::find_g_index(full_basis, ik_full, g);
                            ASSERT_GE(ig_ibz, 0);
                            ASSERT_GE(ig_full, 0);
                            ibz_psi(ik_ibz, ib, ig_ibz) = coeffs[ic];
                            full_psi(ik_full, ib, ig_full) = coeffs[ic];
                            const ModuleBase::Vector3<double> g_tr = -g - partner_shift[k];
                            const int ig_tr = exx_test::find_g_index(full_basis, ik_tr, g_tr);
                            ASSERT_GE(ig_tr, 0);
                            full_psi(ik_tr, ib, ig_tr) = std::conj(coeffs[ic]);
                        }
                    }
                }
            }
        }

        for (const bool ace : {false, true})
        {
            const double ecut_exx = 24.0;
            {
                for (const bool gamma_extra : {false, true})
                {
                    SCOPED_TRACE(
                        testing::Message() << "nspin=" << nspin << " ace=" << ace << " ecut_exx=" << ecut_exx
                                           << " gamma_extra=" << gamma_extra);
                    General_Exx_Info exx_info;
                    exx_info.hybrid_alpha = 0.25;
                    exx_info.exxace = ace;
                    exx_info.gamma_extrapolation = gamma_extra;
                    exx_info.ecut_exx = ecut_exx;
                    exx_info.ecutexx_user_set = ecut_exx < 24.0;
                    exx_info.coulomb_param[Conv_Coulomb_Pot_K::Coulomb_Type::Fock] = {
                        {{"alpha", "1.0"}, {"singularity_correction", "gygi"}}};

                    hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> full_op(
                        full_points.isk.data(), &full_basis, &rho_basis, &full_points, &cell, exx_info, nspin, 0);
                    hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> ibz_op(
                        ibz_points.isk.data(), &ibz_basis, &rho_basis, &ibz_points, &cell, exx_info, nspin, 0);

                    double full_trace = 0.0;
                    double ibz_trace = 0.0;
                    double *full_trace_ptr = ace ? &full_trace : nullptr;
                    double *ibz_trace_ptr = ace ? &ibz_trace : nullptr;
                    full_op.update_source(full_psi, full_wg, full_trace_ptr);
                    ibz_op.update_source(ibz_psi, ibz_wg, ibz_trace_ptr);

                    const double full_energy = full_op.cal_exx_energy(full_psi, full_wg);
                    const double ibz_energy = ibz_op.cal_exx_energy(ibz_psi, ibz_wg);
                    EXPECT_NEAR(ibz_energy, full_energy, 1.0e-11);
                    if (ace)
                    {
                        EXPECT_NEAR(ibz_trace, full_energy, 1.0e-11);
                        EXPECT_NEAR(full_trace, full_energy, 1.0e-11);
                    }

                    for (int spin = 0; spin < spin_mult; ++spin)
                    {
                        for (int k = 0; k < nibz; ++k)
                        {
                            const int ik_ibz = spin * nibz + k;
                            const int ik_full = spin * nfull + full_index[k];
                            std::vector<std::complex<double>> full_hpsi(
                                static_cast<std::size_t>(nbands) * full_basis.npwk_max);
                            std::vector<std::complex<double>> ibz_hpsi(
                                static_cast<std::size_t>(nbands) * ibz_basis.npwk_max);
                            full_op.init(ik_full);
                            ibz_op.init(ik_ibz);
                            full_op.act(
                                nbands, full_basis.npwk_max, 1, &full_psi(ik_full, 0, 0), full_hpsi.data(),
                                full_basis.npwk[ik_full], true);
                            ibz_op.act(
                                nbands, ibz_basis.npwk_max, 1, &ibz_psi(ik_ibz, 0, 0), ibz_hpsi.data(),
                                ibz_basis.npwk[ik_ibz], true);
                            for (int ib = 0; ib < nbands; ++ib)
                            {
                                for (int ig = 0; ig < ibz_basis.npwk[ik_ibz]; ++ig)
                                {
                                    const std::size_t idx_ibz =
                                        static_cast<std::size_t>(ib) * ibz_basis.npwk_max + ig;
                                    const std::size_t idx_full =
                                        static_cast<std::size_t>(ib) * full_basis.npwk_max + ig;
                                    EXPECT_NEAR(std::abs(ibz_hpsi[idx_ibz] - full_hpsi[idx_full]), 0.0, 1.0e-11);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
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
