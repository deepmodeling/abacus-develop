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

class EXXPWAce : public testing::Test
{
  protected:
    using Complex = std::complex<double>;
    using CPU = base_device::DEVICE_CPU;
    using Psi = psi::Psi<Complex, CPU>;
    using Exchange = hamilt::OperatorEXXPW<Complex, CPU>;

    UnitCell cell;
    ModulePW::PW_Basis rho_basis{"cpu", "double"};
    ModulePW::PW_Basis_K basis{"cpu", "double"};
    K_Vectors points;
    General_Exx_Info info{};

    void init_basis(
        const std::vector<ModuleBase::Vector3<double>> &kpts, const std::vector<double> &wk, const double ecut_exx)
    {
        cell.lat0 = 6.0;
        cell.latvec = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
        cell.omega = 216.0;
        cell.tpiba = ModuleBase::TWO_PI / cell.lat0;
        cell.tpiba2 = cell.tpiba * cell.tpiba;

#ifdef __MPI
        rho_basis.initmpi(1, 0, POOL_WORLD);
        basis.initmpi(1, 0, POOL_WORLD);
#endif
        rho_basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
        rho_basis.initparameters(false, 24.0);
        rho_basis.setuptransform();
        rho_basis.collect_local_pw();

        // Duplicate the k-point mesh and weights for the two spin channels.
        const int nk = static_cast<int>(kpts.size());
        const int nks = 2 * nk;
        points.set_nkstot(nk);
        points.para_k.kinfo(points.nkstot, 1, 0, 0, 1, 2);
        points.set_nkstot(nks);
        points.set_nkstot_nospin(nk);
        points.set_spin_mult(2);
        points.set_nks(nks);
        for (int spin = 0; spin < 2; ++spin)
        {
            points.kvec_d.insert(points.kvec_d.end(), kpts.begin(), kpts.end());
            points.wk.insert(points.wk.end(), wk.begin(), wk.end());
            points.isk.insert(points.isk.end(), nk, spin);
        }
        points.kvec_c = points.kvec_d;
        basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
        basis.initparameters(false, 6.0, nks, points.kvec_d.data());
        basis.setuptransform();
        basis.collect_local_pw();
        points.ngk.assign(basis.npwk, basis.npwk + nks);

        info.hybrid_alpha = 0.25;
        info.exxace = true;
        info.separate_loop = true;
        info.gamma_extrapolation = false;
        info.ecut_exx = ecut_exx;
        info.coulomb_param[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc] = {
            {{"alpha", "1.0"}, {"omega", "0.6"}, {"singularity_correction", "limits"}}};
    }

    void init_cutoff()
    {
        init_basis({{0.0, 0.0, 0.0}, {0.0, 0.0, 1.0 / 3.0}, {0.0, 0.0, -1.0 / 3.0}}, {0.2, 0.3, 0.5}, 6.0);
    }

    void fill_planes(Psi *waves, ModuleBase::matrix *wg) const
    {
        waves->zero_out();
        for (int spin = 0; spin < 2; ++spin)
        {
            for (int ib = 0; ib < waves->get_nbands(); ++ib)
            {
                (*waves)(spin, ib, ib) = 1.0;
                (*wg)(spin, ib) = 0.8 - 0.2 * ib - 0.1 * spin;
            }
        }
    }

    std::vector<Complex> apply(Exchange *op, const Psi &target, const int ik) const
    {
        const int nbands = target.get_nbands();
        const int nbasis = target.get_nbasis();
        std::vector<Complex> result(nbands * nbasis);
        op->init(ik);
        op->act(nbands, nbasis, 1, &target(ik, 0, 0), result.data(), basis.npwk[ik], true);
        return result;
    }
};

TEST_F(EXXPWAce, ReducedCutoffEnergy)
{
    init_cutoff();
    Psi orbitals(6, 2, basis.npwk_max, points.ngk, true);
    ModuleBase::matrix weights(6, 2);
    ASSERT_NO_FATAL_FAILURE(exx_test::fill_cutoff_orbs(basis, points, &orbitals, &weights));
    Exchange exchange(points.isk.data(), &basis, &rho_basis, &points, &cell, info, 2, 1, 0, 0);
    exchange.update_source(orbitals, weights, nullptr);

    // Independent finite convolution of the prescribed coefficients at ecutexx = 6 Ry.
    // The screened Coulomb sum gives this energy in Ry before applying the hybrid fraction.
    constexpr double reference = -0.08835397843673862;
    const double energy = exchange.cal_exx_energy(orbitals, weights);
    EXPECT_NEAR(energy, reference, 1.0e-11);
}

TEST_F(EXXPWAce, FrozenSource)
{
    init_cutoff();
    Psi target(6, 2, basis.npwk_max, points.ngk, true);
    ModuleBase::matrix target_wg(6, 2);
    ASSERT_NO_FATAL_FAILURE(exx_test::fill_cutoff_orbs(basis, points, &target, &target_wg));
    target.fix_kb(2, 1);
    const Complex *target_pos = target.get_pointer();

    for (bool ace : {false, true})
    {
        SCOPED_TRACE(ace);
        info.exxace = ace;
        Exchange exchange(points.isk.data(), &basis, &rho_basis, &points, &cell, info, 2, 1, 0, 0);
        Psi source(target);
        source.fix_kb(4, 1);
        const Complex *source_pos = source.get_pointer();
        ModuleBase::matrix source_wg(target_wg);
        exchange.update_source(source, source_wg, nullptr);
        EXPECT_EQ(source.get_pointer(), source_pos);

        const double energy = exchange.cal_exx_energy(target, target_wg);
        ASSERT_LT(energy, 0.0);
        const std::vector<Complex> hpsi = apply(&exchange, target, 4);

        // Changing either input must leave the installed exchange operator intact.
        source_wg *= 0.5;
        EXPECT_NEAR(exchange.cal_exx_energy(target, target_wg), energy, 1e-11);
        const std::vector<Complex> after_wg = apply(&exchange, target, 4);
        source.zero_out();
        EXPECT_NEAR(exchange.cal_exx_energy(target, target_wg), energy, 1e-11);
        const std::vector<Complex> after_psi = apply(&exchange, target, 4);
        for (std::size_t i = 0; i < hpsi.size(); ++i)
        {
            EXPECT_NEAR(std::abs(after_wg[i] - hpsi[i]), 0.0, 1e-11);
            EXPECT_NEAR(std::abs(after_psi[i] - hpsi[i]), 0.0, 1e-11);
        }

        // Source occupations enter the operator. Target occupations weight its expectation values.
        exchange.update_source(target, source_wg, nullptr);
        EXPECT_NEAR(exchange.cal_exx_energy(target, target_wg), 0.5 * energy, 1e-11);
        EXPECT_NEAR(exchange.cal_exx_energy(target, source_wg), 0.25 * energy, 1e-11);
        EXPECT_EQ(target.get_pointer(), target_pos);
        EXPECT_EQ(exchange.get_ik(), 4);
    }
}

TEST_F(EXXPWAce, ResizeAndApply)
{
    init_basis({{0.0, 0.0, 0.0}}, {1.0}, 24.0);
    const int nbasis = basis.npwk_max;
    ASSERT_GE(basis.npwk[0], 3);
    info.separate_loop = false;
    Exchange ace(points.isk.data(), &basis, &rho_basis, &points, &cell, info, 2, 1, 0, 0);
    General_Exx_Info direct_info = info;
    direct_info.exxace = false;
    Exchange direct(points.isk.data(), &basis, &rho_basis, &points, &cell, direct_info, 2, 1, 0, 0);

    // For plane-wave sources exchange is diagonal in G. ACE reproduces it on the
    // source waves and annihilates the other waves, even with separate_loop disabled.
    for (int nsrc : {1, 2, 1, 2})
    {
        SCOPED_TRACE(nsrc);
        Psi source(2, nsrc, nbasis, points.ngk, true);
        ModuleBase::matrix weights(2, nsrc);
        fill_planes(&source, &weights);
        ace.update_source(source, weights, nullptr);
        direct.update_source(source, weights, nullptr);
        Exchange fresh(points.isk.data(), &basis, &rho_basis, &points, &cell, info, 2, 1, 0, 0);
        fresh.update_source(source, weights, nullptr);
        for (int ntgt : {1, 3, 2})
        {
            SCOPED_TRACE(ntgt);
            Psi target(2, ntgt, nbasis, points.ngk, true);
            ModuleBase::matrix target_wg(2, ntgt);
            fill_planes(&target, &target_wg);
            const double reference = fresh.cal_exx_energy(target, target_wg);
            EXPECT_NEAR(ace.cal_exx_energy(target, target_wg), reference, 1e-11);
            for (int spin = 0; spin < 2; ++spin)
            {
                const std::vector<Complex> result = apply(&ace, target, spin);
                const std::vector<Complex> rebuilt = apply(&fresh, target, spin);
                const std::vector<Complex> exact = apply(&direct, target, spin);
                for (int ib = 0; ib < ntgt; ++ib)
                {
                    ASSERT_LT(exact[ib * nbasis + ib].real(), -1e-11);
                    for (int ig = 0; ig < nbasis; ++ig)
                    {
                        const int i = ib * nbasis + ig;
                        const Complex expected = ib < nsrc ? exact[i] : Complex(0.0, 0.0);
                        EXPECT_NEAR(std::abs(result[i] - expected), 0.0, 1e-11);
                        EXPECT_NEAR(std::abs(result[i] - rebuilt[i]), 0.0, 1e-11);
                    }
                }
            }
        }
    }
}

TEST_F(EXXPWAce, EmptySpinRebuild)
{
    init_basis({{0.0, 0.0, 0.0}}, {1.0}, 24.0);

    // One normalized G=0 orbital in each spin channel at Gamma.
    Psi orbitals(2, 1, basis.npwk_max, points.ngk, true);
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

    Exchange exchange(points.isk.data(), &basis, &rho_basis, &points, &cell, info, 2, 1, 0, 0);
    ASSERT_NO_THROW(exchange.update_source(orbitals, weights, nullptr));

    std::vector<Complex> before(basis.npwk_max, Complex(0.0, 0.0));
    exchange.init(0);
    orbitals.fix_kb(0, 0);
    exchange.act(1, basis.npwk_max, 1, orbitals.get_pointer(), before.data(), basis.npwk[0], false);
    ASSERT_LT(before[ig0].real(), 0.0);

    // Rebuilding must clear the old down-spin ACE while preserving up-spin exchange.
    weights(1, 0) = 0.0;
    ASSERT_NO_THROW(exchange.update_source(orbitals, weights, nullptr));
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
