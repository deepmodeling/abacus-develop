#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_global.h"
#include "source_base/vector3.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_pw/module_pwdft/op_pw_exx.h"

#include <array>
#include <cmath>
#include <complex>
#include <gtest/gtest.h>
#include <memory>
#include <vector>

namespace exx_vel_test
{
using Complex = std::complex<double>;
using Device = base_device::DEVICE_CPU;
using Operator = hamilt::OperatorEXXPW<Complex, Device>;
using Tensor = ct::Tensor;
using Vector = ModuleBase::Vector3<double>;

constexpr double kLat0 = 6.0;
constexpr double kEcutWfc = 8.0;
constexpr double kEcutRho = 24.0;
constexpr int kNfft = 12;

ModuleBase::Matrix3 make_skew_lattice() { return ModuleBase::Matrix3(1.00, 0.12, 0.04, 0.08, 1.06, -0.05, -0.03, 0.09, 0.95); }

void init_cell(UnitCell *cell)
{
    cell->lat0 = kLat0;
    cell->latvec = make_skew_lattice();
    cell->omega = kLat0 * kLat0 * kLat0 * cell->latvec.Det();
    cell->tpiba = ModuleBase::TWO_PI / kLat0;
    cell->tpiba2 = cell->tpiba * cell->tpiba;
}

CoulombParam make_fock_param(const double alpha, const std::string &singularity)
{
    CoulombParam param;
    param[Conv_Coulomb_Pot_K::Coulomb_Type::Fock] = {{{"alpha", std::to_string(alpha)}, {"singularity_correction", singularity}}};
    return param;
}

CoulombParam make_erfc_param(const double alpha, const double omega, const std::string &singularity)
{
    CoulombParam param;
    param[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc] = {
        {{"alpha", std::to_string(alpha)}, {"omega", std::to_string(omega)}, {"singularity_correction", singularity}}};
    return param;
}

CoulombParam make_mixed_param(const double fock_alpha, const double erfc_alpha, const double omega)
{
    CoulombParam param = make_fock_param(fock_alpha, "gygi");
    param[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc] =
        make_erfc_param(erfc_alpha, omega, "gygi")[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc];
    return param;
}

General_Exx_Info make_info(const CoulombParam &param, const double alpha, const bool gamma, const double ecut_exx)
{
    General_Exx_Info info;
    info.hybrid_alpha = alpha;
    info.exxace = false;
    info.gamma_extrapolation = gamma;
    info.ecut_exx = ecut_exx;
    info.coulomb_param = param;
    return info;
}

int find_g_index(const ModulePW::PW_Basis_K &basis, const int ik, const Vector &miller)
{
    for (int ig = 0; ig < basis.npwk[ik]; ++ig)
    {
        const Vector g = basis.getgdirect(ik, ig);
        if ((g - miller).norm2() < 1.0e-12)
        {
            return ig;
        }
    }
    return -1;
}

// Fill smooth, deterministic plane-wave coefficients on a fixed low-G Miller support
// so the periodic part u_k(r) stays identical across finite-difference k shifts.
void fill_orbitals(const ModulePW::PW_Basis_K &basis, const int nspin, const int nbands,
    psi::Psi<Complex, Device> *orbitals, ModuleBase::matrix *weights)
{
    const int npol = nspin == 4 ? 2 : 1;
    const int nks = basis.nks;
    const int spin_channels = nspin == 2 ? 2 : 1;
    const int spatial = nks / spin_channels;
    orbitals->zero_out();
    for (int ik = 0; ik < nks; ++ik)
    {
        const int spin = ik / spatial;
        const int ks = ik % spatial;
        for (int ib = 0; ib < nbands; ++ib)
        {
            for (int is = 0; is < npol; ++is)
            {
                const std::array<Vector, 3> support = {
                    Vector(0.0, ib, 0.0),
                    Vector(1.0, ib, is),
                    Vector(0.0, is, 1.0)};
                const double theta = 0.25 + 0.14 * ks + 0.09 * ib + 0.11 * spin + 0.07 * is;
                const double phase = 0.19 + 0.23 * ks + 0.31 * is;
                const std::array<Complex, 3> amp = {
                    std::cos(theta),
                    std::polar(std::sin(theta), phase),
                    std::polar(0.28 + 0.05 * is, 0.45 + 0.12 * ib + 0.2 * spin)};
                for (std::size_t idx = 0; idx < support.size(); ++idx)
                {
                    const int ig = find_g_index(basis, ik, support[idx]);
                    ASSERT_GE(ig, 0) << "k " << ik << " band " << ib << " spinor " << is << " support " << idx;
                    (*orbitals)(ik, ib, is * basis.npwk_max + ig) = amp[idx];
                }
            }
            const double deg = nspin == 1 ? 2.0 : 1.0;
            if (weights != nullptr)
            {
                (*weights)(ik, ib) = (deg / spatial) * (0.82 - 0.14 * ib - 0.06 * ks - 0.08 * spin);
            }
        }
    }
}

void init_rho_basis(const UnitCell &cell, ModulePW::PW_Basis *rho_basis)
{
#ifdef __MPI
    rho_basis->initmpi(1, 0, POOL_WORLD);
#endif
    rho_basis->initgrids(cell.lat0, cell.latvec, kNfft, kNfft, kNfft);
    rho_basis->initparameters(false, kEcutRho);
    rho_basis->setuptransform();
    rho_basis->collect_local_pw();
}

void init_mp_source(const UnitCell &cell, const int nspin, const int nbands,
    std::unique_ptr<ModulePW::PW_Basis_K> *source_basis, std::unique_ptr<K_Vectors> *source_points,
    Tensor *source_tensor, ModuleBase::matrix *source_weights)
{
    const int nmp[3] = {2, 2, 2};
    const int spatial = nmp[0] * nmp[1] * nmp[2];
    const int spin_channels = nspin == 2 ? 2 : 1;
    const int nks = spatial * spin_channels;
    const int npol = nspin == 4 ? 2 : 1;

    source_points->reset(new K_Vectors());
    K_Vectors &points = **source_points;
    points.set_nks(nks);
    points.set_nkstot(nks);
    points.set_nkstot_nospin(spatial);
    points.set_spin_mult(spin_channels);
    points.nmp[0] = nmp[0];
    points.nmp[1] = nmp[1];
    points.nmp[2] = nmp[2];
    points.is_mp = true;
    points.kvec_d.resize(nks);
    points.isk.assign(nks, 0);
    const double deg = nspin == 1 ? 2.0 : 1.0;
    points.wk.assign(nks, deg / spatial);
    for (int ik = 0; ik < nks; ++ik)
    {
        const int qs = ik % spatial;
        const int i0 = qs / (nmp[1] * nmp[2]);
        const int i1 = (qs / nmp[2]) % nmp[1];
        const int i2 = qs % nmp[2];
        const double d0 = static_cast<double>(i0) / nmp[0];
        const double d1 = static_cast<double>(i1) / nmp[1];
        const double d2 = static_cast<double>(i2) / nmp[2];
        points.kvec_d[ik] = Vector(d0, d1, d2);
        points.isk[ik] = ik / spatial;
    }
    int nq_spatial = spatial;
    points.para_k.kinfo(nq_spatial, 1, 0, 0, 1, nspin);

    source_basis->reset(new ModulePW::PW_Basis_K("cpu", "double"));
    ModulePW::PW_Basis_K &basis = **source_basis;
#ifdef __MPI
    basis.initmpi(1, 0, POOL_WORLD);
#endif
    basis.initgrids(cell.lat0, cell.latvec, kNfft, kNfft, kNfft);
    basis.initparameters(false, kEcutWfc, nks, points.kvec_d.data());
    basis.setuptransform();
    basis.collect_local_pw();
    points.kvec_c.assign(basis.kvec_c, basis.kvec_c + nks);
    points.ngk.assign(basis.npwk, basis.npwk + nks);

    psi::Psi<Complex, Device> orbitals(nks, nbands, npol * basis.npwk_max, points.ngk, true);
    source_weights->create(nks, nbands);
    ASSERT_NO_FATAL_FAILURE(fill_orbitals(basis, nspin, nbands, &orbitals, source_weights));

    // Keep unused local variable out of source_tensor construction.
    source_tensor->resize({nks, nbands, npol * basis.npwk_max});
    const std::size_t total = static_cast<std::size_t>(nks) * nbands * npol * basis.npwk_max;
    std::copy_n(orbitals.get_pointer(), total, source_tensor->data<Complex>());
}

void init_target_basis(const UnitCell &cell, const Vector &k_d, const int nspin,
    ModulePW::PW_Basis_K *target_basis, K_Vectors *target_points)
{
    const int spin_channels = nspin == 2 ? 2 : 1;
    std::vector<Vector> kvecs(spin_channels, k_d);
    target_points->set_nks(spin_channels);
    target_points->set_nkstot(spin_channels);
    target_points->set_nkstot_nospin(1);
    target_points->set_spin_mult(spin_channels);
    target_points->kvec_d = kvecs;
    target_points->isk.resize(spin_channels);
    for (int s = 0; s < spin_channels; ++s)
    {
        target_points->isk[s] = s;
    }
    const double deg = nspin == 1 ? 2.0 : 1.0;
    target_points->wk.assign(spin_channels, deg);
    int nq_one = 1;
    target_points->para_k.kinfo(nq_one, 1, 0, 0, 1, nspin);

#ifdef __MPI
    target_basis->initmpi(1, 0, POOL_WORLD);
#endif
    target_basis->initgrids(cell.lat0, cell.latvec, kNfft, kNfft, kNfft);
    target_basis->initparameters(false, kEcutWfc, spin_channels, kvecs.data());
    target_basis->setuptransform();
    target_basis->collect_local_pw();
    target_points->kvec_c.assign(target_basis->kvec_c, target_basis->kvec_c + spin_channels);
    target_points->ngk.assign(target_basis->npwk, target_basis->npwk + spin_channels);
}

void eval_exx_at_k(const UnitCell &cell, ModulePW::PW_Basis *rho_basis, const General_Exx_Info &info, const int nspin,
    const int nbands, const Vector &k_d, const int target_spin, const bool eval_vel, ModulePW::PW_Basis_K *out_basis,
    std::vector<Complex> *out_vec, std::vector<Complex> *out_psi)
{
    const int npol = nspin == 4 ? 2 : 1;
    std::unique_ptr<ModulePW::PW_Basis_K> src_basis;
    std::unique_ptr<K_Vectors> src_points;
    Tensor src_tensor(ct::DataTypeToEnum<Complex>::value, ct::DeviceType::CpuDevice, {0, 0, 0});
    ModuleBase::matrix src_wg;
    ASSERT_NO_FATAL_FAILURE(init_mp_source(cell, nspin, nbands, &src_basis, &src_points, &src_tensor, &src_wg));

    K_Vectors target_points;
    init_target_basis(cell, k_d, nspin, out_basis, &target_points);

    const int nbasis = npol * out_basis->npwk_max;
    psi::Psi<Complex, Device> target_psi(target_points.get_nks(), nbands, nbasis, target_points.ngk, true);
    ASSERT_NO_FATAL_FAILURE(fill_orbitals(*out_basis, nspin, nbands, &target_psi, nullptr));

    Operator op(target_points.isk.data(), out_basis, rho_basis, &target_points, &cell, info, nspin, 0);
    op.set_source(std::move(src_basis), std::move(src_points), std::move(src_tensor), src_wg);
    op.init(target_spin);

    const Complex *psi_k = &target_psi(target_spin, 0, 0);
    if (out_psi != nullptr)
    {
        out_psi->assign(psi_k, psi_k + static_cast<std::size_t>(nbands) * nbasis);
    }
    if (eval_vel)
    {
        out_vec->assign(static_cast<std::size_t>(3) * nbands * nbasis, Complex(0.0, 0.0));
        op.act_velocity(target_spin, nbands, nbasis, npol, psi_k, out_vec->data(), out_basis->npwk_max);
    }
    else
    {
        out_vec->assign(static_cast<std::size_t>(nbands) * nbasis, Complex(0.0, 0.0));
        op.act(nbands * npol, nbasis, npol, psi_k, out_vec->data(), out_basis->npwk[target_spin], true);
    }
}

void verify_exx_fd(const General_Exx_Info &info, const int nspin, const Vector &k0_d, const double h,
    const double rel_tol, const double abs_tol)
{
    UnitCell cell;
    init_cell(&cell);
    ModulePW::PW_Basis rho_basis("cpu", "double");
    init_rho_basis(cell, &rho_basis);
    const int nbands = 2;
    const int npol = nspin == 4 ? 2 : 1;
    const int spin_channels = nspin == 2 ? 2 : 1;
    const ModuleBase::Matrix3 lat_t = cell.latvec.Transpose();

    for (int target_spin = 0; target_spin < spin_channels; ++target_spin)
    {
        ModulePW::PW_Basis_K b0("cpu", "double");
        std::vector<Complex> v_analytic;
        ASSERT_NO_FATAL_FAILURE(eval_exx_at_k(cell, &rho_basis, info, nspin, nbands, k0_d, target_spin, true, &b0, &v_analytic, nullptr));
        const int nbasis0 = npol * b0.npwk_max;
        const Vector k0_c = b0.kvec_c[target_spin];

        for (int dir = 0; dir < 3; ++dir)
        {
            Vector delta_c(0.0, 0.0, 0.0);
            delta_c[dir] = h / cell.tpiba;
            const Vector delta_d = delta_c * lat_t;

            ModulePW::PW_Basis_K bp("cpu", "double");
            ModulePW::PW_Basis_K bm("cpu", "double");
            std::vector<Complex> hp;
            std::vector<Complex> hm;
            ASSERT_NO_FATAL_FAILURE(eval_exx_at_k(
                cell, &rho_basis, info, nspin, nbands, k0_d + delta_d, target_spin, false, &bp, &hp, nullptr));
            ASSERT_NO_FATAL_FAILURE(eval_exx_at_k(
                cell, &rho_basis, info, nspin, nbands, k0_d - delta_d, target_spin, false, &bm, &hm, nullptr));
            EXPECT_NEAR((bp.kvec_c[target_spin] - (k0_c + delta_c)).norm(), 0.0, 1.0e-12);
            EXPECT_NEAR((bm.kvec_c[target_spin] - (k0_c - delta_c)).norm(), 0.0, 1.0e-12);

            double max_err = 0.0;
            double ref_norm = 0.0;
            int matched = 0;
            for (int ig0 = 0; ig0 < b0.npwk[target_spin]; ++ig0)
            {
                const Vector g = b0.getgdirect(target_spin, ig0);
                const int igp = find_g_index(bp, target_spin, g);
                const int igm = find_g_index(bm, target_spin, g);
                if (igp < 0 || igm < 0)
                {
                    continue;
                }
                ++matched;
                for (int ib = 0; ib < nbands; ++ib)
                {
                    for (int is = 0; is < npol; ++is)
                    {
                        const std::size_t off0 = static_cast<std::size_t>(dir) * nbands * nbasis0 +
                                                 static_cast<std::size_t>(ib) * nbasis0 +
                                                 static_cast<std::size_t>(is) * b0.npwk_max + ig0;
                        const std::size_t offp = static_cast<std::size_t>(ib) * npol * bp.npwk_max +
                                                 static_cast<std::size_t>(is) * bp.npwk_max + igp;
                        const std::size_t offm = static_cast<std::size_t>(ib) * npol * bm.npwk_max +
                                                 static_cast<std::size_t>(is) * bm.npwk_max + igm;
                        // H_exx is in Rydberg units; velocity is in Hartree atomic units (0.5 * dH_Ry / dk).
                        const Complex fd = ModuleBase::Ry_to_Hartree * (hp[offp] - hm[offm]) / (2.0 * h);
                        const double err = std::abs(v_analytic[off0] - fd);
                        max_err = std::max(max_err, err);
                        ref_norm = std::max(ref_norm, std::abs(fd));
                    }
                }
            }
            ASSERT_GT(matched, 10);
            ASSERT_GT(ref_norm, 1.0e-3);
            const double limit = std::max(abs_tol, rel_tol * ref_norm);
            SCOPED_TRACE(testing::Message() << "spin=" << target_spin << " dir=" << dir << " ref=" << ref_norm);
            EXPECT_LE(max_err, limit);
        }
    }
}
} // namespace exx_vel_test

TEST(OpPwExxVel, FockGygiMatchesFiniteDifference)
{
    const CoulombParam param = exx_vel_test::make_fock_param(1.0, "gygi");
    const exx_vel_test::Vector k0(0.13, -0.21, 0.27);
    const General_Exx_Info no_gamma = exx_vel_test::make_info(param, 1.0, false, exx_vel_test::kEcutRho);
    ASSERT_NO_FATAL_FAILURE(exx_vel_test::verify_exx_fd(no_gamma, 1, k0, 1.0e-5, 1.0e-5, 1.0e-7));
    // Keep h small enough that gamma_extrapolation grid weights stay fixed across k +/- h.
    const General_Exx_Info gamma = exx_vel_test::make_info(param, 1.0, true, exx_vel_test::kEcutRho);
    ASSERT_NO_FATAL_FAILURE(exx_vel_test::verify_exx_fd(gamma, 1, exx_vel_test::Vector(0.0, 0.0, 0.0), 1.0e-7, 1.0e-5, 1.0e-6));
}

TEST(OpPwExxVel, ErfcLimitsAndGygiMatchFiniteDifference)
{
    const exx_vel_test::Vector k0(0.13, -0.21, 0.27);
    const CoulombParam limits = exx_vel_test::make_erfc_param(1.0, 0.25, "limits");
    const General_Exx_Info no_gamma = exx_vel_test::make_info(limits, 0.35, false, exx_vel_test::kEcutRho);
    ASSERT_NO_FATAL_FAILURE(exx_vel_test::verify_exx_fd(no_gamma, 1, k0, 1.0e-5, 1.0e-5, 1.0e-7));
    const CoulombParam gygi = exx_vel_test::make_erfc_param(1.0, 0.25, "gygi");
    const General_Exx_Info gamma = exx_vel_test::make_info(gygi, 0.35, true, exx_vel_test::kEcutRho);
    ASSERT_NO_FATAL_FAILURE(exx_vel_test::verify_exx_fd(gamma, 1, k0, 1.0e-7, 1.0e-5, 1.0e-6));
}

TEST(OpPwExxVel, MultiKernelTruncatedEcutexxMatchesFiniteDifference)
{
    const CoulombParam param = exx_vel_test::make_mixed_param(0.5, 0.75, 0.2);
    const General_Exx_Info info = exx_vel_test::make_info(param, 0.4, true, 14.0);
    const exx_vel_test::Vector k0(0.13, -0.21, 0.27);
    ASSERT_NO_FATAL_FAILURE(exx_vel_test::verify_exx_fd(info, 1, k0, 1.0e-7, 1.0e-5, 1.0e-6));
}

TEST(OpPwExxVel, SpinPolarizedMatchesFiniteDifference)
{
    const CoulombParam param = exx_vel_test::make_mixed_param(0.5, 0.75, 0.2);
    const General_Exx_Info info = exx_vel_test::make_info(param, 0.4, false, 16.0);
    const exx_vel_test::Vector k0(0.13, -0.21, 0.27);
    ASSERT_NO_FATAL_FAILURE(exx_vel_test::verify_exx_fd(info, 2, k0, 1.0e-5, 1.0e-5, 1.0e-7));
}

TEST(OpPwExxVel, NoncollinearMatchesFiniteDifference)
{
    const CoulombParam param = exx_vel_test::make_fock_param(1.0, "gygi");
    const General_Exx_Info info = exx_vel_test::make_info(param, 0.5, false, exx_vel_test::kEcutRho);
    const exx_vel_test::Vector k0(0.13, -0.21, 0.27);
    ASSERT_NO_FATAL_FAILURE(exx_vel_test::verify_exx_fd(info, 4, k0, 1.0e-5, 1.0e-5, 1.0e-7));
}

TEST(OpPwExxVel, AccumulatesAndIsHermitian)
{
    UnitCell cell;
    exx_vel_test::init_cell(&cell);
    ModulePW::PW_Basis rho_basis("cpu", "double");
    exx_vel_test::init_rho_basis(cell, &rho_basis);
    const CoulombParam param = exx_vel_test::make_fock_param(1.0, "gygi");
    const General_Exx_Info info = exx_vel_test::make_info(param, 0.6, false, exx_vel_test::kEcutRho);
    const exx_vel_test::Vector k0(0.13, -0.21, 0.27);
    const int nbands = 2;

    std::unique_ptr<ModulePW::PW_Basis_K> src_basis;
    std::unique_ptr<K_Vectors> src_points;
    exx_vel_test::Tensor src_tensor(
        ct::DataTypeToEnum<exx_vel_test::Complex>::value, ct::DeviceType::CpuDevice, {0, 0, 0});
    ModuleBase::matrix src_wg;
    ASSERT_NO_FATAL_FAILURE(exx_vel_test::init_mp_source(cell, 1, nbands, &src_basis, &src_points, &src_tensor, &src_wg));

    ModulePW::PW_Basis_K b0("cpu", "double");
    K_Vectors tpoints;
    exx_vel_test::init_target_basis(cell, k0, 1, &b0, &tpoints);
    const int npw = b0.npwk[0];
    const int nbasis = b0.npwk_max;
    psi::Psi<exx_vel_test::Complex, exx_vel_test::Device> psi0(1, nbands, nbasis, tpoints.ngk, true);
    ASSERT_NO_FATAL_FAILURE(exx_vel_test::fill_orbitals(b0, 1, nbands, &psi0, nullptr));

    exx_vel_test::Operator op(tpoints.isk.data(), &b0, &rho_basis, &tpoints, &cell, info, 1, 0);
    op.set_source(std::move(src_basis), std::move(src_points), std::move(src_tensor), src_wg);
    EXPECT_FALSE(op.source_distributed());

    const std::size_t total = static_cast<std::size_t>(3) * nbands * nbasis;
    const exx_vel_test::Complex seed(0.7, -0.3);
    std::vector<exx_vel_test::Complex> pure(total, exx_vel_test::Complex(0.0, 0.0));
    std::vector<exx_vel_test::Complex> accum(total, seed);
    op.act_velocity(0, nbands, nbasis, 1, &psi0(0, 0, 0), pure.data(), nbasis);
    op.act_velocity(0, nbands, nbasis, 1, &psi0(0, 0, 0), accum.data(), nbasis);
    for (int dir = 0; dir < 3; ++dir)
    {
        for (int ib = 0; ib < nbands; ++ib)
        {
            for (int ig = 0; ig < npw; ++ig)
            {
                const std::size_t idx = static_cast<std::size_t>(dir) * nbands * nbasis + ib * nbasis + ig;
                EXPECT_NEAR(accum[idx].real(), (seed + pure[idx]).real(), 1.0e-12);
                EXPECT_NEAR(accum[idx].imag(), (seed + pure[idx]).imag(), 1.0e-12);
            }
        }
        // Check Hermiticity <psi_0 | v_dir | psi_1> == conj(<psi_1 | v_dir | psi_0>).
        exx_vel_test::Complex m01(0.0, 0.0);
        exx_vel_test::Complex m10(0.0, 0.0);
        for (int ig = 0; ig < npw; ++ig)
        {
            const std::size_t base = static_cast<std::size_t>(dir) * nbands * nbasis;
            m01 += std::conj(psi0(0, 0, ig)) * pure[base + nbasis + ig];
            m10 += std::conj(psi0(0, 1, ig)) * pure[base + ig];
        }
        EXPECT_NEAR(m01.real(), m10.real(), 1.0e-12);
        EXPECT_NEAR(m01.imag(), -m10.imag(), 1.0e-12);
    }
}

int main(int argc, char **argv)
{
    int nproc = 1;
    int rank = 0;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, nproc, threads, rank);
#ifdef __MPI
    int bsize = 1;
    int brank = 0;
    int bgrp = 0;
    int psize = 1;
    int prank = 0;
    int pool = 0;
    Parallel_Global::init_pools(nproc, rank, 1, 1, bsize, brank, bgrp, psize, prank, pool);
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
