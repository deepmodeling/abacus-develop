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
#include <vector>
#include <gtest/gtest.h>

namespace exx_stress_test
{
using T = std::complex<double>;
using Device = base_device::DEVICE_CPU;
using Operator = hamilt::OperatorEXXPW<T, Device>;

CoulombParam make_fock_param(const double alpha, const std::string& singularity)
{
    CoulombParam param;
    param[Conv_Coulomb_Pot_K::Coulomb_Type::Fock] = {
        {{"alpha", std::to_string(alpha)}, {"singularity_correction", singularity}}};
    return param;
}

CoulombParam make_erfc_param(const double alpha, const double omega, const std::string& singularity)
{
    CoulombParam param;
    param[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc] = {
        {{"alpha", std::to_string(alpha)},
         {"omega", std::to_string(omega)},
         {"singularity_correction", singularity}}};
    return param;
}

CoulombParam make_mixed_param(const double fock_alpha, const double erfc_alpha, const double omega)
{
    CoulombParam param = make_fock_param(fock_alpha, "gygi");
    param[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc] =
        make_erfc_param(erfc_alpha, omega, "gygi")[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc];
    return param;
}

// Prescribe plane-wave coefficients on a fixed low-G Miller-index support so the
// orbitals can be frozen exactly across strained lattices (the support stays
// inside the wavefunction sphere for the small FD strain and k shifts).
void fill_orbitals(
    const ModulePW::PW_Basis_K& basis,
    const int nspin,
    psi::Psi<T, Device>* orbitals,
    ModuleBase::matrix* weights)
{
    orbitals->zero_out();
    const int nks = basis.nks;
    const int spatial = nks / nspin;
    for (int ik = 0; ik < nks; ++ik)
    {
        const int ks = ik % spatial;
        for (int ib = 0; ib < 2; ++ib)
        {
            const std::array<ModuleBase::Vector3<double>, 3> support = {
                ModuleBase::Vector3<double>(0.0, ib, 0.0),
                ModuleBase::Vector3<double>(1.0, ib, 0.0),
                ModuleBase::Vector3<double>(0.0, ib, 1.0)};
            const double theta = 0.3 + 0.13 * ks + 0.09 * ib;
            const double phase = 0.17 + 0.21 * ks;
            const std::array<T, 3> amplitude = {
                std::cos(theta),
                std::polar(std::sin(theta), phase),
                std::polar(0.30, 0.5 + 0.10 * ib)};
            for (std::size_t s = 0; s < support.size(); ++s)
            {
                int ig = -1;
                for (int j = 0; j < basis.npwk[ik]; ++j)
                {
                    const ModuleBase::Vector3<double> g = basis.getgdirect(ik, j);
                    if ((g - support[s]).norm2() < 1.0e-12)
                    {
                        ig = j;
                        break;
                    }
                }
                ASSERT_GE(ig, 0) << "k " << ik << " band " << ib << " support " << s;
                (*orbitals)(ik, ib, ig) = amplitude[s];
            }
            const double deg = nspin == 1 ? 2.0 : 1.0;
            (*weights)(ik, ib) = (deg / 3.0) * (0.83 - 0.12 * ib - 0.07 * ks);
        }
    }
}

// Build a complete EXX setup at the given lattice on a uniform 2x2x2 Monkhorst-Pack
// mesh (is_mp and nmp set so gamma extrapolation is genuinely active), freeze the
// prescribed orbitals, and return the exchange energy (Ry) and stress (Ry/bohr^3).
void evaluate(
    const ModuleBase::Matrix3& latvec,
    const General_Exx_Info& exx_info,
    const int nspin,
    const double shift,
    double* energy,
    ModuleBase::matrix* stress)
{
    UnitCell cell;
    cell.lat0 = 6.0;
    cell.latvec = latvec;
    cell.omega = cell.lat0 * cell.lat0 * cell.lat0 * latvec.Det();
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

    const int nmp[3] = {2, 2, 2};
    const int spatial = nmp[0] * nmp[1] * nmp[2];
    const int nks = spatial * nspin;

    K_Vectors points;
    points.set_nks(nks);
    points.set_nkstot(nks);
    points.set_nkstot_nospin(spatial);
    points.set_spin_mult(nspin);
    points.nmp[0] = nmp[0];
    points.nmp[1] = nmp[1];
    points.nmp[2] = nmp[2];
    points.is_mp = true;
    points.kvec_d.resize(nks);
    points.isk.assign(nks, 0);
    points.wk.assign(nks, 2.0 / nks);
    for (int ik = 0; ik < nks; ++ik)
    {
        const int qs = ik % spatial;
        const int i0 = qs / (nmp[1] * nmp[2]);
        const int i1 = (qs / nmp[2]) % nmp[1];
        const int i2 = qs % nmp[2];
        const double d0 = static_cast<double>(i0) / nmp[0] + shift;
        const double d1 = static_cast<double>(i1) / nmp[1] + shift;
        const double d2 = static_cast<double>(i2) / nmp[2] + shift;
        points.kvec_d[ik] = ModuleBase::Vector3<double>(d0, d1, d2);
        points.isk[ik] = ik / spatial;
    }
    points.para_k.kinfo(points.nkstot, 1, 0, 0, 1, 1);

    ModulePW::PW_Basis_K basis("cpu", "double");
#ifdef __MPI
    basis.initmpi(1, 0, POOL_WORLD);
#endif
    basis.initgrids(cell.lat0, cell.latvec, 12, 12, 12);
    basis.initparameters(false, 8.0, nks, points.kvec_d.data());
    basis.setuptransform();
    basis.collect_local_pw();
    // Keep source q coordinates in the same Cartesian convention as the target
    // basis so the strain derivative of |k-q+G|^2 is exact.
    points.kvec_c.assign(basis.kvec_c, basis.kvec_c + nks);
    points.ngk.assign(basis.npwk, basis.npwk + nks);

    psi::Psi<T, Device> orbitals(nks, 2, basis.npwk_max, points.ngk, true);
    ModuleBase::matrix weights(nks, 2);
    ASSERT_NO_FATAL_FAILURE(fill_orbitals(basis, nspin, &orbitals, &weights));

    Operator exchange(points.isk.data(), &basis, &rho_basis, &points, &cell, exx_info, nspin, 0);
    exchange.update_source(orbitals, weights, nullptr);
    *energy = exchange.cal_exx_energy(orbitals, weights);
    *stress = exchange.cal_exx_stress(orbitals, weights);
}

// Central finite difference of the frozen-orbital exchange energy under a
// single-component strain, compared with the analytic stress in Ry/bohr^3.
void verify_fd(const General_Exx_Info& exx_info, const int nspin, const double shift)
{
    const double identity[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    const ModuleBase::Matrix3 lat0(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    double energy0 = 0.0;
    ModuleBase::matrix stress0;
    ASSERT_NO_FATAL_FAILURE(evaluate(lat0, exx_info, nspin, shift, &energy0, &stress0));
    const double omega0 = 216.0;
    const double h = 1.0e-4;
    const double tolerance = 2.0e-6;
    for (int a = 0; a < 3; ++a)
    {
        for (int b = a; b < 3; ++b)
        {
            double plus[9];
            double minus[9];
            for (int i = 0; i < 9; ++i)
            {
                plus[i] = identity[i];
                minus[i] = identity[i];
            }
            // Single-component strain: dE/d eps_ab = -Omega * sigma_ab, so the
            // central difference below isolates sigma(a,b) without a symmetry factor.
            plus[a * 3 + b] += h;
            minus[a * 3 + b] -= h;
            const ModuleBase::Matrix3 deform_plus(
                plus[0], plus[1], plus[2], plus[3], plus[4], plus[5], plus[6], plus[7], plus[8]);
            const ModuleBase::Matrix3 deform_minus(
                minus[0], minus[1], minus[2], minus[3], minus[4], minus[5], minus[6], minus[7], minus[8]);
            const ModuleBase::Matrix3 lat_plus = deform_plus.Transpose();
            const ModuleBase::Matrix3 lat_minus = deform_minus.Transpose();
            double energy_plus = 0.0;
            double energy_minus = 0.0;
            ModuleBase::matrix sp;
            ModuleBase::matrix sm;
            ASSERT_NO_FATAL_FAILURE(evaluate(lat_plus, exx_info, nspin, shift, &energy_plus, &sp));
            ASSERT_NO_FATAL_FAILURE(evaluate(lat_minus, exx_info, nspin, shift, &energy_minus, &sm));
            const double derivative = (energy_plus - energy_minus) / (2.0 * h);
            // cal_exx_energy returns the unscaled (alpha=1) exchange energy, while
            // cal_exx_stress carries hybrid_alpha, so scale the derivative to match.
            const double fd = -exx_info.hybrid_alpha * derivative / omega0;
            SCOPED_TRACE(testing::Message() << "component (" << a << "," << b << ") shift " << shift);
            EXPECT_NEAR(stress0(a, b), fd, tolerance);
        }
    }
}

General_Exx_Info make_info(const CoulombParam& param, const double alpha, const bool gamma, const double ecut_exx)
{
    General_Exx_Info info;
    info.hybrid_alpha = alpha;
    info.exxace = false;
    info.gamma_extrapolation = gamma;
    info.ecut_exx = ecut_exx;
    info.coulomb_param = param;
    return info;
}
} // namespace exx_stress_test

TEST(StressExx, FockGygiMatchesFiniteDifference)
{
    const CoulombParam param = exx_stress_test::make_fock_param(1.0, "gygi");
    const General_Exx_Info no_gamma = exx_stress_test::make_info(param, 1.0, false, 24.0);
    ASSERT_NO_FATAL_FAILURE(exx_stress_test::verify_fd(no_gamma, 1, 0.0));
    const General_Exx_Info gamma = exx_stress_test::make_info(param, 1.0, true, 24.0);
    ASSERT_NO_FATAL_FAILURE(exx_stress_test::verify_fd(gamma, 1, 0.0));
}

TEST(StressExx, ErfcLimitsAndGygiMatchFiniteDifference)
{
    const CoulombParam limits = exx_stress_test::make_erfc_param(1.0, 0.11, "limits");
    const General_Exx_Info no_gamma = exx_stress_test::make_info(limits, 1.0, false, 24.0);
    ASSERT_NO_FATAL_FAILURE(exx_stress_test::verify_fd(no_gamma, 1, 0.0));
    const CoulombParam gygi = exx_stress_test::make_erfc_param(1.0, 0.11, "gygi");
    const General_Exx_Info gamma = exx_stress_test::make_info(gygi, 1.0, true, 24.0);
    ASSERT_NO_FATAL_FAILURE(exx_stress_test::verify_fd(gamma, 1, 0.0));
}

TEST(StressExx, MultiKernelTruncatedEcutexxMatchesFiniteDifference)
{
    const CoulombParam param = exx_stress_test::make_mixed_param(0.5, 0.75, 0.2);
    const General_Exx_Info info = exx_stress_test::make_info(param, 0.4, true, 16.0);
    ASSERT_NO_FATAL_FAILURE(exx_stress_test::verify_fd(info, 1, 0.0));
}

TEST(StressExx, SpinPolarizedFockMatchesFiniteDifference)
{
    const CoulombParam param = exx_stress_test::make_fock_param(1.0, "gygi");
    const General_Exx_Info info = exx_stress_test::make_info(param, 1.0, true, 24.0);
    ASSERT_NO_FATAL_FAILURE(exx_stress_test::verify_fd(info, 2, 0.0));
}

TEST(StressExx, SpinPolarizedMixedMatchesFiniteDifference)
{
    const CoulombParam param = exx_stress_test::make_mixed_param(0.5, 0.75, 0.2);
    const General_Exx_Info info = exx_stress_test::make_info(param, 0.4, true, 24.0);
    ASSERT_NO_FATAL_FAILURE(exx_stress_test::verify_fd(info, 2, 0.0));
}

// A uniform k shift leaves every k-q transfer unchanged, so the stress (like the
// energy) must be shift invariant; this guards the shared zero-mode correction.
TEST(StressExx, StressIsInvariantUnderKShift)
{
    const ModuleBase::Matrix3 lat0(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const CoulombParam param = exx_stress_test::make_fock_param(1.0, "gygi");
    const General_Exx_Info gamma = exx_stress_test::make_info(param, 1.0, true, 24.0);
    double energy_centered = 0.0;
    double energy_shifted = 0.0;
    ModuleBase::matrix stress_centered;
    ModuleBase::matrix stress_shifted;
    ASSERT_NO_FATAL_FAILURE(exx_stress_test::evaluate(lat0, gamma, 1, 0.0, &energy_centered, &stress_centered));
    ASSERT_NO_FATAL_FAILURE(exx_stress_test::evaluate(lat0, gamma, 1, 0.25, &energy_shifted, &stress_shifted));
    const double tolerance = 1.0e-9;
    for (int a = 0; a < 3; ++a)
    {
        for (int b = 0; b < 3; ++b)
        {
            SCOPED_TRACE(testing::Message() << "component (" << a << "," << b << ")");
            EXPECT_NEAR(stress_centered(a, b), stress_shifted(a, b), tolerance);
        }
    }
}

int main(int argc, char** argv)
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