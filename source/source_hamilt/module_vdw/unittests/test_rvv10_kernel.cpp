// vdw::rvv10_energy: the kernel against a single-mode transform, distributed grids, the density floor and a
// left-handed cell.
#include "test_nonlocal_xc.h"

namespace nonlocal_xc_test
{
TEST_F(NonlocalXCTest, NativeKernelMatchesSingleModeTransform)
{
    // Kernel inputs n and sigma are independent. Choose them so q stays constant and w=w0*(1+t*cos(Gz*z)).
    // For equal q the reduced kernel is -3/[4(1+q R^2)^3]. Its radial transform is
    // F(k) = F(0)*(1+x)*exp(-x), x=k/sqrt(q). Each endpoint supplies half of dF/dq by symmetry.
    const double b = rvv10_b_rpw86;
    const double c = rvv10_c_rpw86;
    const double n0 = 0.012;
    const double q = 0.045;
    const double t = 0.45;
    const double pi = ModuleBase::PI;
    const double kappa0 = 1.5 * pi * b * std::pow(n0 / (9.0 * pi), 1.0 / 6.0);
    const double w0 = n0 / std::pow(kappa0, 1.5);
    const double beta = std::pow(3.0 / (b * b), 0.75) / 32.0;
    const double gz = 0.5 * serial.tpiba; // the third oblique_lattice vector is (0,0,2)*lat0
    const double x = gz / std::sqrt(q);
    const double f0 = -3.0 * pi * pi / (16.0 * std::pow(q, 1.5));
    const double f1 = f0 * (1.0 + x) * std::exp(-x);
    const double df0 = -1.5 * f0 / q;
    const double df1 = f0 * std::exp(-x) * (x * x - 3.0 * (1.0 + x)) / (2.0 * q);
    const double pair = 0.5 * serial.omega * w0 * w0 * (f0 + 0.5 * t * t * f1);
    std::vector<double> density(serial.nrxx);
    std::vector<double> sigma(serial.nrxx);
    std::vector<double> a_ref(serial.nrxx);
    std::vector<double> b_ref(serial.nrxx);
    std::vector<double> a(serial.nrxx);
    std::vector<double> d_sigma(serial.nrxx);
    double nsum = 0.0;
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        const int iz = ir % serial.nz;
        const double phase = ModuleBase::TWO_PI * iz / serial.nz;
        const double harmonic = t * std::cos(phase);
        const double n = n0 * std::pow(1.0 + harmonic, 4.0 / 3.0);
        const double w = w0 * (1.0 + harmonic);
        const double kappa = kappa0 * std::pow(n / n0, 1.0 / 6.0);
        const double frequency2 = q * q * kappa * kappa;
        const double gap2 = frequency2 - 4.0 * pi * n / 3.0;
        ASSERT_GT(gap2, 0.0);
        sigma[ir] = n * n * std::sqrt(gap2 / c);
        density[ir] = n;
        nsum += n;
        const double gamma = gap2 / frequency2;
        const double convolution = w0 * (f0 + harmonic * f1);
        const double dq_convolution = 0.5 * w0 * (df0 + harmonic * df1);
        a_ref[ir] = beta + w * (0.75 * convolution + q * (1.0 / 3.0 - 2.5 * gamma) * dq_convolution) / n;
        b_ref[ir] = w * q * gamma * dq_convolution / sigma[ir];
    }
    const double expected_energy = pair + beta * nsum * serial.omega / serial.nxyz;
    const double energy = vdw::rvv10_energy(serial, b, c, density, sigma, &a, d_sigma, nullptr);
    // The continuum reference has no q interpolation, saturation or radial truncation.
    const double energy_tolerance = 1.0e-3 * std::abs(pair);
    EXPECT_NEAR(energy, expected_energy, energy_tolerance);
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        const double a_tolerance = 3.0e-3 * beta;
        const double b_tolerance = 3.0e-3 * std::abs(b_ref[ir]);
        EXPECT_NEAR(a[ir], a_ref[ir], a_tolerance);
        EXPECT_NEAR(d_sigma[ir], b_ref[ir], b_tolerance);
    }
}

TEST_F(NonlocalXCTest, DistributedGridMatchesCompleteGrid)
{
    // the plane and stick distributions of the channels, uneven on two processes
    expect_distributed_matches_complete(pw, serial);
    // The density grid of a run is a PW_Basis_Big, which hands out whole blocks of bz planes. With a single
    // block of all 12 planes the other processes own no plane at all, while they still take part in every
    // collective transform and reduction.
    ModulePW::PW_Basis_Big big{"cpu", "double"};
    big.setbxyz(1, 1, 12);
    big.initmpi(pw.poolnproc, pw.poolrank, pw.pool_world);
    ModulePW::PW_Basis complete{"cpu", "double"};
    complete.initmpi(1, 0, MPI_COMM_SELF);
    const ModuleBase::Matrix3 lattice = oblique_lattice(1.0);
    setup_grid(big, lattice, basis_cutoff, 12);
    setup_grid(complete, lattice, basis_cutoff, 12);
    ASSERT_EQ(big.nz, 12);
    ASSERT_EQ(big.nplane % 12, 0);
    if (pw.poolnproc >= 2)
    {
        EXPECT_EQ(big.numz[pw.poolnproc - 1], 0);
    }
    expect_distributed_matches_complete(big, complete);
    // the XC evaluator calls add_rvv10 on every process of the pool, also on one without points
    const std::vector<double> valence = local_grid(big, valence_density);
    const std::vector<double> core = local_grid(big, core_density);
    const std::vector<std::vector<double>> unpolarized(1, valence);
    const ChargeOnGrid single(big, unpolarized, core);
#ifdef __LIBXC
    expect_vxc_adds_rvv10("GGA_X_RPW86+GGA_C_PBE", single, 0);
#else
    expect_vxc_adds_rvv10("PBE", single, 0);
#endif
}

TEST_F(NonlocalXCTest, VacuumBelowTheDensityFloorIsLeftOut)
{
    // Rounding noise of a vacuum region (here 1e-9 bohr^-3 with a large, irregular gradient) must act as empty
    // space: no potential there, and the same energy, potential and stress as with zero density.
    const std::vector<double> density = local_grid(serial, valence_density);
    const std::vector<double> bump = local_grid(serial, perturbation);
    std::vector<double> noisy(density);
    std::vector<double> empty(density);
    std::vector<double> sigma(serial.nrxx);
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        sigma[ir] = 1.0e-4 * (1.5 + bump[ir]);
        if (ir % 5 == 0)
        {
            noisy[ir] = 1.0e-9;
            empty[ir] = 0.0;
            sigma[ir] = 1.0e-15 * (2.0 + bump[ir]);
        }
    }
    std::vector<double> a_noisy(serial.nrxx);
    std::vector<double> b_noisy(serial.nrxx);
    std::vector<double> a_empty(serial.nrxx);
    std::vector<double> b_empty(serial.nrxx);
    double t_noisy[9] = {};
    double t_empty[9] = {};
    const double b = rvv10_b_rpw86;
    const double c = rvv10_c_rpw86;
    const double e_noisy = vdw::rvv10_energy(serial, b, c, noisy, sigma, &a_noisy, b_noisy, t_noisy);
    const double e_empty = vdw::rvv10_energy(serial, b, c, empty, sigma, &a_empty, b_empty, t_empty);
    EXPECT_NEAR(e_noisy, e_empty, rounding_tolerance);
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        if (ir % 5 == 0)
        {
            EXPECT_EQ(a_noisy[ir], 0.0);
            EXPECT_EQ(b_noisy[ir], 0.0);
        }
        EXPECT_NEAR(a_noisy[ir], a_empty[ir], rounding_tolerance);
        EXPECT_NEAR(b_noisy[ir], b_empty[ir], rounding_tolerance);
    }
    for (int ab = 0; ab < 9; ++ab)
    {
        EXPECT_NEAR(t_noisy[ab], t_empty[ab], rounding_tolerance);
    }
}

TEST_F(NonlocalXCTest, LeftHandedCellGivesTheMirrorImageResult)
{
    // A mirror image has the same result; a signed cell volume would flip the sign of the energy.
    ModulePW::PW_Basis mirror{"cpu", "double"};
    mirror.initmpi(1, 0, MPI_COMM_SELF);
    const ModuleBase::Matrix3 mirrored = oblique_lattice(-1.0);
    setup_grid(mirror, mirrored, basis_cutoff, 9);
    ASSERT_LT(mirror.latvec.Det(), 0.0);
    const std::vector<double> valence = local_grid(serial, valence_density);
    const std::vector<double> core = local_grid(serial, core_density);
    const VxcResult right_handed = rvv10_result(serial, {valence}, core);
    const VxcResult left_handed = rvv10_result(mirror, {valence}, core);
    expect_same_result(left_handed, right_handed);
}
} // namespace nonlocal_xc_test
