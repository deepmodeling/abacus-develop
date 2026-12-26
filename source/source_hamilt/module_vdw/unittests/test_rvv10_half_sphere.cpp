// vdw::rvv10::half_sphere: the half-sphere basis against the full sphere, and after a cell update.
#include "test_nonlocal_xc.h"

namespace nonlocal_xc_test
{
TEST_F(NonlocalXCTest, FullSphereMatchesHalfSphere)
{
    // The channels are transformed on a gamma-only half sphere built from the density basis. With the second
    // plane-wave distribution the kernel keeps them on the full sphere of the density basis instead; both
    // evaluate the same sums, so the results differ by rounding only.
    ModulePW::PW_Basis full{"cpu", "double"};
    full.initmpi(1, 0, MPI_COMM_SELF);
    full.initgrids(10.0, oblique_lattice(1.0), 5, 7, 9);
    full.initparameters(false, basis_cutoff, 2, true);
    full.setuptransform();
    full.collect_local_pw();
    ASSERT_EQ(full.nrxx, serial.nrxx);
    const std::vector<double> density = local_grid(serial, valence_density);
    const std::vector<double> bump = local_grid(serial, perturbation);
    std::vector<double> sigma(serial.nrxx);
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        sigma[ir] = 1.0e-4 * (1.5 + bump[ir]); // any positive field is a valid kernel input
    }
    std::vector<double> a_half(serial.nrxx);
    std::vector<double> b_half(serial.nrxx);
    std::vector<double> a_full(serial.nrxx);
    std::vector<double> b_full(serial.nrxx);
    double t_half[9] = {};
    double t_full[9] = {};
    const double b = rvv10_b_rpw86;
    const double c = rvv10_c_rpw86;
    const double e_half = vdw::rvv10_energy(serial, b, c, density, sigma, &a_half, b_half, t_half);
    const double e_full = vdw::rvv10_energy(full, b, c, density, sigma, &a_full, b_full, t_full);
    EXPECT_NEAR(e_full, e_half, rounding_tolerance);
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        EXPECT_NEAR(a_full[ir], a_half[ir], rounding_tolerance);
        EXPECT_NEAR(b_full[ir], b_half[ir], rounding_tolerance);
    }
    for (int ab = 0; ab < 9; ++ab)
    {
        EXPECT_NEAR(t_full[ab], t_half[ab], rounding_tolerance);
    }
}

TEST_F(NonlocalXCTest, HalfSphereKeepsTheGVectorsOfACellUpdate)
{
    // A cell relaxation gives the density basis a new lattice but keeps its G vectors (ESolver_FP::before_scf).
    // The half sphere must keep them too, so that the result equals the full-sphere one of the updated basis,
    // which the second plane-wave distribution selects. The shear moves some G vectors across the cutoff.
    const ModuleBase::Matrix3 lattice = oblique_lattice(1.0);
    const ModuleBase::Matrix3 sheared = strained_lattice(lattice, 0, 1, 0.1);
    ModulePW::PW_Basis half_path{"cpu", "double"};
    ModulePW::PW_Basis full_path{"cpu", "double"};
    half_path.initmpi(1, 0, MPI_COMM_SELF);
    full_path.initmpi(1, 0, MPI_COMM_SELF);
    setup_grid(half_path, lattice, basis_cutoff, 9);
    full_path.initgrids(10.0, lattice, 5, 7, 9);
    full_path.initparameters(false, basis_cutoff, 2, true);
    full_path.setuptransform();
    full_path.collect_local_pw();
    const std::vector<double> density = local_grid(half_path, valence_density);
    const std::vector<double> core = local_grid(half_path, core_density);
    // the first call sets up the half sphere for the original cell
    rvv10_result(half_path, {density}, core);
    for (ModulePW::PW_Basis *basis : {&half_path, &full_path})
    {
        basis->initgrids(10.0, sheared, 5, 7, 9);
        basis->collect_local_pw();
    }
    ModulePW::PW_Basis fresh{"cpu", "double"};
    fresh.initmpi(1, 0, MPI_COMM_SELF);
    setup_grid(fresh, sheared, basis_cutoff, 9);
    EXPECT_NE(fresh.npwtot, half_path.npwtot);
    expect_same_result(rvv10_result(half_path, {density}, core), rvv10_result(full_path, {density}, core));
    const ModuleBase::matrix half_stress = rvv10_stress(half_path, {density}, core);
    const ModuleBase::matrix full_stress = rvv10_stress(full_path, {density}, core);
    for (int a = 0; a < 3; ++a)
    {
        for (int b = 0; b < 3; ++b)
        {
            EXPECT_NEAR(half_stress(a, b), full_stress(a, b), rounding_tolerance);
        }
    }
}
} // namespace nonlocal_xc_test
