// vdw::rvv10::half_sphere: the half-sphere basis against the full sphere, after a cell update and for a new set of
// G vectors. Every test asserts which of the two bases is used, since the full sphere is a silent fallback.
#include "source_hamilt/module_vdw/rvv10_half_sphere.h"
#include "test_nonlocal_xc.h"

namespace nonlocal_xc_test
{
namespace
{
/// Sets up basis on one process. The second plane-wave distribution makes the kernel use the full sphere.
void setup_serial(
    ModulePW::PW_Basis &basis,
    const ModuleBase::Matrix3 &lattice,
    const double cutoff,
    const int distribution,
    const int nx,
    const int ny,
    const int nz)
{
    basis.initmpi(1, 0, MPI_COMM_SELF);
    basis.initgrids(10.0, lattice, nx, ny, nz);
    basis.initparameters(false, cutoff, distribution, true);
    basis.setuptransform();
    basis.collect_local_pw();
}

/// Energy, potential and stress of the same density with the half sphere of half_path and the full sphere of
/// full_path agree. The half-sphere results are taken first: the full path replaces the cached half sphere.
void expect_half_matches_full(
    ModulePW::PW_Basis &half_path,
    ModulePW::PW_Basis &full_path,
    const std::vector<double> &density,
    const std::vector<double> &core)
{
    ASSERT_EQ(half_path.nrxx, full_path.nrxx);
    ASSERT_NE(vdw::rvv10::half_sphere(half_path), nullptr);
    const VxcResult half_result = rvv10_result(half_path, {density}, core);
    const ModuleBase::matrix half_stress = rvv10_stress(half_path, {density}, core);
    ASSERT_NE(vdw::rvv10::half_sphere(half_path), nullptr);
    ASSERT_EQ(vdw::rvv10::half_sphere(full_path), nullptr);
    const VxcResult full_result = rvv10_result(full_path, {density}, core);
    const ModuleBase::matrix full_stress = rvv10_stress(full_path, {density}, core);
    expect_same_result(half_result, full_result);
    for (int a = 0; a < 3; ++a)
    {
        for (int b = 0; b < 3; ++b)
        {
            EXPECT_NEAR(half_stress(a, b), full_stress(a, b), rounding_tolerance);
        }
    }
}

/// Waves along the indices (0, 1, -5) and (0, 5, 1) with different amplitudes.
double two_wave_density(const double, const double ay, const double az)
{
    const double first = ay - 5.0 * az;
    const double second = 5.0 * ay + az;
    return 0.01 * (1.0 + 0.3 * std::cos(first) + 0.1 * std::cos(second));
}
} // namespace

TEST_F(NonlocalXCTest, FullSphereMatchesHalfSphere)
{
    // The channels are transformed on a gamma-only half sphere built from the density basis, or on the full sphere
    // of the density basis; both evaluate the same sums, so the results differ by rounding only.
    ModulePW::PW_Basis full{"cpu", "double"};
    const ModuleBase::Matrix3 lattice = oblique_lattice(1.0);
    setup_serial(full, lattice, basis_cutoff, 2, 5, 7, 9);
    const std::vector<double> density = local_grid(serial, valence_density);
    const std::vector<double> core = local_grid(serial, core_density);
    expect_half_matches_full(serial, full, density, core);
}

TEST_F(NonlocalXCTest, HalfSphereKeepsTheGVectorsOfACellUpdate)
{
    // A cell relaxation gives the density basis a new lattice but keeps its G vectors (ESolver_FP::before_scf).
    // The half sphere must keep them too. The shear moves some G vectors across the cutoff.
    const ModuleBase::Matrix3 lattice = oblique_lattice(1.0);
    const ModuleBase::Matrix3 sheared = strained_lattice(lattice, 0, 1, 0.1);
    ModulePW::PW_Basis half_path{"cpu", "double"};
    ModulePW::PW_Basis full_path{"cpu", "double"};
    setup_serial(half_path, lattice, basis_cutoff, 1, 5, 7, 9);
    setup_serial(full_path, lattice, basis_cutoff, 2, 5, 7, 9);
    const std::vector<double> density = local_grid(half_path, valence_density);
    const std::vector<double> core = local_grid(half_path, core_density);
    // the first call sets up the half sphere for the original cell
    const ModulePW::PW_Basis *original = vdw::rvv10::half_sphere(half_path);
    ASSERT_NE(original, nullptr);
    const int original_npw = original->npwtot;
    for (ModulePW::PW_Basis *basis : {&half_path, &full_path})
    {
        basis->initgrids(10.0, sheared, 5, 7, 9);
        basis->collect_local_pw();
    }
    ModulePW::PW_Basis fresh{"cpu", "double"};
    setup_serial(fresh, sheared, basis_cutoff, 1, 5, 7, 9);
    EXPECT_NE(fresh.npwtot, half_path.npwtot);
    const ModulePW::PW_Basis *updated = vdw::rvv10::half_sphere(half_path);
    ASSERT_NE(updated, nullptr);
    EXPECT_EQ(updated->npwtot, original_npw);
    expect_half_matches_full(half_path, full_path, density, core);
    // Without the half sphere of the original cell there is none for the updated basis: a new one would get the
    // G vectors of the sheared cell.
    vdw::release_rvv10_cache();
    EXPECT_EQ(vdw::rvv10::half_sphere(half_path), nullptr);
}

TEST_F(NonlocalXCTest, HalfSphereFollowsANewSetOfGVectors)
{
    // Two cells on one FFT grid and cutoff whose spheres hold as many G vectors, with equal index moments, but not
    // the same ones: 0 and +-(0, 1, -5) for |G|^2 = 4x^2 + y^2 + 4(z + 5y)^2, and 0 and +-(0, 5, 1) for
    // |G|^2 = 4x^2 + z^2 + 4(y - 5z)^2. The half sphere of the first must not be used for the second.
    const ModuleBase::Matrix3 first_reciprocal(2.0, 0.0, 0.0, 0.0, 1.0, 10.0, 0.0, 0.0, 2.0);
    const ModuleBase::Matrix3 second_reciprocal(2.0, 0.0, 0.0, 0.0, 0.0, -2.0, 0.0, 1.0, 10.0);
    const ModuleBase::Matrix3 first_lattice = first_reciprocal.Transpose().Inverse();
    const ModuleBase::Matrix3 second_lattice = second_reciprocal.Transpose().Inverse();
    const int n = 13;
    const double tpiba = ModuleBase::TWO_PI / 10.0;
    const double cutoff = 1.5 * tpiba * tpiba;
    ModulePW::PW_Basis first{"cpu", "double"};
    ModulePW::PW_Basis second{"cpu", "double"};
    ModulePW::PW_Basis second_full{"cpu", "double"};
    setup_serial(first, first_lattice, cutoff, 1, n, n, n);
    setup_serial(second, second_lattice, cutoff, 1, n, n, n);
    setup_serial(second_full, second_lattice, cutoff, 2, n, n, n);
    ASSERT_EQ(first.npwtot, 3);
    ASSERT_EQ(second.npwtot, 3);
    const std::vector<double> density = local_grid(second, two_wave_density);
    const std::vector<double> core = local_grid(second, core_density);
    ASSERT_NE(vdw::rvv10::half_sphere(first), nullptr);
    expect_half_matches_full(second, second_full, density, core);
}
} // namespace nonlocal_xc_test
