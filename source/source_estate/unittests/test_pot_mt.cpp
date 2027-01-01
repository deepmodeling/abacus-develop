#include "source_estate/module_pot/pot_mt.h"
#include "source_estate/module_pot/pot_pcc.h"
#include "source_estate/module_pot/mt_kernel.h"
#include "source_base/constants.h"

#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <vector>

namespace
{
using elecstate::PotMt;
using ModuleBase::Vector3;
using ModuleBase::PI;

class PotMtTest : public testing::Test
{
  protected:
    ModulePW::PW_Basis basis{"cpu", "double"};
    UnitCell cell;
    Atom atom;
    Charge charge;
    std::vector<double> rho;
    double* spin[2] = {nullptr, nullptr};

    void initialize(const ModuleBase::Matrix3& lattice, bool gamma)
    {
        cell.lat0 = 1.0;
        cell.latvec = lattice;
        cell.tpiba = ModuleBase::TWO_PI;
        basis.initgrids(cell.lat0, cell.latvec, 52, 60, 64);
        basis.initparameters(gamma, 86.0);
        basis.setuptransform();
        basis.collect_local_pw();
        cell.omega = basis.omega;
        cell.ntype = 1;
        cell.nat = 1;
        atom.na = 1;
        atom.ncpp.zv = 1.0;
        atom.mass = 1.0;
        atom.tau = {{1.3, 0.0, 0.0}};
        cell.atoms = &atom;
        rho.resize(basis.nrxx);
        spin[0] = rho.data();
        spin[1] = rho.data();
        charge.rho = spin;
        charge.nspin = 1;
    }

    double slab_energy(double shear, ModuleBase::matrix* stress)
    {
        // x -> x + shear*y at fixed fractional ion and electron coordinates.
        const double bx = 12.0 * shear;
        const ModuleBase::Matrix3 lattice(14, 0, 0, bx, 12, 0, 0, 0, 12);
        initialize(lattice, false);
        const Vector3<double> fractional(0.1, 0.3, 0.0);
        atom.tau[0] = fractional * lattice;

        // A unit ion and a 0.6-electron Gaussian sheet modulated by 1 + 0.8 cos(2 pi (u+v)).
        std::vector<std::complex<double>> density(basis.npw);
        for (int ig = 0; ig < basis.npw; ++ig)
        {
            const Vector3<double>& mode = basis.gdirect[ig];
            if (mode.x == mode.y && std::abs(mode.x) <= 1.0)
            {
                const double amplitude = mode.x == 0.0 ? 0.6 : 0.24;
                const double gz = basis.gcar[ig].z * cell.tpiba;
                const double exponent = -0.5 * gz * gz;
                density[ig] = amplitude * std::exp(exponent) / cell.omega;
            }
        }
        basis.recip2real(density.data(), rho.data());
        PotMt correction(&basis, PotMt::Dimension::slab, 2, PotMt::Density::affine);
        ModuleBase::matrix v(1, basis.nrxx);
        correction.cal_v_eff(&charge, &cell, v);
        if (stress)
        {
            correction.correct_stress(*stress);
        }
        return correction.get_energy();
    }

    void check_pair(double count)
    {
        // One electronic Gaussian at the origin and a displaced positive
        // source. Add back the periodic Gaussian energy, potential and force
        // and compare with the free-space two-Gaussian integrals.
        const double r = atom.tau[0].x;
        const double a = 0.25;
        const double b = 0.5;
        double periodic_energy = 0.0;
        double periodic_potential = 0.0;
        double periodic_force = 0.0;
        std::vector<std::complex<double>> density(basis.npw);
        for (int ig = 0; ig < basis.npw; ++ig)
        {
            const double g2 = basis.gg[ig] * cell.tpiba * cell.tpiba;
            const double gx = basis.gcar[ig].x * cell.tpiba;
            const double ne = count * std::exp(-b * g2);
            density[ig] = ne / cell.omega;
            if (g2 == 0.0)
            {
                continue;
            }
            const double f = 8.0 * PI * elecstate::mt::multiplicity(basis, ig) / (cell.omega * g2);
            const double z = std::exp(-a * g2);
            const double projection = z * std::cos(gx * r);
            periodic_energy += 0.5 * f * (z * z + ne * ne - 2.0 * ne * projection);
            periodic_potential += f * (ne - projection);
            periodic_force -= f * gx * ne * z * std::sin(gx * r);
        }
        basis.recip2real(density.data(), rho.data());
        PotMt correction(&basis, PotMt::Dimension::molecule, 2, PotMt::Density::affine);
        ModuleBase::matrix v(1, basis.nrxx);
        ModuleBase::matrix force(1, 3);
        correction.cal_v_eff(&charge, &cell, v);
        correction.add_force(cell, force);

        const double shift = 8.0 * PI * a / cell.omega;
        const double x = r / (2.0 * std::sqrt(a + b));
        const double pair = std::erf(x) / r;
        const double energy = 1.0 / std::sqrt(2.0 * PI * a) + count * count / std::sqrt(2.0 * PI * b)
                              - 2.0 * count * pair;
        const double potential = 2.0 * (count / std::sqrt(PI * b) - std::erf(r) / r);
        const double fx = 2.0 * count * (std::exp(-x * x) / std::sqrt(PI * (a + b)) - pair) / r;
        EXPECT_NEAR(correction.get_energy() + periodic_energy - shift * (1.0 - count), energy, 3.0e-6);
        EXPECT_NEAR(v(0, 0) + periodic_potential + shift, potential, 4.0e-6);
        EXPECT_NEAR(force(0, 0) + periodic_force, fx, 3.0e-6);
        EXPECT_NEAR(force(0, 1), 0.0, 1.0e-10);

        atom.tau[0].x += cell.latvec.e11;
        correction.cal_v_eff(&charge, &cell, v);
        EXPECT_NEAR(correction.get_energy() + periodic_energy - shift * (1.0 - count), energy, 3.0e-6);
    }
};

TEST_F(PotMtTest, CubicDipole)
{
    const ModuleBase::Matrix3 lattice(16, 0, 0, 0, 16, 0, 0, 0, 16);
    initialize(lattice, false);
    check_pair(1.0);
}

TEST_F(PotMtTest, ChargedRectangularGamma)
{
    const ModuleBase::Matrix3 lattice(16, 0, 0, 0, 18, 0, 0, 0, 20);
    initialize(lattice, true);
    check_pair(0.6);
}

class GaussianSheetTest : public PotMtTest, public testing::WithParamInterface<double>
{
};

TEST_P(GaussianSheetTest, ChargedPlaneReference)
{
    const double height = 5.0 * std::sqrt(3.0);
    const double length = GetParam();
    const ModuleBase::Matrix3 lattice(10, 0, 0, -5, height, 0, 0, 0, length);
    initialize(lattice, false);
    atom.ncpp.zv = 0.0;
    charge.nspin = 2;
    const double b = 0.5;
    const double area = 10.0 * height;
    double periodic_energy = 0.0;
    double periodic_potential = 0.0;
    std::vector<std::complex<double>> density(basis.npw);
    for (int ig = 0; ig < basis.npw; ++ig)
    {
        if (basis.gdirect[ig].x != 0 || basis.gdirect[ig].y != 0)
        {
            continue;
        }
        const double gz = cell.tpiba * basis.gcar[ig].z;
        const double n = std::exp(-b * gz * gz);
        density[ig] = n * 0.5 / cell.omega;
        if (gz != 0)
        {
            const double v = 8.0 * PI * n / (cell.omega * gz * gz);
            periodic_energy += 0.5 * v * n;
            periodic_potential += v;
        }
    }
    basis.recip2real(density.data(), rho.data());
    PotMt correction(&basis, PotMt::Dimension::slab, 2, PotMt::Density::affine);
    ModuleBase::matrix v(2, basis.nrxx);
    ModuleBase::matrix stress(3, 3);
    stress(2, 2) = 1.0;
    correction.cal_v_eff(&charge, &cell, v);
    correction.correct_stress(stress);
    // Integrate -2 pi |z|/A against the Gaussian and its self-convolution.
    // These isolated limits must be independent of the vacuum length.
    const double energy = -4.0 * PI / area * std::sqrt(2.0 * b / PI);
    const double potential = -8.0 * PI / area * std::sqrt(b / PI);
    EXPECT_NEAR(correction.get_energy() + periodic_energy, energy, 1.e-9);
    EXPECT_NEAR(v(0, 0) + periodic_potential, potential, 1.e-9);
    EXPECT_DOUBLE_EQ(v(0, 0), v(1, 0));
    EXPECT_NEAR(stress(0, 0) * cell.omega + periodic_energy, energy, 1.e-9);
    EXPECT_DOUBLE_EQ(stress(2, 2), 0.0);

    PotMt localized(&basis, PotMt::Dimension::slab, 2, PotMt::Density::localized);
    ModuleBase::matrix local_stress(3, 3);
    v.zero_out();
    localized.cal_v_eff(&charge, &cell, v);
    localized.correct_stress(local_stress);
    // With no ions the electron potential integral is twice the energy.
    EXPECT_NEAR(local_stress(0, 0), -stress(0, 0), 1.e-12);

    // Change only the zero mode, distributing one electron increment
    // uniformly over the grid and both spin channels.
    const double step = 1.e-4;
    double mean_potential = 0.0;
    for (int ir = 0; ir < basis.nrxx; ++ir)
    {
        mean_potential += v(0, ir) / basis.nxyz;
        rho[ir] += 0.5 * step / cell.omega;
    }
    v.zero_out();
    correction.cal_v_eff(&charge, &cell, v);
    const double plus = correction.get_energy();
    for (double& value : rho)
    {
        value -= step / cell.omega;
    }
    v.zero_out();
    correction.cal_v_eff(&charge, &cell, v);
    const double derivative = (plus - correction.get_energy()) / (2.0 * step);
    EXPECT_NEAR(derivative, mean_potential, 1.e-9);
}

INSTANTIATE_TEST_SUITE_P(Vacuum, GaussianSheetTest, testing::Values(20.0, 24.0));

TEST_F(PotMtTest, ChargedModulatedSlabShear)
{
    ModuleBase::matrix stress(3, 3);
    slab_energy(0.0, &stress);
    const double virial = stress(0, 1) * cell.omega;
    const double step = 1.e-4;
    const double plus = slab_energy(step, nullptr);
    const double minus = slab_energy(-step, nullptr);
    const double difference = (minus - plus) / (2.0 * step);
    EXPECT_GT(std::abs(difference), 1.e-6);
    EXPECT_NEAR(virial, difference, 1.e-9);
}

TEST_F(PotMtTest, SlabSymmetryPreservesSelectedAxis)
{
    const ModuleBase::Matrix3 lattice(16, 0, 0, 0, 16, 0, 0, 0, 16);
    initialize(lattice, false);
    ModuleBase::matrix v(1, basis.nrxx);
    const ModuleBase::Matrix3 rotations[] = {
        {1, 0, 0, 0, 0, -1, 0, 1, 0},
        {0, 0, 1, 0, 1, 0, -1, 0, 0},
        {0, -1, 0, 1, 0, 0, 0, 0, 1}};
    cell.symm.nrotk = 1;
    for (int axis = 0; axis < 3; ++axis)
    {
        PotMt slab(&basis, PotMt::Dimension::slab, axis, PotMt::Density::affine);
        cell.symm.gmatrix[0] = rotations[axis];
        slab.cal_v_eff(&charge, &cell, v);
        cell.symm.gmatrix[0] = rotations[(axis + 1) % 3];
        EXPECT_EXIT(slab.cal_v_eff(&charge, &cell, v), testing::ExitedWithCode(1), "");
        cell.symm.gmatrix[0] = ModuleBase::Matrix3(-1, 0, 0, 0, -1, 0, 0, 0, -1);
        cell.symm.gtrans[0][axis] = 0.5;
        EXPECT_TRUE(unitcell::slab_symmetry_valid(cell.symm, axis));
        cell.symm.gmatrix[0] = rotations[axis];
        EXPECT_FALSE(unitcell::slab_symmetry_valid(cell.symm, axis));
        cell.symm.gtrans[0][axis] = 0.0;
    }
}

TEST_F(PotMtTest, HexagonalPlaneAndAntiunitarySymmetry)
{
    const double height = 5.0 * std::sqrt(3.0);
    const ModuleBase::Matrix3 lattice(10, 0, 0, -5, height, 0, 0, 0, 20);
    initialize(lattice, false);
    cell.symm.nrotk_anti = 1;
    cell.symm.gmatrix_anti[0] = ModuleBase::Matrix3(0, 1, 0, -1, -1, 0, 0, 0, 1);
    cell.symm.ptrans = {{0.5, 0.5, 0.0}};
    EXPECT_TRUE(unitcell::slab_symmetry_valid(cell.symm, 2));
    cell.symm.ptrans[0].z = 0.5;
    EXPECT_FALSE(unitcell::slab_symmetry_valid(cell.symm, 2));
    cell.symm.ptrans.clear();
    cell.symm.gmatrix_anti[0] = ModuleBase::Matrix3(0, 0, 1, 0, 1, 0, 1, 0, 0);
    EXPECT_FALSE(unitcell::slab_symmetry_valid(cell.symm, 2));
}

TEST_F(PotMtTest, RejectInvalidCells)
{
    const ModuleBase::Matrix3 lattice(16, 0, 0, 0, 18, 0, 1, 0, 20);
    initialize(lattice, false);
    PotMt molecule(&basis, PotMt::Dimension::molecule, 2, PotMt::Density::affine);
    PotMt slab(&basis, PotMt::Dimension::slab, 2, PotMt::Density::affine);
    ModuleBase::matrix v(1, basis.nrxx);
    EXPECT_EXIT(molecule.cal_v_eff(&charge, &cell, v), testing::ExitedWithCode(1), "");
    EXPECT_EXIT(slab.cal_v_eff(&charge, &cell, v), testing::ExitedWithCode(1), "");
}

TEST(PotMtSampling, CheckOnlyOpenDirections)
{
    std::vector<std::string> components;
    std::vector<Vector3<double>> points = {{0.0, 0.0, 0.0}, {0.0, 0.25, 0.0}};
    elecstate::register_isolated(components, "mt_0d", 2, points, 1);
    elecstate::register_isolated(components, "mt_2d", 0, points, 2);
    EXPECT_EQ(components.size(), 2u);
    EXPECT_EXIT(elecstate::register_isolated(components, "mt_0d", 2, points, 2), testing::ExitedWithCode(1), "");
    EXPECT_EXIT(elecstate::register_isolated(components, "mt_2d", 1, points, 2), testing::ExitedWithCode(1), "");
}
} // namespace
