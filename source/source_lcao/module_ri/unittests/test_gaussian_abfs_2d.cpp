#include "../gaussian_abfs.h"

#include "source_basis/module_ao/orb_gaunt_table.h"
#include "source_base/constants.h"
#include "source_cell/unitcell.h"
#include "../singular_value.h"

#include <RI/global/Tensor.h>

#include <cmath>
#include <algorithm>
#include <complex>
#include <cstddef>
#include <array>
#include <vector>

#include <gtest/gtest.h>

namespace
{
std::complex<double> element(const RI::Tensor<std::complex<double>>& tensor,
                             const std::size_t row,
                             const std::size_t column)
{
    return (*tensor.data)[row * tensor.shape[1] + column];
}

// Square cell in the x-y plane with the length a and the height c.
void set_cell(UnitCell& cell, const double a, const double c)
{
    cell.lat0 = 1.0;
    cell.tpiba = ModuleBase::TWO_PI;
    cell.omega = a * a * c;
    cell.a1 = ModuleBase::Vector3<double>(a, 0.0, 0.0);
    cell.a2 = ModuleBase::Vector3<double>(0.0, a, 0.0);
    cell.a3 = ModuleBase::Vector3<double>(0.0, 0.0, c);
    cell.G = ModuleBase::Matrix3(1.0 / a, 0.0, 0.0, 0.0, 1.0 / a, 0.0, 0.0, 0.0, 1.0 / c);
}

ModuleBase::realArray make_gaunt(const int lmax)
{
    ORB_gaunt_table table;
    table.init_Gaunt_CH(lmax);
    table.init_Gaunt(lmax);
    return table.Gaunt_Coefficients;
}

// The periodic kernel 4 pi / G^2 of a very tall cell reproduces the kernel
// of the slab: the sum over the reciprocal vectors along z becomes the
// integral over k_z that the slab kernel evaluates analytically.
TEST(GaussianAbfs2d, SlabKernelIsTheTallCellLimitOfThePeriodicKernel)
{
    const double a = 1.0;
    const double lambda = 1.0;
    const int lmax = 2;
    const std::vector<ModuleBase::Vector3<double>> kvec_c{{1.0 / 3, 0.0, 0.0}};
    const ModuleBase::realArray gaunt = make_gaunt(lmax);

    UnitCell slab_cell;
    set_cell(slab_cell, a, 12.0);
    Gaussian_Abfs slab;
    slab.init(slab_cell, 2 * lmax + 1, kvec_c, slab_cell.G, lambda);
    UnitCell tall_cell;
    set_cell(tall_cell, a, 160.0);
    Gaussian_Abfs tall;
    tall.init(tall_cell, 2 * lmax + 1, kvec_c, tall_cell.G, lambda);

    const std::vector<ModuleBase::Vector3<double>> taus{ModuleBase::Vector3<double>(0.0, 0.0, 0.0),
                                                        ModuleBase::Vector3<double>(0.21, 0.13, 1.7),
                                                        ModuleBase::Vector3<double>(-0.4, 0.3, -2.6)};
    for (const ModuleBase::Vector3<double>& tau : taus)
    {
        const RI::Tensor<std::complex<double>> slab_vq = slab.get_vq_2d(lmax, lmax, 0, 0.0, tau, gaunt);
        const RI::Tensor<std::complex<double>> tall_vq = tall.get_Vq(lmax, lmax, 0, 0.0, tau, gaunt);
        ASSERT_EQ(slab_vq.shape.size(), 2);
        ASSERT_EQ(slab_vq.shape[0], tall_vq.shape[0]);
        ASSERT_EQ(slab_vq.shape[1], tall_vq.shape[1]);
        double reference = 0.0;
        for (std::size_t i = 0; i != slab_vq.get_shape_all(); ++i)
        {
            reference = std::max(reference, std::abs((*tall_vq.data)[i]));
        }
        ASSERT_GT(reference, 0.0);
        for (std::size_t i = 0; i != slab_vq.get_shape_all(); ++i)
        {
            EXPECT_NEAR(std::abs((*slab_vq.data)[i] - (*tall_vq.data)[i]), 0.0, 2e-6 * reference);
        }
    }
}

// Exchanging the two functions complex-conjugates the block, and the
// interaction of two s functions does not change when the separation of
// the planes changes its sign.
TEST(GaussianAbfs2d, SlabKernelIsSymmetric)
{
    const int lmax = 2;
    const std::vector<ModuleBase::Vector3<double>> kvec_c{{0.1, 0.07, 0.0}};
    const ModuleBase::realArray gaunt = make_gaunt(lmax);
    UnitCell cell;
    set_cell(cell, 3.0, 15.0);
    Gaussian_Abfs slab;
    slab.init(cell, 2 * lmax + 1, kvec_c, cell.G, 1.0);

    const RI::Tensor<std::complex<double>> same_plane
        = slab.get_vq_2d(lmax, lmax, 0, 0.0, ModuleBase::Vector3<double>(0.0, 0.0, 0.0), gaunt);
    const int nlm = (lmax + 1) * (lmax + 1);
    double scale = 0.0;
    for (std::size_t i = 0; i != same_plane.get_shape_all(); ++i)
    {
        scale = std::max(scale, std::abs((*same_plane.data)[i]));
    }
    for (int lm0 = 0; lm0 != nlm; ++lm0)
    {
        for (int lm1 = 0; lm1 != nlm; ++lm1)
        {
            // Exchanging the two functions complex-conjugates the block.
            EXPECT_NEAR(std::abs(element(same_plane, lm0, lm1) - std::conj(element(same_plane, lm1, lm0))),
                        0.0,
                        1e-12 * scale);
        }
    }

    const RI::Tensor<std::complex<double>> above
        = slab.get_vq_2d(0, 0, 0, 0.0, ModuleBase::Vector3<double>(0.0, 0.0, 0.6), gaunt);
    const RI::Tensor<std::complex<double>> below
        = slab.get_vq_2d(0, 0, 0, 0.0, ModuleBase::Vector3<double>(0.0, 0.0, -0.6), gaunt);
    EXPECT_NEAR(std::abs(element(above, 0, 0) - element(below, 0, 0)), 0.0,
                1e-12 * std::abs(element(above, 0, 0)));
}

// The sum runs over the k points of the mesh shifted by the reciprocal
// lattice vectors of the plane, without the origin.
TEST(GaussianAbfs2d, SlabMassiddaSumOverTheMesh)
{
    UnitCell cell;
    set_cell(cell, 1.0, 10.0);
    cell.G = ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.1);
    const double eta = 0.7;
    // Reciprocal vectors of 2 pi. The Gaussian exp(-eta q^2) has decayed
    // beyond sqrt(35 / eta), which covers the four nearest neighbours.
    const double q1 = ModuleBase::TWO_PI;
    const double nearest = std::exp(-eta * q1 * q1) / q1;
    EXPECT_NEAR(Singular_Value::fq_massidda_2d(cell, {1, 1, 1}, eta), 4.0 * nearest, 1e-10 * nearest);

    // On a 2 x 2 mesh the points are half-integer multiples of the
    // reciprocal vectors.
    double expected = 0.0;
    for (int i = -2; i <= 2; ++i)
    {
        for (int j = -2; j <= 2; ++j)
        {
            const double radius = 0.5 * std::sqrt(static_cast<double>(i * i + j * j));
            if (radius > 0.0 && radius * q1 <= std::sqrt(35.0 / eta))
            {
                expected += std::exp(-eta * radius * radius * q1 * q1) / (radius * q1);
            }
        }
    }
    EXPECT_NEAR(Singular_Value::fq_massidda_2d(cell, {2, 2, 1}, eta), expected, 1e-13 * expected);
}

// Oblique cell with a1 = (3, 0), a2 = (x2, 3) bohr and its dual lattice.
void set_oblique_cell(UnitCell& cell, const double x2)
{
    set_cell(cell, 1.0, 10.0);
    cell.a1 = ModuleBase::Vector3<double>(3.0, 0.0, 0.0);
    cell.a2 = ModuleBase::Vector3<double>(x2, 3.0, 0.0);
    cell.a3 = ModuleBase::Vector3<double>(0.0, 0.0, 10.0);
    cell.omega = 90.0;
    cell.G = ModuleBase::Matrix3(1.0 / 3.0, -x2 / 9.0, 0.0, 0.0, 1.0 / 3.0, 0.0, 0.0, 0.0, 0.1);
}

// Two bases of the same lattice must give the same sum. In an oblique cell
// the bound on each integer coefficient follows from the dual lattice, not
// from the length of one reciprocal vector.
TEST(GaussianAbfs2d, SlabMassiddaSumIsInvariantUnderABasisChange)
{
    UnitCell wide;
    set_oblique_cell(wide, 12.0);
    UnitCell reduced;
    set_oblique_cell(reduced, -9.0);
    const double sum_wide = Singular_Value::fq_massidda_2d(wide, {1, 1, 1}, 1.0);
    const double sum_reduced = Singular_Value::fq_massidda_2d(reduced, {1, 1, 1}, 1.0);
    EXPECT_NEAR(sum_wide, sum_reduced, 1e-11 * sum_wide);
    // The short vector b1 + 4 b2 = 2 pi / 3 lies inside the cutoff.
    EXPECT_GT(sum_wide, std::exp(-(2.0 * ModuleBase::PI / 3.0) * (2.0 * ModuleBase::PI / 3.0))
                            / (2.0 * ModuleBase::PI / 3.0));
}
} // namespace
