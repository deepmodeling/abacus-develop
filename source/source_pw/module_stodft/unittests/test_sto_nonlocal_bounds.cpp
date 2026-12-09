#include "source_pw/module_stodft/sto_spectral_bounds.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <utility>
#include <vector>

/**
 * The rigorous bracket of the SDFT spectral interval needs the extremes of the
 * nonlocal operator V_NL = sum_ij |beta_i> D_ij <beta_j|.  These are exact
 * eigenvalues of a finite-rank operator, so they can be checked against the
 * explicit matrix - including the two conventions that are easy to get wrong
 * (the Gram matrix for a non-orthonormal beta set, and the sign of D, which
 * ABACUS stores with the UPF sign).
 */

namespace
{
// eigenvalues of S D for a 2x2 problem: (tr +- sqrt(tr^2 - 4 det)) / 2
std::pair<double, double> eigenvalues_2x2(const double s00, const double s01, const double s11,
                                          const double d00, const double d01, const double d11)
{
    const double tr = s00 * d00 + s01 * d01 + s01 * d01 + s11 * d11;
    const double det = (s00 * d00 + s01 * d01) * (s01 * d01 + s11 * d11)
                       - (s00 * d01 + s01 * d11) * (s01 * d00 + s11 * d01);
    const double disc = std::sqrt(std::max(tr * tr - 4.0 * det, 0.0));
    return {(tr - disc) / 2.0, (tr + disc) / 2.0};
}
} // namespace

TEST(StoNonlocalBounds, matches_the_explicit_matrix)
{
    // two projectors, three plane waves, non-orthonormal beta set:
    //   beta_1 = (1,0,0), beta_2 = (1,1,0)  ->  S = [[1,1],[1,2]]
    const int lda = 3;
    const int npw = 3;
    const int nkb = 2;
    std::vector<std::complex<double>> vkb(static_cast<size_t>(nkb) * lda, {0.0, 0.0});
    vkb[0 * lda + 0] = {1.0, 0.0};
    vkb[1 * lda + 0] = {1.0, 0.0};
    vkb[1 * lda + 1] = {1.0, 0.0};

    // D = diag(2, 0.5) as stored by ABACUS
    const int ntype = 1;
    const int na[1] = {1};
    const int nh[1] = {2};
    std::vector<double> deeq(static_cast<size_t>(1) * 1 * 2 * 2, 0.0);
    deeq[0] = 2.0;
    deeq[3] = 0.5;

    const ModuleIO::NonlocalBounds b = ModuleIO::nonlocal_operator_bounds(
            vkb.data(), lda, npw, nkb, deeq.data(), 1, 2, 2, 1, ntype, na, nh);

    ASSERT_TRUE(b.ok);
    const std::pair<double, double> lam = eigenvalues_2x2(1.0, 1.0, 2.0, 2.0, 0.0, 0.5);
    // V_NL = B D B^dagger: its extremes are min(lam) and max(lam), plus 0
    EXPECT_NEAR(b.lo, std::min(0.0, lam.first), 1.0e-10);
    EXPECT_NEAR(b.hi, std::max(0.0, lam.second), 1.0e-10);
    EXPECT_NEAR(lam.second, 2.6180339887498949, 1.0e-10); // golden ratio^2
}

TEST(StoNonlocalBounds, is_the_union_over_spins)
{
    const int lda = 3;
    const int npw = 3;
    const int nkb = 2;
    std::vector<std::complex<double>> vkb(static_cast<size_t>(nkb) * lda, {0.0, 0.0});
    vkb[0 * lda + 0] = {1.0, 0.0};
    vkb[1 * lda + 0] = {1.0, 0.0};
    vkb[1 * lda + 1] = {1.0, 0.0};

    const int ntype = 1;
    const int na[1] = {1};
    const int nh[1] = {2};
    const int nspin = 2;
    std::vector<double> deeq(static_cast<size_t>(nspin) * 1 * 2 * 2, 0.0);
    deeq[0] = 2.0;  // spin 0: D = diag(2, 0.5)
    deeq[3] = 0.5;
    deeq[4] = -1.0; // spin 1: D = diag(-1, -0.5)
    deeq[7] = -0.5;

    const ModuleIO::NonlocalBounds b = ModuleIO::nonlocal_operator_bounds(
            vkb.data(), lda, npw, nkb, deeq.data(), 1, 2, 2, nspin, ntype, na, nh);

    ASSERT_TRUE(b.ok);
    const std::pair<double, double> lam0 = eigenvalues_2x2(1.0, 1.0, 2.0, 2.0, 0.0, 0.5);
    const std::pair<double, double> lam1 = eigenvalues_2x2(1.0, 1.0, 2.0, -1.0, 0.0, -0.5);
    EXPECT_NEAR(b.lo, std::min({0.0, lam0.first, lam1.first}), 1.0e-10);
    EXPECT_NEAR(b.hi, std::max({0.0, lam0.second, lam1.second}), 1.0e-10);
    // the union is strictly wider than the first spin alone on the attractive side,
    // and unchanged on the other one (the second spin is the repulsive one)
    EXPECT_LT(b.lo, std::min(0.0, lam0.first) - 1.0e-6);
    EXPECT_NEAR(b.hi, std::max(0.0, lam0.second), 1.0e-10);
}

TEST(StoNonlocalBounds, complex_projectors_preserve_the_hermitian_gram_matrix)
{
    const std::complex<double> beta[] = {{1, 0}, {0, 0}, {0, 1}, {1, 0}};
    const int na[] = {1};
    const int nh[] = {2};
    for (int sign : {1, -1})
    {
        const double d[] = {double(sign), 0, 0, double(sign)};
        const ModuleIO::NonlocalBounds b = ModuleIO::nonlocal_operator_bounds(beta, 2, 2, 2, d, 1, 2, 2, 1, 1, na, nh);
        const double extreme = (3.0 + std::sqrt(5.0)) / 2.0;
        ASSERT_TRUE(b.ok);
        EXPECT_NEAR(b.lo, sign < 0 ? -extreme : 0.0, 1e-12);
        EXPECT_NEAR(b.hi, sign > 0 ? extreme : 0.0, 1e-12);
    }
}

TEST(StoNonlocalBounds, multiple_atoms_and_mixed_signs)
{
    const std::complex<double> beta[] = {{1, 0}, {0, 0}, {0, 1}, {1, 0}};
    const int na[] = {2};
    const int nh[] = {1};
    const double d[] = {2, -1, -3, 1}; // [spin][atom][1][1]
    const ModuleIO::NonlocalBounds b = ModuleIO::nonlocal_operator_bounds(beta, 2, 2, 2, d, 2, 1, 1, 2, 1, na, nh);
    ASSERT_TRUE(b.ok);
    // Spin 0 has eigenvalues +/-sqrt(2); spin 1: (-1 +/- sqrt(13))/2.
    EXPECT_NEAR(b.lo, (-1.0 - std::sqrt(13.0)) / 2.0, 1e-12);
    EXPECT_NEAR(b.hi, std::sqrt(2.0), 1e-12);
}
