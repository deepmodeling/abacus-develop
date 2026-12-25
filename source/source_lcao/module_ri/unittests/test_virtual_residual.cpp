#include "../exx_lri_interface.h"
#include "../streaming/derivative.h"
#include "../streaming/virtual_residual.h"
#include <gtest/gtest.h>

namespace
{
using namespace rirs;
using namespace rirs::bands;

TEST(VirtualResidual, GammaSineAndMonopole)
{
    ResidualMesh mesh;
    mesh.side = 4;
    mesh.bands = 1;
    mesh.length = 64;
    mesh.indices = {0, 1};
    mesh.weights = {1. / 64., 2. / 64.};
    Row psi(128, 1.);
    const double sine[] = {0., 1., 0., -1.};
    for (int j = 0; j < 64; ++j) psi[64 + j] = 2. + sine[j % 4];
    Block residual = {2., Scalar(0., -1.)};
    mesh.subtract_pairs(psi, 1, residual);
    EXPECT_NEAR(0., std::abs(residual[0]), 1.e-14);
    EXPECT_NEAR(0., std::abs(residual[1]), 1.e-14);
}
}
