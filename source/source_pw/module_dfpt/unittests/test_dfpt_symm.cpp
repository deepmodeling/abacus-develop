#include "dfpt_test_tool.h"
#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_pw/module_dfpt/dfpt_symm.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <map>
#include <tuple>
#include <vector>

namespace
{
using KPoint = ModuleBase::Vector3<double>;
using Rotation = ModuleBase::Matrix3;
using KPairs = std::vector<ModuleDFPT::KQPair>;
using PairKey = std::tuple<KPoint, KPoint, int>;

struct CrystalMesh
{
    ModuleBase::Matrix3 lattice;
    std::vector<Rotation> direct_ops;
    std::vector<KPoint> k_mesh;

    // The two interfaces take Cartesian q and fractional q, respectively.
    std::vector<int> little_group(const KPoint &q_cart) const
    {
        const Rotation *rotations = direct_ops.data();
        const int nops = static_cast<int>(direct_ops.size());
        return ModuleDFPT::little_group_of_q(lattice, rotations, nops, q_cart);
    }

    KPairs pairs(const KPoint &q_frac) const
    {
        const Rotation *rotations = direct_ops.data();
        const int nops = static_cast<int>(direct_ops.size());
        return ModuleDFPT::kq_pair_reps(lattice, rotations, nops, q_frac, k_mesh);
    }
};

CrystalMesh fcc_mesh()
{
    const dfpt_test::Diamond diamond;
    const int k_side = 2;
    CrystalMesh fcc;
    fcc.lattice = diamond.lattice;
    fcc.direct_ops = dfpt_test::fcc_gmatrices();
    fcc.k_mesh = dfpt_test::gamma_mesh(k_side, k_side, k_side);
    return fcc;
}

CrystalMesh hex_mesh()
{
    // The nonsymmetric primitive basis distinguishes A^-1 from A^-T.
    const double c_over_a = 1.6;
    const int k_basal = 3;
    const int k_axial = 2;
    const int ngen = 2;
    const Rotation sixfold = dfpt_test::hex_c6();
    const Rotation mirror_xy{1, 0, 0, 0, 1, 0, 0, 0, -1};
    Rotation generators[ngen] = {sixfold, mirror_xy};
    ModuleSymmetry::Symmetry c6h;
    c6h.matrigen(generators, ngen, c6h.symop, c6h.nop);
    Rotation *const end_ops = c6h.symop + c6h.nop;
    CrystalMesh hex;
    hex.lattice = dfpt_test::hex_lattice(c_over_a);
    hex.direct_ops.assign(c6h.symop, end_ops);
    hex.k_mesh = dfpt_test::gamma_mesh(k_basal, k_basal, k_axial);
    return hex;
}

void expect_weights(const KPairs &pairs, const std::vector<int> &expected)
{
    ASSERT_EQ(pairs.size(), expected.size());
    std::vector<int> weights;
    for (const ModuleDFPT::KQPair &pair : pairs)
    {
        weights.push_back(pair.orbit_size);
    }
    std::sort(weights.rbegin(), weights.rend());
    EXPECT_EQ(weights, expected);
}

// Both conventions select representatives from the same input grid.
std::vector<PairKey> pair_keys(const KPairs &pairs)
{
    std::vector<PairKey> keys;
    for (const ModuleDFPT::KQPair &pair : pairs)
    {
        keys.emplace_back(pair.k_frac, pair.kq_frac, pair.orbit_size);
    }
    std::sort(keys.begin(), keys.end());
    return keys;
}
} // namespace

TEST(DFPTLittleGroup, GammaKeepsAllOperations)
{
    const CrystalMesh fcc = fcc_mesh();
    const KPoint gamma;
    const std::vector<int> group = fcc.little_group(gamma);
    ASSERT_EQ(fcc.direct_ops.size(), 48u);
    EXPECT_EQ(group.size(), fcc.direct_ops.size());
}

TEST(DFPTLittleGroup, LPointLittleGroupIsD3dOfTwelve)
{
    // At L the C2y image differs by (1,0,-1) in cubic 2pi/a units.
    // This integer triple is outside the reciprocal lattice of FCC.
    const CrystalMesh fcc = fcc_mesh();
    const KPoint q_cart{-ModuleBase::PI, ModuleBase::PI, ModuleBase::PI};
    const std::vector<int> group = fcc.little_group(q_cart);
    ASSERT_EQ(group.size(), 12u);
    const Rotation identity;
    bool has_identity = false;
    for (const int iop : group)
    {
        if (fcc.direct_ops.at(iop) == identity)
        {
            has_identity = true;
        }
    }
    EXPECT_TRUE(has_identity);
}

TEST(DFPTLittleGroup, XPointLittleGroupIsD4hOfSixteen)
{
    const CrystalMesh fcc = fcc_mesh();
    const KPoint q_cart(0, ModuleBase::TWO_PI, 0);
    const std::vector<int> group = fcc.little_group(q_cart);
    EXPECT_EQ(group.size(), 16u);
}

TEST(DFPTLittleGroup, GenericQKeepsIdentityAndInversionTimesTR)
{
    const CrystalMesh fcc = fcc_mesh();
    const KPoint q_cart(1.234, -0.567, 0.891);
    const std::vector<int> group = fcc.little_group(q_cart);
    ASSERT_EQ(group.size(), 2u);
    EXPECT_EQ(group.front(), 0);
    const Rotation identity;
    const Rotation inversion(-1, 0, 0, 0, -1, 0, 0, 0, -1);
    EXPECT_EQ(fcc.direct_ops.at(group[0]), identity);
    EXPECT_EQ(fcc.direct_ops.at(group[1]), inversion);
}

TEST(DFPTLittleGroup, EmptyInputIsEmptyOutput)
{
    const dfpt_test::Diamond diamond;
    const KPoint gamma;
    const int no_ops = 0;
    const std::vector<int> group = ModuleDFPT::little_group_of_q(diamond.lattice, nullptr, no_ops, gamma);
    EXPECT_TRUE(group.empty());
}

TEST(DFPTKqPairs, GammaReproducesTheStandardIbzReduction)
{
    // The full FCC mesh splits into the L and X stars and the Gamma singleton.
    const CrystalMesh fcc = fcc_mesh();
    const KPoint gamma;
    const KPairs pairs = fcc.pairs(gamma);
    expect_weights(pairs, {4, 3, 1});
    bool has_gamma = false;
    for (const ModuleDFPT::KQPair &pair : pairs)
    {
        if (pair.k_frac == gamma)
        {
            has_gamma = true;
            EXPECT_EQ(pair.orbit_size, 1);
        }
        EXPECT_DOUBLE_EQ(pair.kq_frac.x, pair.k_frac.x);
        EXPECT_DOUBLE_EQ(pair.kq_frac.y, pair.k_frac.y);
        EXPECT_DOUBLE_EQ(pair.kq_frac.z, pair.k_frac.z);
    }
    EXPECT_TRUE(has_gamma);
}

TEST(DFPTKqPairs, LPointReducesUnderTheD3dUnitaryGroup)
{
    const CrystalMesh fcc = fcc_mesh();
    const KPoint q_frac(0.5, 0, 0);
    const KPairs pairs = fcc.pairs(q_frac);
    expect_weights(pairs, {3, 3, 1, 1});
    // Adding L toggles the first fractional coordinate between 0 and 1/2.
    bool wrapped = false;
    for (const ModuleDFPT::KQPair &pair : pairs)
    {
        const double kq_x = 0.5 - pair.k_frac.x;
        EXPECT_NEAR(pair.kq_frac.x, kq_x, 1.0e-9);
        EXPECT_NEAR(pair.kq_frac.y, pair.k_frac.y, 1.0e-9);
        EXPECT_NEAR(pair.kq_frac.z, pair.k_frac.z, 1.0e-9);
        if (pair.k_frac.x == 0.5)
        {
            wrapped = true;
        }
    }
    EXPECT_TRUE(wrapped);
}

TEST(DFPTKqPairs, XPointReducesUnderTheD4hUnitaryGroup)
{
    const CrystalMesh fcc = fcc_mesh();
    const KPoint q_frac(0.5, 0.5, 0);
    const KPairs pairs = fcc.pairs(q_frac);
    expect_weights(pairs, {4, 2, 1, 1});
}

TEST(DFPTKqPairs, GenericQKeepsTheFullMesh)
{
    const CrystalMesh fcc = fcc_mesh();
    const KPoint q_frac(0.123, 0.045, 0.311);
    const KPairs pairs = fcc.pairs(q_frac);
    ASSERT_EQ(pairs.size(), fcc.k_mesh.size());
    ASSERT_EQ(pairs.size(), 8u);
    for (const ModuleDFPT::KQPair &pair : pairs)
    {
        EXPECT_EQ(pair.orbit_size, 1);
    }
}

TEST(DFPTKqPairs, EmptyInputsAreEmptyOutputs)
{
    CrystalMesh fcc = fcc_mesh();
    const KPoint gamma;
    const int no_ops = 0;
    const KPairs no_group = ModuleDFPT::kq_pair_reps(fcc.lattice, nullptr, no_ops, gamma, fcc.k_mesh);
    EXPECT_TRUE(no_group.empty());
    fcc.k_mesh.clear();
    const KPairs no_mesh = fcc.pairs(gamma);
    EXPECT_TRUE(no_mesh.empty());
}

TEST(DFPTKqPairs, HexGammaReducesUnderC6hWithWrappingOrbits)
{
    // The two-member orbits close only modulo reciprocal lattice vectors.
    const CrystalMesh hex = hex_mesh();
    const KPoint gamma;
    const KPairs pairs = hex.pairs(gamma);
    expect_weights(pairs, {6, 6, 2, 2, 1, 1});
}

TEST(DFPTKqPairs, HexKPointReducesUnderTheLittleGroup)
{
    const CrystalMesh hex = hex_mesh();
    const double third = 1.0 / 3.0;
    const KPoint q_frac(third, third, 0);
    const KPairs pairs = hex.pairs(q_frac);
    expect_weights(pairs, {3, 3, 3, 3, 1, 1, 1, 1, 1, 1});
}

TEST(DFPTKqPairs, HexMPointReducesUnderTheLittleGroup)
{
    const CrystalMesh hex = hex_mesh();
    const KPoint q_frac(0.5, 0, 0);
    const KPairs pairs = hex.pairs(q_frac);
    expect_weights(pairs, {2, 2, 2, 2, 2, 2, 2, 2, 1, 1});
}

TEST(DFPTKqPairs, ProductionConventionInputMatchesTestConvention)
{
    // Transposing a Cartesian rotation permutes the closed group. Transform
    // back through the nonorthogonal lattice before comparing the k orbits.
    CrystalMesh hex = hex_mesh();
    ASSERT_EQ(hex.direct_ops.size(), 12u);
    const KPoint gamma;
    const KPairs forward = hex.pairs(gamma);
    const ModuleBase::Matrix3 inv_lat = hex.lattice.Inverse();
    for (Rotation &rotation : hex.direct_ops)
    {
        const Rotation cart_rot = inv_lat * rotation * hex.lattice;
        rotation = hex.lattice * cart_rot.Transpose() * inv_lat;
    }
    const KPairs reverse = hex.pairs(gamma);
    const std::vector<PairKey> forward_keys = pair_keys(forward);
    const std::vector<PairKey> reverse_keys = pair_keys(reverse);
    EXPECT_EQ(reverse_keys, forward_keys);
}

TEST(DFPTLittleGroup, HexagonalLittleGroups)
{
    // At K, the six unitary operations are joined by six that map K to -K.
    const CrystalMesh hex = hex_mesh();
    const ModuleBase::Matrix3 reciprocal = hex.lattice.Inverse() * ModuleBase::TWO_PI;
    const double third = 1.0 / 3.0;
    const KPoint gamma;
    const KPoint m_frac(0.5, 0, 0);
    const KPoint k_frac(third, third, 0);
    const KPoint m_cart = reciprocal * m_frac;
    const KPoint k_cart = reciprocal * k_frac;
    const std::vector<int> gamma_group = hex.little_group(gamma);
    const std::vector<int> m_group = hex.little_group(m_cart);
    const std::vector<int> k_group = hex.little_group(k_cart);
    EXPECT_EQ(gamma_group.size(), 12u);
    EXPECT_EQ(m_group.size(), 4u);
    EXPECT_EQ(k_group.size(), 12u);
}

TEST(DFPTGammaSampling, DistinguishesTimeReversalFromSpatialReduction)
{
    typedef std::map<int, ModuleBase::Vector3<double>> KStar;
    std::vector<KStar> stars;
    const bool tr_only = ModuleDFPT::has_gamma_tr_reduction(0, 0, 27, 14, stars);
    const bool full_mesh = ModuleDFPT::has_gamma_tr_reduction(0, 0, 8, 8, stars);
    const bool explicit_full = ModuleDFPT::has_gamma_tr_reduction(0, 0, 0, 27, stars);
    EXPECT_TRUE(tr_only);
    EXPECT_FALSE(full_mesh);
    EXPECT_FALSE(explicit_full);

    stars.resize(1);
    stars[0][0] = ModuleBase::Vector3<double>(0.125, 0.25, 0.0);
    stars[0][1] = ModuleBase::Vector3<double>(-0.125, -0.25, 0.0);
    const bool c1_tr = ModuleDFPT::has_gamma_tr_reduction(1, 1, 27, 14, stars);
    const bool spatial_only = ModuleDFPT::has_gamma_tr_reduction(1, 2, 27, 14, stars);
    const bool disabled = ModuleDFPT::has_gamma_tr_reduction(-1, 1, 27, 14, stars);
    EXPECT_TRUE(c1_tr);
    EXPECT_FALSE(spatial_only);
    EXPECT_FALSE(disabled);

    stars[0].erase(1);
    stars[0][0] = ModuleBase::Vector3<double>(0.5, 0.0, 0.0);
    const bool self_inverse = ModuleDFPT::has_gamma_tr_reduction(1, 1, 1, 1, stars);
    EXPECT_FALSE(self_inverse);
}
