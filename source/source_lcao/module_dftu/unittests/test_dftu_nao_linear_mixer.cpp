#include "../dftu_nao_linear_mixer.h"
#include "source_cell/unitcell.h"
#include "source_estate/occ_matrix.h"
#include "gtest/gtest.h"

#include <stdexcept>
#include <vector>

// Match the minimal UnitCell fixture used by the common occupation tests.
Magnetism::Magnetism() {}
Magnetism::~Magnetism() {}

class OnsiteOccupationLinearMixingTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
        ucell.ntype = 1;
        ucell.nat = 2;
        atoms_.resize(ucell.ntype);
        ucell.atoms = atoms_.data();
        ucell.iat2it.resize(ucell.nat);
        ucell.iat2ia.resize(ucell.nat);
        ucell.itia2iat.create(ucell.ntype, ucell.nat);
        ucell.atoms[0].na = ucell.nat;
        ucell.atoms[0].nwl = 2;
        for (int atom = 0; atom < ucell.nat; ++atom)
        {
            ucell.iat2it[atom] = 0;
            ucell.iat2ia[atom] = atom;
            ucell.itia2iat(0, atom) = atom;
        }
    }

    UnitCell ucell;
    std::vector<Atom> atoms_;
};

TEST_F(OnsiteOccupationLinearMixingTest, FirstProjectionAndIndependentAtomSpinFlags)
{
    for (const double beta : {0.25, 0.6})
    {
        OccupationMatrix occupation;
        occupation.init(ucell, {2}, 2, 1);
        std::vector<unsigned char> initialized(ucell.nat * 2, 0);
        std::vector<double> up(25, 0.2);
        std::vector<double> down(25, 0.6);
        DFTU_LCAO::mix_onsite_occ_linear(occupation, 0, 2, 0, beta, false, up);
        EXPECT_DOUBLE_EQ(up[0], 0.2);
        EXPECT_DOUBLE_EQ(occupation.get(0, 2, 0, 0, 0), 0.0); // Kernel does not commit.
        occupation.set_flat(0, 2, 0, up);
        initialized[0] = 1;
        // Initializing spin up must not damp the first spin-down projection.
        const bool down_ready = initialized[1] != 0;
        DFTU_LCAO::mix_onsite_occ_linear(occupation, 0, 2, 1, beta, down_ready, down);
        EXPECT_DOUBLE_EQ(down[0], 0.6);
        occupation.set_flat(0, 2, 1, down);
        initialized[1] = 1;

        up.assign(25, 0.8);
        down.assign(25, 0.2);
        const bool up_ready = initialized[0] != 0;
        DFTU_LCAO::mix_onsite_occ_linear(occupation, 0, 2, 0, beta, up_ready, up);
        DFTU_LCAO::mix_onsite_occ_linear(occupation, 0, 2, 1, beta, true, down);
        EXPECT_NEAR(up[0], beta * 0.8 + (1.0 - beta) * 0.2, 1e-15);
        EXPECT_NEAR(down[0], beta * 0.2 + (1.0 - beta) * 0.6, 1e-15);
        EXPECT_DOUBLE_EQ(occupation.get(0, 2, 0, 0, 0), 0.2);
        EXPECT_DOUBLE_EQ(occupation.get(0, 2, 1, 0, 0), 0.6);

        std::vector<double> other(25, 0.9);
        const bool other_ready = initialized[2] != 0;
        DFTU_LCAO::mix_onsite_occ_linear(occupation, 1, 2, 0, beta, other_ready, other);
        EXPECT_DOUBLE_EQ(other[0], 0.9);
    }
}

TEST_F(OnsiteOccupationLinearMixingTest, FileInitializedBlocksUseLiveMatrixAcrossSpinModes)
{
    for (const int spin_mode : {1, 2, 4})
    {
        const int npol = spin_mode == 4 ? 2 : 1;
        const int spins = spin_mode == 2 ? 2 : 1;
        const int size = 25 * npol * npol;
        OccupationMatrix occupation;
        occupation.init(ucell, {2}, spin_mode, npol);
        // File initialization sets flags; the occupation is not copied to a mixer.
        std::vector<unsigned char> initialized(ucell.nat * spins, 1);
        for (int spin = 0; spin < spins; ++spin)
        {
            std::vector<double> input(size, 0.4);
            occupation.set_flat(0, 2, spin, input);
            std::vector<double> output(size, 0.8);
            const bool ready = initialized[spin] != 0;
            DFTU_LCAO::mix_onsite_occ_linear(occupation, 0, 2, spin, 0.5, ready, output);
            EXPECT_NEAR(output.front(), 0.6, 1e-15);
            EXPECT_NEAR(output.back(), 0.6, 1e-15);
            EXPECT_DOUBLE_EQ(occupation.get(0, 2, spin, 0, 0), 0.4);

            // Changing the stored block changes the next mix: no hidden history exists.
            input.assign(size, 0.2);
            occupation.set_flat(0, 2, spin, input);
            output.assign(size, 0.8);
            DFTU_LCAO::mix_onsite_occ_linear(occupation, 0, 2, spin, 0.5, ready, output);
            EXPECT_NEAR(output.front(), 0.5, 1e-15);
            EXPECT_NEAR(output.back(), 0.5, 1e-15);
        }
    }
}

TEST_F(OnsiteOccupationLinearMixingTest, RejectsWrongBlockSizeWithoutMutation)
{
    OccupationMatrix occupation;
    occupation.init(ucell, {2}, 2, 1);
    const std::vector<double> input(25, 0.4);
    occupation.set_flat(0, 2, 0, input);
    for (const bool initialized : {false, true})
    {
        std::vector<double> output(24, 0.8);
        EXPECT_THROW(DFTU_LCAO::mix_onsite_occ_linear(occupation, 0, 2, 0, 0.5, initialized, output),
                     std::invalid_argument);
        EXPECT_EQ(output, std::vector<double>(24, 0.8));
        EXPECT_DOUBLE_EQ(occupation.get(0, 2, 0, 0, 0), 0.4);
    }
}
