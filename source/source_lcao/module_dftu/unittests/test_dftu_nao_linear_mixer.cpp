#include "../dftu_nao_linear_mixer.h"
#include "source_cell/unitcell.h"
#include "source_estate/occ_matrix.h"
#include "gtest/gtest.h"

#include <stdexcept>
#include <vector>

// Match the minimal UnitCell fixture used by the common occupation tests.
Magnetism::Magnetism() {}
Magnetism::~Magnetism() {}

class OnsiteOccupationLinearMixerTest : public ::testing::Test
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

TEST_F(OnsiteOccupationLinearMixerTest, OnsiteOccupationHistoryIsLcaoOwnedAndIndependent)
{
    ucell.atoms[0].nwl = 2;
    for (const double beta : {0.25, 0.6})
    {
        OccupationMatrix occupation;
        occupation.init(ucell, {2}, 2, 1);
        DFTU_LCAO::OnsiteOccupationLinearMixer mixer(beta);
        std::vector<double> up(25, 0.2);
        std::vector<double> down(25, 0.6);
        mixer.update_occupation(occupation, 0, 2, 0, up);
        mixer.update_occupation(occupation, 0, 2, 1, down);
        EXPECT_DOUBLE_EQ(up[0], 0.2);
        EXPECT_DOUBLE_EQ(down[0], 0.6);
        up.assign(25, 0.8);
        down.assign(25, 0.2);
        mixer.update_occupation(occupation, 0, 2, 0, up);
        mixer.update_occupation(occupation, 0, 2, 1, down);
        EXPECT_NEAR(up[0], beta * 0.8 + (1.0 - beta) * 0.2, 1e-15);
        EXPECT_NEAR(down[0], beta * 0.2 + (1.0 - beta) * 0.6, 1e-15);
        EXPECT_DOUBLE_EQ(occupation.get(0, 2, 0, 0, 0), up[0]);
        EXPECT_DOUBLE_EQ(occupation.get(0, 2, 1, 0, 0), down[0]);
        std::vector<double> other(25, 0.9);
        mixer.update_occupation(occupation, 1, 2, 0, other);
        EXPECT_DOUBLE_EQ(other[0], 0.9);
        other.resize(24);
        EXPECT_THROW(mixer.update_occupation(occupation, 0, 2, 0, other),
                     std::invalid_argument);
    }
}

TEST_F(OnsiteOccupationLinearMixerTest, OnsiteOccupationFileSeedCoversCollinearAndSpinorBlocks)
{
    ucell.atoms[0].nwl = 2;
    for (const int spin_mode : {1, 2, 4})
    {
        const int npol = spin_mode == 4 ? 2 : 1;
        const int spins = spin_mode == 2 ? 2 : 1;
        const int size = 25 * npol * npol;
        OccupationMatrix occupation;
        occupation.init(ucell, {2}, spin_mode, npol);
        std::vector<double> input(size, 0.4);
        for (int spin = 0; spin < spins; ++spin) { occupation.set_flat(0, 2, spin, input); }
        DFTU_LCAO::OnsiteOccupationLinearMixer mixer(0.5);
        mixer.seed_save(ucell, {2}, occupation);
        for (int spin = 0; spin < spins; ++spin)
        {
            std::vector<double> output(size, 0.8);
            mixer.update_occupation(occupation, 0, 2, spin, output);
            EXPECT_NEAR(output.front(), 0.6, 1e-15);
            EXPECT_NEAR(output.back(), 0.6, 1e-15);
        }
    }
}
