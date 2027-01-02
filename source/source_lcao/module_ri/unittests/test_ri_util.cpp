#include "../ri_util.h"
#include "source_base/constants.h"
#include "source_base/vector3.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"

#include <gtest/gtest.h>

#include <cmath>
#include <map>
#include <string>
#include <vector>

/************************************************
 *  unit test of RI_Util::update_coulomb_param
 ***********************************************/

/**
 * - Tested functions:
 *   - RI_Util::update_coulomb_param():
 *       The revised_spencer cutoff radius Rcut is half the shortest nonzero
 *       Born-von Karman translation, in Bohr, independent of the chosen basis.
 */

namespace
{
using CoulombParam = std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>;

double revised_spencer_rcut(const UnitCell &ucell, const ModuleBase::Vector3<int> &mesh)
{
    K_Vectors kv;
    kv.nmp[0] = mesh.x;
    kv.nmp[1] = mesh.y;
    kv.nmp[2] = mesh.z;

    const std::map<std::string, std::string> fock = {{"singularity_correction", "revised_spencer"}};
    const CoulombParam coulomb_param = {{Conv_Coulomb_Pot_K::Coulomb_Type::Fock, {fock}}};
    const CoulombParam updated = RI_Util::update_coulomb_param(coulomb_param, ucell, &kv);
    const std::string rcut = updated.at(Conv_Coulomb_Pot_K::Coulomb_Type::Fock).at(0).at("Rcut");
    return std::stod(rcut);
}

/// Rcut (Bohr) that update_coulomb_param sets for revised_spencer, for an orthogonal cell with the edges
/// `edges` (in units of `lat0`, which is in Bohr) and the k mesh `mesh`.
double revised_spencer_rcut(
    const double lat0, const ModuleBase::Vector3<double> &edges, const ModuleBase::Vector3<int> &mesh)
{
    UnitCell ucell;
    ucell.lat0 = lat0;
    ucell.a1 = ModuleBase::Vector3<double>(edges.x, 0.0, 0.0);
    ucell.a2 = ModuleBase::Vector3<double>(0.0, edges.y, 0.0);
    ucell.a3 = ModuleBase::Vector3<double>(0.0, 0.0, edges.z);

    return revised_spencer_rcut(ucell, mesh);
}

/// Check Rcut for a cell with the edges `edges_angstrom`, written with LATTICE_CONSTANT 1 Angstrom and with
/// LATTICE_CONSTANT 1 Bohr.
void expect_rcut(
    const ModuleBase::Vector3<double> &edges_angstrom, const ModuleBase::Vector3<int> &mesh,
    const double expected_angstrom)
{
    const ModuleBase::Vector3<double> edges_bohr = edges_angstrom * ModuleBase::ANGSTROM_AU;
    const double expected_bohr = expected_angstrom * ModuleBase::ANGSTROM_AU;
    const double rcut_angstrom_lattice = revised_spencer_rcut(ModuleBase::ANGSTROM_AU, edges_angstrom, mesh);
    const double rcut_bohr_lattice = revised_spencer_rcut(1.0, edges_bohr, mesh);
    EXPECT_NEAR(rcut_angstrom_lattice, expected_bohr, 1.0e-10);
    EXPECT_NEAR(rcut_bohr_lattice, expected_bohr, 1.0e-10);
}
} // namespace

TEST(RevisedSpencerCutoff, RadiusInBohrForAnyLatticeConstant)
{
    const ModuleBase::Vector3<double> cubic_edges(8.0, 8.0, 8.0);
    const ModuleBase::Vector3<int> mesh(2, 2, 2);
    expect_rcut(cubic_edges, mesh, 8.0);
}

// Cell edges 4, 5 and 9 Angstrom. The k mesh decides which supercell edge is the shortest.
TEST(RevisedSpencerCutoff, HalfTheShortestOrthogonalSupercellEdge)
{
    const ModuleBase::Vector3<double> edges(4.0, 5.0, 9.0);
    const ModuleBase::Vector3<int> first_edge_shortest(1, 3, 2);  // supercell 4 x 15 x 18 Angstrom
    const ModuleBase::Vector3<int> second_edge_shortest(4, 1, 2); // supercell 16 x 5 x 18 Angstrom
    const ModuleBase::Vector3<int> third_edge_shortest(4, 3, 1);  // supercell 16 x 15 x 9 Angstrom
    expect_rcut(edges, first_edge_shortest, 2.0);
    expect_rcut(edges, second_edge_shortest, 2.5);
    expect_rcut(edges, third_edge_shortest, 4.5);
}

// The cut_skew lattice in test_smooth_cut_coulomb.cpp and an equivalent basis.
TEST(RevisedSpencerCutoff, InvariantUnderSupercellBasisChange)
{
    UnitCell ucell;
    ucell.lat0 = 1.0;
    ucell.a1 = ModuleBase::Vector3<double>(10.0, 0.0, 0.0);
    ucell.a2 = ModuleBase::Vector3<double>(9.9, 0.1, 0.0);
    ucell.a3 = ModuleBase::Vector3<double>(0.0, 0.0, 5.0);
    const ModuleBase::Vector3<int> mesh(1, 1, 1);
    const double expected = 0.5 * std::sqrt(0.02);
    const double skew = revised_spencer_rcut(ucell, mesh);
    ucell.a2 = ucell.a2 - ucell.a1;
    const double equivalent = revised_spencer_rcut(ucell, mesh);
    EXPECT_NEAR(skew, expected, 1.0e-12);
    EXPECT_NEAR(equivalent, expected, 1.0e-12);
}

TEST(RevisedSpencerCutoff, ScalesBeforeFindingShortestTranslation)
{
    // BvK rows in Bohr are (4,0,0), (8,1,0), (0,0,6).
    // The shortest translation is A2 - 2 A1, outside the [-1,1]^3 coefficient box.
    UnitCell ucell;
    ucell.lat0 = 2.0;
    ucell.a1 = ModuleBase::Vector3<double>(2.0, 0.0, 0.0);
    ucell.a2 = ModuleBase::Vector3<double>(2.0, 0.25, 0.0);
    ucell.a3 = ModuleBase::Vector3<double>(0.0, 0.0, 1.0);
    const ModuleBase::Vector3<int> mesh(1, 2, 3);
    const double radius = revised_spencer_rcut(ucell, mesh);
    EXPECT_DOUBLE_EQ(radius, 0.5);
}

TEST(SpencerCutoff, PreservesEqualVolumeSphere)
{
    UnitCell ucell;
    ucell.omega = 5.0;
    K_Vectors kv;
    kv.set_nkstot_nospin(6);
    const std::map<std::string, std::string> fock = {{"singularity_correction", "spencer"}};
    const CoulombParam coulomb_param = {{Conv_Coulomb_Pot_K::Coulomb_Type::Fock, {fock}}};
    const CoulombParam updated = RI_Util::update_coulomb_param(coulomb_param, ucell, &kv);
    const std::string rcut = updated.at(Conv_Coulomb_Pot_K::Coulomb_Type::Fock).at(0).at("Rcut");
    const double radius = std::stod(rcut);
    const double sphere_volume = 4.0 * ModuleBase::PI * radius * radius * radius / 3.0;
    EXPECT_NEAR(sphere_volume, 30.0, 1.0e-12);
}
