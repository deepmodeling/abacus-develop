#include "../ri_util.h"
#include "source_base/constants.h"
#include "source_cell/atom_pseudo.h"
#include "source_cell/atom_spec.h"
#include "source_cell/klist.h"
#include "source_cell/magnetism.h"
#include "source_cell/pseudo.h"
#include "source_cell/sep.h"
#include "source_cell/sep_cell.h"
#include "source_cell/unitcell.h"

#include <gtest/gtest.h>

#include <map>
#include <string>
#include <vector>

pseudo::pseudo() {}
pseudo::~pseudo() {}
Atom::Atom() {}
Atom::~Atom() {}
Atom_pseudo::Atom_pseudo() {}
Atom_pseudo::~Atom_pseudo() {}
SepPot::SepPot() {}
SepPot::~SepPot() {}
Sep_Cell::Sep_Cell() noexcept {}
Sep_Cell::~Sep_Cell() noexcept {}
UnitCell::UnitCell() {}
UnitCell::~UnitCell() {}
Magnetism::Magnetism() {}
Magnetism::~Magnetism() {}

/************************************************
 *  unit test of RI_Util::update_coulomb_param
 ***********************************************/

/**
 * - Tested functions:
 *   - RI_Util::update_coulomb_param():
 *       The revised_spencer cutoff radius Rcut is in Bohr, whatever LATTICE_CONSTANT
 *       the lattice vectors are written in.
 */

namespace
{
using CoulombParam = std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>;

/// Rcut (Bohr) that update_coulomb_param sets for revised_spencer, for a cubic cell of edge
/// `edge_in_lat0` (in units of `lat0`, in Bohr) and an n x n x n k mesh.
double revised_spencer_rcut(const double lat0, const double edge_in_lat0, const int mesh)
{
    UnitCell ucell;
    ucell.lat0 = lat0;
    ucell.a1 = ModuleBase::Vector3<double>(edge_in_lat0, 0.0, 0.0);
    ucell.a2 = ModuleBase::Vector3<double>(0.0, edge_in_lat0, 0.0);
    ucell.a3 = ModuleBase::Vector3<double>(0.0, 0.0, edge_in_lat0);
    const double edge = edge_in_lat0 * lat0;
    ucell.omega = edge * edge * edge;

    K_Vectors kv;
    kv.nmp[0] = mesh;
    kv.nmp[1] = mesh;
    kv.nmp[2] = mesh;
    const int mesh_points = mesh * mesh * mesh;
    kv.set_nkstot_nospin(mesh_points);

    const std::map<std::string, std::string> fock = {{"singularity_correction", "revised_spencer"}};
    const CoulombParam coulomb_param = {{Conv_Coulomb_Pot_K::Coulomb_Type::Fock, {fock}}};
    const CoulombParam updated = RI_Util::update_coulomb_param(coulomb_param, ucell, &kv);
    const std::string rcut = updated.at(Conv_Coulomb_Pot_K::Coulomb_Type::Fock).at(0).at("Rcut");
    return std::stod(rcut);
}
} // namespace

// The same 8 Angstrom cubic cell with a 2 x 2 x 2 k mesh, once with LATTICE_CONSTANT 1 Angstrom and
// once with LATTICE_CONSTANT 1 Bohr. Rcut is half the 16 Angstrom supercell edge in both.
TEST(RevisedSpencerCutoff, RadiusInBohrForAnyLatticeConstant)
{
    const double edge_angstrom = 8.0;
    const double edge_bohr = edge_angstrom * ModuleBase::ANGSTROM_AU;
    const double expected_rcut = edge_bohr;

    const double rcut_angstrom_lattice = revised_spencer_rcut(ModuleBase::ANGSTROM_AU, edge_angstrom, 2);
    const double rcut_bohr_lattice = revised_spencer_rcut(1.0, edge_bohr, 2);

    EXPECT_NEAR(rcut_angstrom_lattice, expected_rcut, 1.0e-10);
    EXPECT_NEAR(rcut_bohr_lattice, expected_rcut, 1.0e-10);
}
