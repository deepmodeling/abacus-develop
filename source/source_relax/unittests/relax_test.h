#ifndef RELAX_TEST_H
#define RELAX_TEST_H

#include "source_cell/atom_spec.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_cell/unitcell.h"

#include "gtest/gtest.h"

#include <fstream>
#include <initializer_list>
#include <vector>

// Both test executables use real geometry and symmetry operations without reading a STRU.
UnitCell::UnitCell() {}
UnitCell::~UnitCell() {}
Magnetism::Magnetism() {}
Magnetism::~Magnetism() {}
Atom::Atom() {}
Atom::~Atom() {}
Atom_pseudo::Atom_pseudo() {}
Atom_pseudo::~Atom_pseudo() {}
pseudo::pseudo() {}
pseudo::~pseudo() {}
SepPot::SepPot() {}
SepPot::~SepPot() {}
Sep_Cell::Sep_Cell() noexcept {}
Sep_Cell::~Sep_Cell() noexcept {}

class RelaxTest : public testing::Test
{
  protected:
    std::vector<Atom> atoms;
    UnitCell ucell;
    std::ofstream log;
    const int saved_symmetry = ModuleSymmetry::Symmetry::symm_flag;

    void TearDown() override { ModuleSymmetry::Symmetry::symm_flag = saved_symmetry; }

    void make_cell(std::initializer_list<int> counts)
    {
        ucell.ntype = counts.size();
        atoms = std::vector<Atom>(ucell.ntype);
        ucell.atoms = atoms.data();
        ucell.lat0 = 1.0;
        ucell.omega = 1.0;
        ucell.lat_axis_free = {1, 1, 1};
        int it = 0;
        for (int na : counts)
        {
            Atom &atom = atoms[it];
            atom.na = na;
            atom.label = "Si";
            atom.mbl.assign(na, {1, 1, 1});
            atom.taud.resize(na);
            atom.tau.resize(na);
            atom.dis.resize(na);
            atom.mag.resize(na);
            atom.vel.resize(na);
            for (int ia = 0; ia < na; ++ia)
            {
                ucell.iat2it.push_back(it);
                ucell.iat2ia.push_back(ia);
            }
            ucell.nat += na;
            ++it;
        }
    }
};

#endif
