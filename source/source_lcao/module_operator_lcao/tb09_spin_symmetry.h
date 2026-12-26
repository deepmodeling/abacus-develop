#ifndef ABACUS_TB09_SPIN_SYMMETRY_H
#define ABACUS_TB09_SPIN_SYMMETRY_H

#include "tb09_sphere.h"
#include "tb09_spin_projectors.h"
#include <array>
#include <cstddef>
#include <vector>

class UnitCell;
namespace hamilt
{
namespace tb09
{
struct ElementData
{
    std::vector<int> l;
    std::vector<double> radii;
    std::vector<double> tau;
    std::vector<int> beta_harmonics;
    int raw_harmonics = 0;
    int nproj = 0;
    std::array<Sphere, 2> spheres;
};

struct Site
{
    int type;
    std::vector<Neighbor> neighbors;
    std::vector<double> occupation;
};

struct Tb09SiteOperation
{
    std::vector<int> target;
    std::vector<std::vector<double>> orbital;
    std::array<std::array<double, 4>, 4> spin{};
};

std::vector<Tb09SiteOperation> tb09_magnetic_operations(
    const UnitCell &cell, const std::vector<ElementData> &elements, int nspin);

void symmetrize_site_fields(
    const std::vector<Tb09SiteOperation> &group,
    const std::vector<Site> &sites,
    const std::vector<ElementData> &elements,
    const std::vector<size_t> &offsets,
    int nspin,
    std::vector<double> &field);
} // namespace tb09
} // namespace hamilt
#endif
