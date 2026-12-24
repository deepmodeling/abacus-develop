#ifndef RIRS_RADIAL_SHELLS_H
#define RIRS_RADIAL_SHELLS_H

#include "matrix_extent.h"
#include "source_base/constants.h"
#include "source_base/element_name.h"
#include "source_base/math_lebedev_laikov.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace rirs
{
// PySCF pyscf/data/radii.py BRAGG (JCP 41, 3199), H through Lr in angstrom.
// element_name starts at H, so omit PySCF's ghost-atom entry.
inline double bragg_bohr(const std::string& element)
{
    static const double angstrom[] = {
        0.35, 1.40, 1.45, 1.05, 0.85, 0.70, 0.65, 0.60, 0.50, 1.50,
        1.80, 1.50, 1.25, 1.10, 1.00, 1.00, 1.00, 1.80, 2.20, 1.80,
        1.60, 1.40, 1.35, 1.40, 1.40, 1.40, 1.35, 1.35, 1.35, 1.35,
        1.30, 1.25, 1.15, 1.15, 1.15, 1.90, 2.35, 2.00, 1.80, 1.55,
        1.45, 1.45, 1.35, 1.30, 1.35, 1.40, 1.60, 1.55, 1.55, 1.45,
        1.45, 1.40, 1.40, 2.10, 2.60, 2.15, 1.95, 1.85, 1.85, 1.85,
        1.85, 1.85, 1.85, 1.80, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
        1.75, 1.55, 1.45, 1.35, 1.35, 1.30, 1.35, 1.35, 1.35, 1.50,
        1.90, 1.80, 1.60, 1.90, 1.45, 2.10, 1.80, 2.15, 1.95, 1.80,
        1.80, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
        1.75, 1.75, 1.75};
    const std::vector<std::string>& symbols = ModuleBase::element_name;
    const std::vector<std::string>::const_iterator it = std::find(symbols.begin(), symbols.end(), element);
    const size_t index = it - symbols.begin();
    if (it == symbols.end() || index >= sizeof(angstrom) / sizeof(angstrom[0]))
        throw std::invalid_argument("missing RI-RS Bragg radius for " + element);
    return angstrom[index] / ModuleBase::BOHR_TO_A;
}

// Fixed reduced-radius bands. No dependence on neighbors or partition weights.
inline int angular_size(double rho, int peak)
{
    const bool fine = peak == 1202;
    if (rho < (fine ? 0.40 : 0.45)) return 110;
    if (rho < (fine ? 0.59 : 0.68)) return fine ? 434 : 302;
    if (rho < (fine ? 4.05 : 3.95)) return peak;
    if (rho < (fine ? 4.60 : 4.80)) return 434;
    return 302;
}

struct RadialShell
{
    double radius;
    double dr;
    int first;
    int count;
    const ModuleBase::Lebedev_laikov_grid* rule;
};

// The same ordered list drives direct samples and every translated site.
// Lebedev_laikov_grid owns raw arrays, so never copy a rule.
class RadialShells
{
    using Rule = ModuleBase::Lebedev_laikov_grid;
    std::map<int, std::unique_ptr<Rule>> rules;
    std::vector<RadialShell> shells;
    int total = 0;

  public:
    RadialShells(int nr, int peak, int mapping, double extent, double bragg)
    {
        for (int j = 0; j < nr; ++j)
        {
            const double u = M_PI * (j + .5) / nr;
            double r = 0.5 * extent * (1 - std::cos(u));
            double dr = 0.5 * extent * M_PI * std::sin(u) / nr;
            if (mapping == 1)
            {
                const double v = (j + .5) / nr;
                r = extent * v * v;
                dr = 2 * extent * v / nr;
            }
            const int count = bragg > 0 ? angular_size(r / bragg, peak) : peak;
            std::unique_ptr<Rule>& rule = rules[count];
            if (!rule)
            {
                rule.reset(new Rule(count));
                rule->generate_grid_points();
            }
            shells.push_back({r, dr, total, count, rule.get()});
            total = dimension(size_t(total) + count);
        }
    }

    int size() const { return total; }
    const RadialShell& operator[](int j) const { return shells[j]; }

    std::vector<double> offsets() const
    {
        std::vector<double> xyz(size_t(3) * total);
        for (const RadialShell& shell : shells)
            for (int k = 0; k < shell.count; ++k)
            {
                const ModuleBase::Vector3<double> d = shell.radius * shell.rule->get_grid_coor()[k];
                double* q = xyz.data() + size_t(3) * (shell.first + k);
                q[0] = d.x;
                q[1] = d.y;
                q[2] = d.z;
            }
        return xyz;
    }
};
}
#endif
