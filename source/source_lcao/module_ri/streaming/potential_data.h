#ifndef RIRS_POTENTIAL_DATA_H
#define RIRS_POTENTIAL_DATA_H

#include <vector>

namespace rirs
{
struct SitePotential;

// Each wave holds Cartesian q, then the radial harmonics and optionally
// their three derivatives. Columns store centre, l*pi/2, harmonic and site.
struct PotentialData
{
    int channels=0;
    int stride=0;
    std::vector<double> waves;
    std::vector<double> columns;
    std::vector<double> correction;
    std::vector<int> residues;
};
}
#endif
