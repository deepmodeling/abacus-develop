#ifndef DOS_ENERGY_GRID_H
#define DOS_ENERGY_GRID_H

#include <cstddef>

namespace ModuleIO
{
struct DosEnergyGrid
{
    double emin;
    double emax;
    double step;
    int npoints;
};

/// Preserve the existing floor((emax-emin)/step)+1 node convention.
/// Validate finite bounds/step and representability before converting to int.
DosEnergyGrid make_dos_energy_grid(double emin, double emax, double step);

/// Checked double-array extent, also representable as an MPI/BLAS int count.
int checked_dos_count(std::size_t rows, std::size_t columns);
}
#endif
