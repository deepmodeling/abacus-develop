#ifndef STO_DOS_QUALITY_H
#define STO_DOS_QUALITY_H

namespace ModuleIO
{
struct DosWindow
{
    double emin;
    double emax;
};

// All energies, sigma and returned endpoints use the same units.
DosWindow dos_energy_window(const double spectral_min, const double spectral_max,
                            const bool fixed_min, const bool fixed_max,
                            const double requested_min, const double requested_max,
                            const double scale, const double sigma);

// Current recurrence and BLAS interfaces use int lengths. Check once before
// allocating method-2 buffers, including real/imaginary leading dimensions.
bool dos_method2_dimensions_supported(const int order, const int basis, const int bands);
}
#endif
