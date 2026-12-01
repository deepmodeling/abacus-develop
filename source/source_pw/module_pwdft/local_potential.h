#ifndef ABACUS_PW_LOCAL_POTENTIAL_H
#define ABACUS_PW_LOCAL_POTENTIAL_H

namespace pw
{
/// Borrowed, sorted reciprocal shells. g2[i] * g2_scale is |G|² in bohr⁻².
/// starts_at_zero indicates that the first shell represents G=0 on this process.
struct ReciprocalShells
{
    int count;
    const double *g2;
    double g2_scale;
    bool starts_at_zero;
};

/// Fourier coefficients of a numerical local pseudopotential on its UPF radial mesh.
/// Writes one value in Ry per shell, including the 4π/volume normalization.
void vloc_of_g(
    int msh,
    const double *rab,
    const double *r,
    const double *vloc_at,
    double charge,
    const ReciprocalShells &shells,
    double volume,
    double *result);

/// Bare Coulomb coefficients in Ry, with the G=0 coefficient set to zero when present.
void vloc_coulomb(
    double charge,
    const ReciprocalShells &shells,
    double volume,
    double *result);
} // namespace pw

#endif
