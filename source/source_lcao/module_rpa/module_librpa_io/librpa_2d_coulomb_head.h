// Normalization of the head of the Coulomb matrix of a slab for LibRPA.
//
// In a slab periodic in the x-y plane, the Coulomb kernel
//     v(q, z) = 2 pi exp(-q |z|) / q
// diverges as 1/q at q = 0. The divergence of the head of the Coulomb matrix
// is carried by the monopole moments of the auxiliary functions and by the
// area A of the cell in the plane. The file written here holds the
// coefficient of the 1/q term, 8 pi^2 sum_I sum_n p_In^2 / A with the
// monopole moments p_In of the s auxiliary functions, and the scale
// sqrt(coefficient / (2 pi)) that relates the sheet density to the raw
// auxiliary functions. LibRPA reads both.

#ifndef LIBRPA_2D_COULOMB_HEAD_H
#define LIBRPA_2D_COULOMB_HEAD_H

#include <string>
#include <vector>

namespace RpaLriDetail
{
struct Strict2dCoulombHeadNormalization
{
    double area_parallel_bohr2 = 0.0;
    double multipole_norm_squared = 0.0;
    double raw_head_coefficient = 0.0;
    double sheet_to_raw_scale = 0.0;
};

/// area_parallel_bohr2 is the area of the cell in the periodic plane,
/// s_multipoles_by_type[T] the monopole moments of the s auxiliary functions
/// of atom type T, and atoms_per_type[T] the number of atoms of type T.
Strict2dCoulombHeadNormalization strict_2d_coulomb_head_normalization(
    double area_parallel_bohr2,
    const std::vector<std::vector<double>>& s_multipoles_by_type,
    const std::vector<int>& atoms_per_type);

/// Text of the file read by LibRPA.
std::string format_strict_2d_coulomb_head_sidecar(const Strict2dCoulombHeadNormalization& normalization);
} // namespace RpaLriDetail

#endif
