#ifndef DIRECT_2D_COULOMB_DETAIL_H
#define DIRECT_2D_COULOMB_DETAIL_H

#include "direct_2d_coulomb.h"

#include <complex>
#include <string>

namespace Direct2dCoulomb
{
namespace detail
{
double column_norm(const ModuleBase::Matrix3& matrix, int column);
std::string json_escape(const std::string& input);
std::complex<double> minus_i_to_power(int l);
double interpolate_radial(const RadialTable& radial, double k_bohr);
double associated_legendre(int l, int m, double x);
std::vector<double> real_spherical_harmonics(int lmax, const ModuleBase::Vector3<double>& direction);
/// Strict weak ordering of reciprocal lines: exact length, then exact grid index.
bool reciprocal_line_less(const ReciprocalLine2D& lhs, const ReciprocalLine2D& rhs);
} // namespace detail
} // namespace Direct2dCoulomb

#endif
