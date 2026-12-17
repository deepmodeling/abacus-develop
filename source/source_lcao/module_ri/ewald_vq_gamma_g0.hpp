#ifndef EWALD_VQ_GAMMA_G0_HPP
#define EWALD_VQ_GAMMA_G0_HPP

// Members of Ewald_Vq that apply the correction of the Gamma-point block of
// the Ewald sums. The formulas are in ewald_gamma_g0.h. The definitions are
// included at the end of ewald_vq.hpp.

#include "ewald_gamma_g0.h"

#include <cmath>
#include <limits>

template<typename Tdata>
void Ewald_Vq<Tdata>::apply_gamma_g0_correction(const UnitCell& ucell,
                                                 const int it0,
                                                 const int it1,
                                                 const int ik,
                                                 RI::Tensor<std::complex<double>>& data) const
{
    const double alpha = EwaldVqDetail::fock_alpha_sum(this->coulomb_param);
    if (this->kvec_c.at(static_cast<std::size_t>(ik)).norm() >= 1e-10
        || std::abs(alpha) <= std::numeric_limits<double>::epsilon())
    {
        return;
    }
    data += EwaldVqDetail::gamma_g0_correction(ucell.omega,
                                               alpha,
                                               this->multipole.at(it0),
                                               this->s_second_moment.at(it0),
                                               this->index_abfs.at(it0),
                                               this->multipole.at(it1),
                                               this->s_second_moment.at(it1),
                                               this->index_abfs.at(it1));
}

template<typename Tdata>
void Ewald_Vq<Tdata>::apply_gamma_g0_correction(const UnitCell&,
                                                 const int,
                                                 const int,
                                                 const int,
                                                 std::array<RI::Tensor<std::complex<double>>, Ndim>&) const
{
    // The terms do not depend on the distance between the atoms, so their
    // derivative vanishes.
}

#endif
