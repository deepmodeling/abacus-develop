//==========================================================
// AUTHOR : Peize Lin
// DATE : 2016-01-24
//==========================================================

#ifndef CENTER2_ORB_H
#define CENTER2_ORB_H

#include "source_base/sph_bessel_recursive.h"
#include "source_basis/module_ao/orb_atomic_lm.h"

#include <set>

class Center2_Orb
{
  public:
    class Orb11;
    class Orb21;
    class Orb22;

    //=========================================================================
    // The following functions used to be in module_ao/ORB_table_phi.h, but
    // are moved here to decouple module_ao from Center2_Orb
    //=========================================================================

    static int get_rmesh(const double& R1, const double& R2, const double dr);

    /// Number of points of the table of spherical Bessel functions that
    /// serves the radial tables of every orbital pair whose ranges add up to
    /// at most rmax.
    static int get_bessel_table_length(const double& rmax, const double& dr);

    /// A pooled Bessel table is keyed by dr * dk. Keep its actual distance
    /// step with each user, since different step sizes can share that product.
    struct RadialBesselTable
    {
        const ModuleBase::Sph_Bessel_Recursive::D2* table;
        double dr;
    };

    /// Recover the step for manually supplied tables. Origin-only products
    /// have no Bessel table and do not interpolate.
    static double radial_step(const ModuleBase::Sph_Bessel_Recursive::D2* table, const Numerical_Orbital_Lm& orbital)
    {
        return table ? table->get_dx() / orbital.getDk() : 0.0;
    }

    /// Prepare all radial points up to the largest pair cutoff, in Bohr.
    static RadialBesselTable init_Table_Spherical_Bessel(const int Lmax_used,
                                                        const double dr,
                                                        const double dk,
                                                        const int kmesh,
                                                        const double rmax);

    static void cal_ST_Phi12_R(const int& job,
                               const int& l,
                               const Numerical_Orbital_Lm& n1,
                               const Numerical_Orbital_Lm& n2,
                               const int& rmesh,
                               std::vector<double> &rs,
                               std::vector<double> &drs,
                               const ModuleBase::Sph_Bessel_Recursive::D2* psb);

    /// Evaluate the radial monopole directly at R = 0 for equal angular momenta.
    /// Both orbitals must have compatible reciprocal-space data on the same odd-sized k mesh.
    static double overlap_at_origin(const Numerical_Orbital_Lm& left, const Numerical_Orbital_Lm& right);

    // Peize Lin add 2017-10-13
    static void cal_ST_Phi12_R(const int& job,
                               const int& l,
                               const Numerical_Orbital_Lm& n1,
                               const Numerical_Orbital_Lm& n2,
                               const std::set<size_t>& radials, // only calculate ir in radials
                               std::vector<double> &rs,
                               std::vector<double> &drs,
                               const ModuleBase::Sph_Bessel_Recursive::D2* psb);
};

#endif // CENTER2_ORB_H
