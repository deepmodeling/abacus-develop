#ifndef MATH_SPHBES_H
#define MATH_SPHBES_H

#include <functional>

//========================================================
// Spherical Bessel functions, mohan 2021-05-06
//========================================================
namespace ModuleBase
{

class Sphbes
{
  public:
    Sphbes();
    ~Sphbes();

    /**
     * @brief return num eigenvalues of spherical bessel function
     *
     * @param num [in] the number of eigenvalues
     * @param l [in] angular number
     * @param epsilon [in] the accuracy
     * @param eigenvalue [out] the calculated eigenvalues
     * @param rcut [in] the cutoff the radial function
     */
    static void Spherical_Bessel_Roots(
        const int &num,
        const int &l,
        const double &epsilon,
        double *eigenvalue,
        const double &rcut);

    //! spherical Bessel function of the first kind
    /*!
     *  This function computes j_l(x) by series expansion for x < l
     *  and by ascending recurrence for x >= l.
     *                                                              */
    static double sphbesj(
        const int l,   //!< [in] order, l >= 0
        const double x //!< [in] argument, x >= 0
    );

    //! derivative j_l'(x) with respect to x
    static double dsphbesj(
        const int l,   //!< [in] order, l >= 0
        const double x //!< [in] argument, x >= 0
    );

    //! computes the values of l-th order spherical Bessel function at q*r[ir]
    static void sphbesj(
        const int n,           //!< [in] number of r grid points
        const double *const r, //!< [in] radial grid, r[ir] >= 0
        const double q,        //!< [in] radial wave number, q >= 0
        const int l,           //!< [in] order of the spherical Bessel function, l >= 0
        double *const jl       //!< [out] results
    );

    //! computes j_l'(x) at x = q*r[ir]; multiply by q for d/dr or by r[ir] for d/dq
    static void dsphbesj(
        const int n,           //!< [in] number of r grid points
        const double *const r, //!< [in] radial grid, r[ir] >= 0
        const double q,        //!< [in] radial wave number, q >= 0
        const int l,           //!< [in] order of the spherical Bessel function, l >= 0
        double *const djl      //!< [out] results
    );

    /**
     * @brief Zeros of spherical Bessel functions.
     *
     * This function computes the first n positive zeros of the l-th order
     * spherical Bessel function of the first kind.
     *
     * @param[in]   l           (maximum) order of the spherical Bessel function
     * @param[in]   n           number of zeros to be computed (for each j_l if return_all is true)
     * @param[out]  zeros       on exit, contains the positive zeros.
     * @param[in]   return_all  if true, return all zeros from j_0 to j_l such that zeros[l*n+i]
     *                          is the i-th zero of j_l. If false, return only the first n zeros of j_l.
     *
     * @note The size of array "zeros" must be at least (l+1)*n if return_all is true, and n otherwise.
     */
    static void sphbes_zeros(
        const int l,
        const int n,
        double *const zeros,
        bool return_all = false);

  private:
    // utility functions for sphbesj
    static double _sphbesj_ascending_recurrence(int l, double x);
    static double _sphbesj_series(int l, double x);

    // Regula falsi with Illinois anti-stalling variation
    static double illinois(
        std::function<double(double)> func,
        double x0,
        double x1,
        const double tol = 1e-12,
        const int max_iter = 50);
};

} // namespace ModuleBase

#endif
