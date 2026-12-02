#ifndef STO_SPECTRAL_BOUNDS_H
#define STO_SPECTRAL_BOUNDS_H

#include <complex>
#include <functional>

/**
 * @file sto_spectral_bounds.h
 * @brief Estimate the extreme eigenvalues of the stochastic DFT Hamiltonian.
 *
 * The SDFT solver needs an interval [Emin, Emax] that contains the whole
 * spectrum of H, because the Chebyshev expansion is only valid on it: a state
 * outside gives |t| > 1, where T_n(t) = cosh(n*acosh|t|) grows exponentially.
 *
 * The previous implementation estimated both ends from the Rayleigh quotient of
 * a few random vectors.  Such a quotient concentrates at Tr(H)/N (the mean of
 * the spectrum), so the returned interval sat in the middle of the spectrum and
 * excluded every bound state.  This module replaces that probe with a Lanczos
 * iteration on H, which converges to the *extreme* Ritz values, i.e. to the ends
 * of the spectrum, and reports the residual change so the caller can see whether
 * the estimate converged.
 */

namespace ModuleIO
{

struct RangeBounds
{
    double emin = 0.0;           ///< lower bound of the spectrum [Ry]
    double emax = 0.0;           ///< upper bound of the spectrum [Ry]
    int steps = 0;               ///< number of Lanczos steps actually taken
    double emin_change = 0.0;    ///< |change of the lower Ritz value| in the last step
    double emax_change = 0.0;    ///< |change of the upper Ritz value| in the last step
    bool converged = false;      ///< the residual of both extreme Ritz pairs fell below the tolerance
    double seconds = 0.0;        ///< wall time spent in the estimator
    double ritz_min = 0.0;       ///< raw lower Ritz value (no margin), for change tracking
    double ritz_max = 0.0;       ///< raw upper Ritz value (no margin)
};

/**
 * @brief Lanczos estimate of the extreme eigenvalues of the operator `apply_H`.
 *
 * `apply_H(in, out, nbands)` must compute out = H * in for `nbands` vectors of
 * length `n` (the same convention as `StoHamiltPW::hPsi`), on the given Device.
 *
 * The iteration keeps m = nsteps Lanczos vectors with full reorthogonalisation
 * (twice, for numerical stability) and takes the smallest and largest Ritz value
 * of the tridiagonal matrix.  The returned interval is expanded by `margin` on
 * both sides: Ritz values lie *inside* the spectrum, so a Chebyshev interval
 * built directly from them would still clip the ends.
 *
 * @param apply_H   functor computing H * in
 * @param n         vector length (number of plane waves of this k point)
 * @param nsteps    maximum number of Lanczos steps (30 is usually enough)
 * @param tol       convergence tolerance on the extreme Ritz values [Ry]
 * @param margin    expansion applied to both ends of the final interval [Ry]
 * @param pool_rank rank within the distributed vector's pool; distinguishes the
 *                  reproducible random streams for both initial and restart vectors
 * @param probe_seed explicit stream identity (k point / SCF step / block); no shared RNG state
 * @param lower_only stop as soon as the *lower* end converged; used when the upper
 *                   end is already given by the analytic bound E_cut + V_max
 * @param reorth     full reorthogonalisation of the Lanczos vectors (robust, but
 *                   O(m^2) inner products).  Without it the extreme Ritz values are
 *                   still usable to pick the interval, which is the "compute first,
 *                   choose the parameters afterwards" idea of the spectrum-adaptive
 *                   KPM (T. Chen, arXiv:2308.15683); ghosts may appear in the middle
 *                   of the spectrum, but we only read the two extreme values.
 */
template <typename Device>
RangeBounds lanczos_spectral_bounds(
        const std::function<void(std::complex<double>* in, std::complex<double>* out, const int nbands)>& apply_H,
        const int n,
        const int nsteps,
        const double tol,
        const double margin,
        const int pool_rank,
        const unsigned probe_seed,
        const bool lower_only = false,
        const bool reorth = true,
        const std::complex<double>* start = nullptr,
        const int nvalid = -1);

/**
 * @brief Growth of a Chebyshev-filtered vector, used as a runtime self check.
 *
 * Applies T_m of the scaled operator (the interval [emin, emax] is mapped to
 * [-1, 1]) to `start` and returns ||T_m v|| / ||v||.  Inside the interval the
 * growth is bounded by 1, so a value larger than that (up to roundoff)
 * means that some state lies outside the interval and the caller must widen it.
 */
template <typename Device>
double chebyshev_growth_check(
        const std::function<void(std::complex<double>* in, std::complex<double>* out, const int nbands)>& apply_H,
        const int n,
        const int m,
        const double emin,
        const double emax,
        const std::complex<double>* start,
        const int nvalid = -1);

// An independent dense probe also sees directions absent from selected real
// orbitals (e.g. the first columns of nbands_sto=all). Does not touch orbital RNG.
template <typename Device>
double random_chebyshev_growth_check(
    const std::function<void(std::complex<double>*, std::complex<double>*, const int)>& apply_H,
    const int n, const int nvalid, const int order, const double emin, const double emax,
    const int pool_rank, const unsigned probe_seed);

/**
 * @brief Rigorous bounds of the nonlocal operator V_NL = sum_ij |beta_i> D_ij <beta_j|.
 *
 * For any normalised |psi>,
 *     |<psi|V_NL|psi>| <= lambda_max(|D|) * lambda_max(<beta|beta>) .
 * The exact extremes of V_NL inside the plane-wave space are the extremes of
 * M = S^{1/2} D S^{1/2}, S = <beta_i|beta_j>, an m x m problem with
 * m = number of projectors.  Together with  lambda_min(H) >= min V_eff + lambda_min(V_NL)
 * and  lambda_max(H) <= ecutwfc + max V_eff + lambda_max(V_NL)  this gives an
 * interval that is guaranteed to contain the spectrum, independently of any
 * iteration, of nche_sto and of the stochastic orbitals.
 *
 * @param vkb   projectors of the current k, local part only (nkb x lda)
 * @param deeq  D matrix, laid out as deeq[spin][atom][ih][jh]; the bounds are the
 *              union over all spins, so the result does not depend on which spin
 *              the calling iteration happens to use.
 */
struct NonlocalBounds
{
    double lo = 0.0; ///< lower bound of lambda_min(V_NL)  (<= 0)
    double hi = 0.0; ///< upper bound of lambda_max(V_NL)  (>= 0)
    bool ok = false; ///< the data were available
};

NonlocalBounds nonlocal_operator_bounds(const std::complex<double>* vkb,
                                        const int lda,
                                        const int npw,
                                        const int nkb,
                                        const double* deeq,
                                        const int nb2,
                                        const int nb3,
                                        const int nb4,
                                        const int nspin,
                                        const int ntype,
                                        const int* na,
                                        const int* nh);

} // namespace ModuleIO

#endif // STO_SPECTRAL_BOUNDS_H
