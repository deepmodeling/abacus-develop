#ifndef RVV10_KERNEL_H
#define RVV10_KERNEL_H

#include <vector>

namespace ModulePW
{
class PW_Basis;
}

namespace vdw
{

/**
 * @brief rVV10 nonlocal correlation of one density, evaluated on the plane-wave grid of pw.
 *
 * The energy is the double integral of the rVV10 kernel over the density, evaluated with the
 * Roman-Perez--Soler expansion: the density is projected on a mesh of the local variable q, each
 * projection is convolved with the tabulated kernel in reciprocal space, and the result is
 * contracted back. Collective over the pool communicator of pw; every process holds the planes of
 * its own slice and the returned energy and stress are already reduced over the pool.
 *
 * @param pw         plane-wave basis of the density grid
 * @param b          rVV10 parameter b (short-range damping), > 0
 * @param c          rVV10 parameter C (gradient dependence of the local polarizability), >= 0
 * @param rho        total density (valence plus core) on the nrxx points of this process
 * @param sigma      |grad rho|^2 on the same points
 * @param[out] dedn  dE/drho, or nullptr when only the energy and the stress are wanted
 * @param[out] dedsigma  dE/dsigma, resized by the caller
 * @param[out] stress    explicit strain derivative as 9 Cartesian components [3 * a + b], or
 *                       nullptr when it is not wanted
 * @return the nonlocal correlation energy in Hartree
 */
double rvv10_energy(
    const ModulePW::PW_Basis &pw,
    double b,
    double c,
    const std::vector<double> &rho,
    const std::vector<double> &sigma,
    std::vector<double> *dedn,
    std::vector<double> &dedsigma,
    double *stress);

/// Frees the half-sphere basis that rvv10_energy keeps between calls; the next call sets it up again.
/// Call it while FFTW is still initialised, e.g. at the end of a run.
void release_rvv10_cache();

} // namespace vdw

#endif // RVV10_KERNEL_H
