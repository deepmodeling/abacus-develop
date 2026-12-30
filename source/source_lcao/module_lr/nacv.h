/** @file nacv.h
 * @brief Declare the explicit borrowed inputs and ESolver entry points for analytic NAC.
 */
#ifndef ABACUS_LR_NACV_H
#define ABACUS_LR_NACV_H

#include "nacv_tools.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <iosfwd>
#include <string>
#include <vector>

class Parallel_Blkcyclic;
class pseudopot_cell_vl;
class Structure_Factor;
class TwoCenterBundle;
namespace ModuleBase
{
class matrix;
}
namespace ModulePW
{
class PW_Basis;
}
namespace container
{
class Tensor;
}
namespace module_dm
{
template <typename TK, typename TR>
class DensityMatrix;
}

namespace LR
{
template <typename T>
struct GradientInputs;

/**
 * @brief Immutable borrowed controls for one NAC request batch.
 * @details References remain owned by resolved INPUT for the complete ionic step.
 * No configuration is read globally; empty pairs disable NAC-specific validation.
 */
struct NacvRequest
{
    const std::vector<int> &state_pairs;
    const std::string &spin_name;
    const std::string &z_solver;
    bool local_potential;
    bool hartree_potential;
    double cg_tol;
    int cg_maxiter;
};

/**
 * @brief Borrowed electronic and force data for one geometry's NAC batch.
 * @details The TDA amplitudes retain the original LR distribution. The LR gradient
 * inputs span the full occupied and virtual orbital window. All references,
 * including the read-only ground density, outlive run_nac_requests.
 */
template <typename T>
struct NacvInputs
{
    const GradientInputs<T> &lr_grad;
    const std::vector<container::Tensor> &tda_amp;
    const std::vector<Parallel_Blkcyclic> &amp_dist;
    const std::vector<int> &nvirt; ///< Virtual-band count in each spin channel.
    int nloc;                      ///< Local TDA coefficients per root.
    const ModuleBase::matrix &omega_ry;
    const std::vector<std::vector<double>> &resid_ry;
    const module_dm::DensityMatrix<T, double> &ground_density;
    const ModuleBase::matrix &ks_occ;
    const ModulePW::PW_Basis &density_basis;
    const ModulePW::PW_Basis &smooth_basis;
    const pseudopot_cell_vl &local_potential;
    const Structure_Factor &structure_factor;
    const TwoCenterBundle &two_center;
    bool open_shell;
    const NacvRequest &request;
};

/**
 * @brief Collect and report residuals while the local LR operator is alive.
 * @param[in] hamiltonian Current distributed LR operator.
 * @param[in] tda_amp Local TDA amplitudes in state-major order.
 * @param[in] omega_ry One excitation energy per LR root in Ry.
 * @param[in] nloc Local amplitude count per root.
 * @param[in] nstates Number of solved roots.
 * @param[in] need_nac Whether to perform the diagnostic; false returns empty.
 * @param[in] ionic_step One-based geometry index.
 * @param[in] spin_name Existing spin-adaptation output label.
 * @param[in] rank Writer rank is zero.
 * @param[in,out] output Borrowed running log.
 * @return Owned global normalized residual norms in Ry.
 */
template <typename T, typename THamilt>
std::vector<double> collect_nac_eigenpairs(
    const THamilt &hamiltonian,
    const T *tda_amp,
    const double *omega_ry,
    int nloc,
    int nstates,
    bool need_nac,
    int ionic_step,
    const std::string &spin_name,
    int rank,
    std::ostream &output)
{
    if (!need_nac)
    {
        return {};
    }
    const NacvTimerScope timer("LR", "nac_eigenpair_residuals");
    const std::size_t total_size = static_cast<std::size_t>(nloc) * nstates;
    const std::size_t storage_size = std::max<std::size_t>(1, total_size);
    const T zero = T(0);
    std::vector<T> applied(storage_size, zero);
    hamiltonian.hPsi(tda_amp, applied.data(), nloc, nstates);
    std::vector<double> norm_sums(2 * static_cast<std::size_t>(nstates), 0.0);
    for (int state = 0; state < nstates; ++state)
    {
        double residual_square = 0.0;
        double norm_square = 0.0;
        for (int row = 0; row < nloc; ++row)
        {
            const std::size_t index = static_cast<std::size_t>(state) * nloc + row;
            const T response_residual = applied[index] - omega_ry[state] * tda_amp[index];
            const double residual = std::abs(response_residual);
            const double magnitude = std::abs(tda_amp[index]);
            residual_square += residual * residual;
            norm_square += magnitude * magnitude;
        }
        norm_sums[2 * state] = residual_square;
        norm_sums[2 * state + 1] = norm_square;
    }
    std::vector<double> residuals = normalize_nac_residuals(norm_sums);
    print_nac_eigenpairs(output, rank, ionic_step, spin_name, omega_ry, residuals);
    return residuals;
}

/**
 * @brief Evaluate and log a complete real-Gamma NAC batch in input pair order.
 * @param[in] nac_batch Electronic states and LR gradient inputs for this geometry.
 * @param[in] ionic_step One-based index written to the existing running log.
 * @pre Requested pairs require real Gamma orbitals and positive excitation energies.
 * @details Response operators and force geometry terms are reused within the batch.
 * Ground density remains read-only throughout the geometry.
 */
template <typename T>
void run_nac_requests(const NacvInputs<T> &nac_batch, int ionic_step);
} // namespace LR

#endif
