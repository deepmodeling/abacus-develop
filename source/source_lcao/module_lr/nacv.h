/** @file nacv.h
 * @brief Declare the explicit borrowed inputs and ESolver entry points for analytic NAC.
 */
#ifndef ABACUS_LR_NACV_H
#define ABACUS_LR_NACV_H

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
    std::ostream &output);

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
