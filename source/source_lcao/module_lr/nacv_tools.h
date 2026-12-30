/** @file nacv_tools.h
 * @brief Declare NAC result handling and state output utilities.
 */
#ifndef ABACUS_LR_NACV_TOOLS_H
#define ABACUS_LR_NACV_TOOLS_H

#include "source_base/matrix.h"
#include <iosfwd>
#include <string>
#include <vector>

namespace LR
{

/**
 * @brief One real Gamma-point auxiliary-TDA derivative-coupling pair.
 * @details Matrices are atom-major nat x 3. The raw vector differentiates the
 * spin-adapted or spin-unrestricted auxiliary TDA determinant wavefunction. The ETF
 * vector omits the antisymmetric moving-AO connection. Neither is a full
 * quadratic-response TDDFT coupling. Unresolved gaps retain their numerators
 * but do not produce divided vectors; no gap clipping is applied.
 */
struct NacvResult
{
    ModuleBase::matrix raw;
    ModuleBase::matrix etf;
    ModuleBase::matrix ao_connection;
    ModuleBase::matrix numerator_raw;
    ModuleBase::matrix numerator_etf;
    double gap_rydberg = 0.0;
    bool gap_resolved = false;
};

/**
 * @brief Check deferred surface bounds after the LR root count is resolved.
 * @param[in] pairs INPUT-validated nonnegative surface indices; zero denotes S0.
 * @param[in] nstates Actual number of solved excited states.
 * @throw std::invalid_argument If a requested root exceeds the solved window.
 * @details INPUT may leave lr_nstates nonpositive to request an automatic count.
 */
void validate_nac_surfaces(const std::vector<int> &pairs, int nstates);

/**
 * @brief Require the complete occupied/virtual orbital window for analytic NAC.
 * @param[in] occupied Number of occupied spatial orbitals in the LR window.
 * @param[in] virtuals Number of virtual spatial orbitals in the LR window.
 * @param[in] basis Number of spatial atomic orbitals and canonical MO columns.
 * @throw std::invalid_argument For empty, inconsistent or truncated windows.
 * @details Zero-padding amplitudes cannot restore omitted orbital-response terms.
 */
void validate_nac_window(int occupied, int virtuals, int basis);

/**
 * @brief Require an integer closed-shell determinant rather than fractional occupations.
 * @param[in] weights Gamma occupation weights, spin-major spin_channels by basis.
 * @param[in] occupied Number of fully occupied spatial bands in every spin channel.
 * @param[in] basis Complete spatial orbital count.
 * @param[in] spin_channels One for spin-summed weights or two for separate spins.
 * @throw std::invalid_argument For fractional, nonfinite or inconsistent weights.
 * @details Full weights are 2/spin_channels; only floating-point roundoff is allowed.
 */
void validate_nac_occupations(
    const ModuleBase::matrix &weights,
    int occupied,
    int basis,
    int spin_channels);

/**
 * @brief Require two integer occupied spin spaces for unrestricted Gamma NAC.
 * @param[in] weights Separate alpha/beta weights, two rows by basis columns.
 * @param[in] occupied Occupied alpha and beta counts, each strictly between zero and basis.
 * @param[in] basis Complete canonical MO count in each spin channel.
 * @throw std::invalid_argument For fractional, inconsistent or empty spin windows.
 * @details Each occupied spin orbital has weight one. No occupation normalization is applied.
 */
void validate_nac_occupations(const ModuleBase::matrix &weights, const std::vector<int> &occupied, int basis);

/**
 * @brief Reject unavailable ground-state or LR response kernels before analytic NAC.
 * @param[in] reference_xc Resolved KS functional name; aliases are accepted.
 * @param[in] response_xc Resolved LR kernel name; RPA denotes Hartree-only response.
 * @throw std::invalid_argument For unsupported orbital-response or LR derivatives.
 * @details A KS-recognized name is not evidence of an implemented analytic response.
 */
void validate_nac_functionals(const std::string &reference_xc, const std::string &response_xc);

/**
 * @brief Bound the resolution of a pair gap using certified eigenpair residuals.
 * @param[in] bra_energy Excitation energy in Ry; zero for the ground state.
 * @param[in] ket_energy Excitation energy in Ry.
 * @param[in] bra_residual Normalized operator residual norm in Ry; zero for S0.
 * @param[in] ket_residual Normalized operator residual norm in Ry.
 * @return Sum of residual norms and a floating-point roundoff bound, in Ry.
 * @pre Energies and nonnegative residuals come from certified LR eigenpairs.
 */
double nacv_gap_resolution(
    double bra_energy,
    double ket_energy,
    double bra_residual,
    double ket_residual);

/**
 * @brief Assemble raw/ETF numerators and divide only an electronically resolved gap.
 * @param[in,out] pair_nac Gap in Ry and AO connection in bohr^-1; owns returned matrices.
 * @param[in] force_correction Pair force in Ry/bohr,atom-major nat-by-3.
 * @param[in] resolution Nonnegative residual-based gap resolution in Ry.
 * @pre Matrices use the prepared nat-by-3 layout and a certified nonnegative resolution.
 * @details Unresolved gaps retain numerators without division. A nonfinite AO connection,
 * numerator or resolved coupling terminates the calculation via ModuleBase::WARNING_QUIT.
 */
void assemble_nacv_result(NacvResult &pair_nac, const ModuleBase::matrix &force_correction, double resolution);

/**
 * @brief Reduce the squared norms for each root and return normalized residuals in Ry.
 * @param[in,out] norm_sums Interleaved squared residual and eigenvector norms on this rank.
 * @return One global residual per eigenpair.
 */
std::vector<double> normalize_nac_residuals(std::vector<double> &norm_sums);

/**
 * @brief Log operator-reapplied LR residuals for coupling and overlap validation.
 * @param[in,out] output Running log on rank zero. Formatting is restored.
 * @param[in] rank World rank. All ranks participate in the write status check.
 * @param[in] ionic_step One-based geometry index.
 * @param[in] spin_name LR adaptation label, or updown for the unrestricted channel.
 * @param[in] energies_ry Excitation energies in Ry;one entry per residual.
 * @param[in] residuals_ry Normalized global eigenpair residual norms in Ry.
 * @details Writes energy and residual in Hartree to the existing log.
 * A write failure terminates the calculation via ModuleBase::WARNING_QUIT.
 */
void print_nac_eigenpairs(
    std::ostream &output,
    int rank,
    int ionic_step,
    const std::string &spin_name,
    const double *energies_ry,
    const std::vector<double> &residuals_ry);

/**
 * @brief Reverse a real NAC pair without changing its gap-weighted numerators.
 * @param[in,out] pair_nac Owned coupling result; raw, ETF and AO vectors change sign.
 */
void reverse_nac_pair(NacvResult &pair_nac);

/**
 * @brief Write one self-describing NAC record to an already-open output stream.
 * @param[in,out] output Running log on rank zero. Formatting is restored.
 * @param[in] rank World rank. All ranks participate in the write status check.
 * @param[in] pair_nac Couplings and resolution diagnostics for this geometry.
 * @param[in] ionic_step One-based geometry index used in user-facing output.
 * @param[in] bra_state Surface index with zero representing S0.
 * @param[in] ket_state Distinct surface index in the same spin manifold.
 * @param[in] spin_name LR adaptation label, or updown for the unrestricted channel.
 * @details Vectors are bohr^-1. Printed gaps are Hartree and printed numerators
 * are Hartree/bohr. The internal result remains in Rydberg units.
 * A write failure terminates the calculation via ModuleBase::WARNING_QUIT.
 */
void print_nac_result(
    std::ostream &output,
    int rank,
    const NacvResult &pair_nac,
    int ionic_step,
    int bra_state,
    int ket_state,
    const std::string &spin_name);
} // namespace LR

namespace LR
{
/**
 * @brief Write existing LR eigenstate files with full double precision.
 * @param[in] directory Existing output directory including its trailing separator.
 * @param[in] spin_label Spin channel in both output filenames.
 * @param[in] step_suffix Optional ionic step in both output filenames.
 * @param[in] rank Zero-based rank; energy output is restricted to rank zero.
 * @param[in] omega_ry One excitation energy per state in Ry.
 * @param[in] tda_amp State-major local TDA amplitudes.
 * @param[in] nloc Entries per state on this rank.
 * @param[in] nstates Number of states to write.
 * @param[in,out] output Borrowed running log for successful absolute-path confirmations.
 * @throw std::runtime_error On all ranks if any state output file fails.
 * @pre All ranks in the LR world domain call this collectively; rank is the world rank.
 * @details Values are unfiltered, with 17 digits after the decimal in scientific notation.
 * Output calls execute with NDEBUG as well as in assertion-enabled builds.
 */
template <typename T>
void write_nac_states(
    const std::string &directory,
    const std::string &spin_label,
    const std::string &step_suffix,
    int rank,
    const double *omega_ry,
    const T *tda_amp,
    int nloc,
    int nstates,
    std::ostream &output);
} // namespace LR

namespace LR
{
/** @brief Time a complete NACV operation, including exceptional exits. */
class NacvTimerScope
{
  public:
    /**
     * @param[in] module_label Owning class or module label, valid for this scope.
     * @param[in] function_label Enclosing function name, valid for this scope.
     */
    NacvTimerScope(const char *module_label, const char *function_label);
    ~NacvTimerScope();
    NacvTimerScope(const NacvTimerScope &) = delete;
    NacvTimerScope &operator=(const NacvTimerScope &) = delete;

  private:
    const char *const module_label_;
    const char *const function_label_;
};
} // namespace LR

#endif
