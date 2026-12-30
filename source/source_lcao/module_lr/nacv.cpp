/** @file nacv.cpp
 * @brief Evaluate geometry-local NAC batches with reusable response and force operators.
 */
#include "nacv.h"
#include "cal_edm.h"
#include "gradient_inputs.h"
#include "hamilt_casida.h"
#include "hamilt_ulr.h"
#include "lr_amp.h"
#include "lr_force.h"
#include "nacv_ao.h"
#include "nacv_response.h"
#include "nacv_tools.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "window_response.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
/**
 * @brief Solve the GS A+B adjoint for a reference-to-excited auxiliary NAC.
 * @param[in] lr_grad LR gradient orbitals, kernels and parallel layouts.
 * @param[in] ket Local TDA excitation amplitudes in the full response window.
 * @param[in] energy Positive ket excitation energy in Ry.
 * @param[in,out] context Geometry-local orbital-response operators and direct factors.
 * @param[in] open_shell True for the concatenated alpha/beta orbital response.
 * @return Owned dimensionless local adjoint tensor of shape 1-by-lr_grad.nloc.
 * @details The RHS is energy*ket for unrestricted spin orbitals and
 * sqrt(2)*energy*ket for a closed-shell singlet, in Ry. The existing
 * response solver checks its residual before the contraction uses the result.
 */
ct::Tensor ground_adjoint(
    const LR::GradientInputs<double> &lr_grad,
    const double *ket,
    double energy,
    bool open_shell,
    LR::NacvResponse &context)
{
    const int ld = lr_grad.nloc;
    ct::Tensor rhs = LR_Util::newTensor<double>({1, ld});
    ct::Tensor solution = LR_Util::newTensor<double>({1, ld});
    double scale = std::sqrt(2.0) * energy;
    if (open_shell)
    {
        scale = energy;
    }
    for (int index = 0; index < ld; ++index)
    {
        rhs.data<double>()[index] = scale * ket[index];
    }
    context.solve(rhs.data<double>(), solution.data<double>(), 1);
    return solution;
}

} // namespace

namespace LR
{
/**
 * @brief Evaluate a real-Gamma auxiliary-TDA analytic derivative coupling.
 * @param[in] lr_grad Explicit ground-state geometry, orbital layouts, kernel and log.
 * @param[in,out] force_terms Existing analytic force contractions for this geometry.
 * @param[in] ground_density Ground density in the force convention, two channels for unrestricted orbitals.
 * @param[in] spin_channel Closed-shell adaptation index, or zero for the concatenated up/down channel.
 * @param[in] bra_ground True for S0-to-excited coupling; otherwise an excited pair.
 * @param[in] bra Local widened bra amplitudes; ignored for S0. May be null only
 * when bra_ground or lr_grad.nloc is zero.
 * @param[in] ket Local widened ket amplitudes in the same canonical MO gauge.
 * @param[in] bra_energy_ry Excitation energy of the bra, zero for S0, in Rydberg.
 * @param[in] ket_energy_ry Positive ket excitation energy in Rydberg.
 * @param[in] gap_resolution_ry Nonnegative eigenpair-resolution bound in Rydberg.
 * @param[in,out] z_resp Geometry-local response operators and direct factors.
 * @pre The geometry-local NAC entry has validated the reference and selected roots.
 * @return Owned raw/ETF vectors in bohr^-1, numerators in Ry/bohr and diagnostics.
 * @details Implements direct differentiation of the auxiliary determinant expansion
 * (Ou et al., JCP 141, 024114, 2014). EE uses common-average-energy quadratic
 * polarization and a separate antisymmetric AO connection; GE uses the GS A+B
 * adjoint plus its symmetric overlap correction. Independent overlap-FD validation
 * is required before treating a newly supported functional as production-ready.
 */
NacvResult evaluate_aux_tda_nac(
    const GradientInputs<double> &lr_grad,
    LR_Force<double> &force_terms,
    const module_dm::DensityMatrix<double, double> &ground_density,
    int spin_channel,
    bool bra_ground,
    const double *bra,
    const double *ket,
    double bra_energy_ry,
    double ket_energy_ry,
    double gap_resolution_ry,
    NacvResponse &z_resp)
{
    const NacvTimerScope timer("LR", "evaluate_aux_tda_nac");
    NacvResult pair_nac;
    pair_nac.gap_rydberg = ket_energy_ry - bra_energy_ry;
    pair_nac.raw.create(lr_grad.ucell.nat, 3);
    pair_nac.etf.create(lr_grad.ucell.nat, 3);
    pair_nac.ao_connection.create(lr_grad.ucell.nat, 3);
    pair_nac.numerator_raw.create(lr_grad.ucell.nat, 3);
    pair_nac.numerator_etf.create(lr_grad.ucell.nat, 3);
    const bool open_shell = lr_grad.spin_types.size() == 1 && lr_grad.spin_types[0] == "updown";
    if (bra_ground && !open_shell && lr_grad.spin_types[spin_channel] == "triplet")
    {
        pair_nac.gap_resolved = std::abs(pair_nac.gap_rydberg) > gap_resolution_ry;
        return pair_nac;
    }
    // NACV requires the complete orbital window, so there is no excluded-space correction.
    const WindowResponse<double> full_window{};
    const bool emit_state_forces = false;
    ModuleBase::matrix pair_force(lr_grad.ucell.nat, 3);
    const ct::Tensor density = nac_density_ao(lr_grad, bra_ground, open_shell, bra, ket, spin_channel);
    if (bra_ground)
    {
        const ct::Tensor response = ground_adjoint(lr_grad, ket, ket_energy_ry, open_shell, z_resp);
        force_terms.prepare_force_batch(ground_density);
        ct::Tensor zero_amplitudes = LR_Util::newTensor<double>({1, lr_grad.nloc});
        zero_amplitudes.zero();
        const std::vector<double> energy{ket_energy_ry};
        const bool include_transition_terms = lr_grad.test_force;
        std::vector<ModuleBase::matrix> linear_force;
        if (open_shell)
        {
            linear_force = evaluate_open_shell_force(
                lr_grad, force_terms, ground_density, zero_amplitudes, response, energy, 0, full_window,
                emit_state_forces, include_transition_terms);
        }
        else
        {
            linear_force = evaluate_closed_shell_force(
                lr_grad, force_terms, ground_density, zero_amplitudes, response, energy, 0, spin_channel, full_window,
                emit_state_forces, include_transition_terms);
        }
        pair_force = linear_force[0];
        ct::Tensor correction =
            LR_Util::newTensor<double>({lr_grad.pmat.para_2d().ncloc(), lr_grad.pmat.para_2d().nrloc()});
        const double correction_scale = 0.5 * ket_energy_ry;
        for (std::int64_t index = 0; index < lr_grad.pmat.para_2d().size(); ++index)
        {
            correction.data<double>()[index] = correction_scale * density.data<double>()[index];
        }
        const module_dm::DensityMatrix<double, double> edm = sparse_density(lr_grad, correction, true);
        pair_force += force_terms.cal_force_overlap_edm(edm);
    }
    else
    {
        ct::Tensor combinations = LR_Util::newTensor<double>({2, lr_grad.nloc});
        const double inverse_sqrt_two = 1.0 / std::sqrt(2.0);
        for (int index = 0; index < lr_grad.nloc; ++index)
        {
            combinations.data<double>()[index] = (bra[index] + ket[index]) * inverse_sqrt_two;
            combinations.data<double>()[lr_grad.nloc + index] = (bra[index] - ket[index]) * inverse_sqrt_two;
        }
        ct::Tensor response = LR_Util::newTensor<double>({2, lr_grad.nloc});
        z_resp.solve_polarized(combinations.data<double>(), response.data<double>());
        force_terms.prepare_force_batch(ground_density);
        // Both polarized amplitudes have the same Rayleigh quotient. Using it in
        // both forces gives the symmetric metric term at the mean energy.
        // The negative force half-difference yields the ETF numerator; the AO connection is added separately.
        const double mean_energy = 0.5 * (bra_energy_ry + ket_energy_ry);
        const std::vector<double> pol_omega{mean_energy, mean_energy};
        const bool include_transition_terms = true;
        std::vector<ModuleBase::matrix> forces;
        if (open_shell)
        {
            forces = evaluate_open_shell_force(
                lr_grad, force_terms, ground_density, combinations, response, pol_omega, 0, full_window,
                emit_state_forces, include_transition_terms);
        }
        else
        {
            forces = evaluate_closed_shell_force(
                lr_grad, force_terms, ground_density, combinations, response, pol_omega, 0, spin_channel, full_window,
                emit_state_forces, include_transition_terms);
        }
        pair_force = (forces[0] - forces[1]) * 0.5;
    }
    const std::vector<hamilt::HContainer<double>> &overlap_derivatives = force_terms.batch_overlap_derivatives();
    pair_nac.ao_connection = antisymmetric_ao_connection(lr_grad, density, overlap_derivatives);
    assemble_nacv_result(pair_nac, pair_force, gap_resolution_ry);
    return pair_nac;
}

namespace
{
/**
 * @brief Reapply the LR operator and measure global eigenpair residual norms.
 * @param[in] hamiltonian Distributed operator for the current geometry.
 * @param[in] tda_amp State-major local eigenvectors.
 * @param[in] omega_ry One excitation energy per LR root in Ry.
 * @param[in] nloc Local entries per root, possibly zero on empty ranks.
 * @param[in] nstates Number of solved roots.
 * @return One global normalized Euclidean residual per root in Ry.
 */
template <typename T, typename THamilt>
std::vector<double> nac_eigenpair_residuals(
    const THamilt &hamiltonian,
    const T *tda_amp,
    const double *omega_ry,
    int nloc,
    int nstates)
{
    const NacvTimerScope timer("LR", "nac_eigenpair_residuals");
    const std::size_t total_size = static_cast<std::size_t>(nloc) * nstates;
    const std::size_t storage_size = std::max<std::size_t>(1, total_size);
    const T zero = T(0);
    std::vector<T> applied(storage_size, zero);
    hamiltonian.hPsi(tda_amp, applied.data(), nloc, nstates);
    std::vector<double> residuals(nstates);
    const int reduction_count = 2 * nstates;
    std::vector<double> norm_sums(static_cast<std::size_t>(std::max(1, reduction_count)), 0.0);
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
    if (reduction_count > 0)
    {
        Parallel_Reduce::reduce_all(norm_sums.data(), reduction_count);
    }
    for (int state = 0; state < nstates; ++state)
    {
        const double residual_square = norm_sums[2 * state];
        const double norm_square = norm_sums[2 * state + 1];
        if (!std::isfinite(residual_square) || !std::isfinite(norm_square) || norm_square <= 0.0)
        {
            ModuleBase::WARNING_QUIT("LR::nac_eigenpair_residuals", "Invalid LR eigenpair residual for analytic NAC");
        }
        const double normalized_square = residual_square / norm_square;
        residuals[state] = std::sqrt(normalized_square);
    }
    return residuals;
}

/**
 * @brief Widen one root using the existing shared amplitude-distribution helper.
 * @param[in] nac_batch Borrowed original and response-window distributions.
 * @param[in] channel Spin adaptation index.
 * @param[in] state Zero-based root index.
 * @return Owned response-window amplitude row in the original orbital gauge.
 */
ct::Tensor pad_nac_state(const NacvInputs<double> &nac_batch, int channel, int state)
{
    const GradientInputs<double> &lr_grad = nac_batch.lr_grad;
    return pad_amplitudes<double>(
        nac_batch.tda_amp, nac_batch.open_shell, nac_batch.amp_dist, lr_grad.px, lr_grad.nocc, nac_batch.nvirt,
        lr_grad.nk, nac_batch.nloc, lr_grad.nloc, channel, state, 1);
}

/**
 * @brief Preserve the existing single-pair preparation and force contractions.
 * @param[in] nac_batch Electronic states and gradient inputs for this geometry.
 * @param[in] bra_state Surface index; zero denotes the ground reference.
 * @param[in] ket_state Distinct surface index inside the solved window.
 * @param[in] spin_channel Adaptation index, or zero for unrestricted LR.
 * @param[in,out] force_terms Analytic force terms shared by all requested pairs.
 * @param[in,out] z_resp Cached LR response operators and factorizations.
 * @return Owned raw/ETF vectors in bohr^-1 and numerators in Ry/bohr.
 */
NacvResult evaluate_nac_pair(
    const NacvInputs<double> &nac_batch,
    int bra_state,
    int ket_state,
    int spin_channel,
    LR_Force<double> &force_terms,
    NacvResponse &z_resp)
{
    const bool reverse = bra_state > ket_state;
    const int lower = std::min(bra_state, ket_state);
    const int upper = std::max(bra_state, ket_state);
    const bool ground_bra = lower == 0;
    const std::vector<double> &residuals = nac_batch.resid_ry.at(spin_channel);
    const int ket_index = upper - 1;
    const ct::Tensor ket = pad_nac_state(nac_batch, spin_channel, ket_index);
    ct::Tensor bra;
    const double *bra_pointer = nullptr;
    double bra_energy = 0.0;
    double bra_residual = 0.0;
    if (!ground_bra)
    {
        const int bra_index = lower - 1;
        bra = pad_nac_state(nac_batch, spin_channel, bra_index);
        bra_pointer = bra.data<double>();
        bra_energy = nac_batch.omega_ry(spin_channel, bra_index);
        bra_residual = residuals.at(bra_index);
    }
    const double ket_energy = nac_batch.omega_ry(spin_channel, ket_index);
    const double gap_resolution =
        LR::nacv_gap_resolution(bra_energy, ket_energy, bra_residual, residuals.at(ket_index));
    const LR::GradientInputs<double> &lr_grad = nac_batch.lr_grad;
    const module_dm::DensityMatrix<double, double> &ground_density = nac_batch.ground_density;
    LR::NacvResult pair_nac = LR::evaluate_aux_tda_nac(
        lr_grad, force_terms, ground_density, spin_channel, ground_bra, bra_pointer, ket.data<double>(), bra_energy,
        ket_energy, gap_resolution, z_resp);
    if (reverse)
    {
        LR::reverse_nac_pair(pair_nac);
    }
    return pair_nac;
}

/**
 * @brief Validate the computed reference once at the NAC batch boundary.
 * @param[in] nac_batch Borrowed, solver-owned geometry and converged LR states.
 * @details INPUT checked mode flags, pair structure and CG controls. The upper
 * surface bound is deferred until the solver resolves its root count.
 * Occupations, complete orbital windows and positive requested excitation
 * energies can only be checked after the actual KS/LR reference is available.
 */
void validate_nac_data(const NacvInputs<double> &nac_batch)
{
    const GradientInputs<double> &lr_grad = nac_batch.lr_grad;
    const NacvRequest &request = nac_batch.request;
    const int channel = request.spin_name == "triplet" ? 1 : 0;
    validate_nac_surfaces(request.state_pairs, nac_batch.omega_ry.nc);
    if (nac_batch.open_shell)
    {
        if (request.spin_name != "updown")
        {
            throw std::invalid_argument("Unrestricted analytic NAC requires lr_nac_spin=updown");
        }
        for (int spin = 0; spin < 2; ++spin)
        {
            validate_nac_window(lr_grad.nocc[spin], nac_batch.nvirt[spin], lr_grad.nbasis);
        }
        validate_nac_occupations(nac_batch.ks_occ, lr_grad.nocc, lr_grad.nbasis);
    }
    else
    {
        if (request.spin_name == "updown" || lr_grad.ucell.magnet.abs_mag > 1e-6)
        {
            throw std::invalid_argument("Spin-adapted analytic NAC requires a closed-shell reference");
        }
        validate_nac_window(lr_grad.nocc[channel], nac_batch.nvirt[channel], lr_grad.nbasis);
        validate_nac_occupations(nac_batch.ks_occ, lr_grad.nocc[channel], lr_grad.nbasis, lr_grad.nspin);
    }
    std::string reference_xc = lr_grad.dft_functional;
    if (reference_xc == "default")
    {
        reference_xc = lr_grad.ucell.atoms[0].ncpp.xc_func;
    }
    validate_nac_functionals(reference_xc, lr_grad.xc_kernel);
    for (const int state : request.state_pairs)
    {
        if (state > 0 && !(nac_batch.omega_ry(channel, state - 1) > 0.0))
        {
            ModuleBase::WARNING_QUIT(
                "LR::run_nac_requests", "Analytic NAC requires positive requested excitation energies");
        }
    }
}
} // namespace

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
    std::vector<double> residuals = nac_eigenpair_residuals(hamiltonian, tda_amp, omega_ry, nloc, nstates);
    if (rank == 0)
    {
        print_nac_eigenpairs(output, ionic_step, spin_name, omega_ry, residuals);
    }
    return residuals;
}

template <typename T>
void run_nac_requests(const NacvInputs<T> &nac_batch, int ionic_step)
{
    (void)ionic_step;
    if (!nac_batch.request.state_pairs.empty())
    {
        ModuleBase::WARNING_QUIT(
            "LR::run_nac_requests", "Analytic auxiliary TDA NAC is implemented for real Gamma orbitals only");
    }
}

template <>
void run_nac_requests<double>(const NacvInputs<double> &nac_batch, int ionic_step)
{
    const NacvTimerScope timer("LR", "run_nac_requests");
    try
    {
        validate_nac_data(nac_batch);
    }
    catch (const std::invalid_argument &error)
    {
        ModuleBase::WARNING_QUIT("LR::run_nac_requests", error.what());
    }
    const NacvRequest &request = nac_batch.request;
    const int channel = request.spin_name == "triplet" ? 1 : 0;
    const GradientInputs<double> &lr_grad = nac_batch.lr_grad;
    const ForceSettings settings{
        lr_grad.nspin, lr_grad.test_force, request.local_potential, request.hartree_potential, lr_grad.dft_functional};
#ifdef __EXX
    LR_Force<double> force_terms(
        lr_grad.ucell, lr_grad.kv.kvec_d, lr_grad.pmat, nac_batch.density_basis, nac_batch.smooth_basis,
        nac_batch.local_potential, nac_batch.structure_factor, lr_grad.gd, nac_batch.two_center, settings, lr_grad.ofs,
        lr_grad.exx_lri, lr_grad.hybrid_alpha);
#else
    LR_Force<double> force_terms(
        lr_grad.ucell, lr_grad.kv.kvec_d, lr_grad.pmat, nac_batch.density_basis, nac_batch.smooth_basis,
        nac_batch.local_potential, nac_batch.structure_factor, lr_grad.gd, nac_batch.two_center, settings, lr_grad.ofs);
#endif
    const NacvResponseControls controls{request.cg_tol, request.cg_maxiter};
    NacvResponse z_resp(lr_grad, channel, nac_batch.open_shell, request.z_solver, controls);

    for (std::size_t pair = 0; pair < request.state_pairs.size(); pair += 2)
    {
        const int bra = request.state_pairs[pair];
        const int ket = request.state_pairs[pair + 1];
        const NacvResult coupling = evaluate_nac_pair(nac_batch, bra, ket, channel, force_terms, z_resp);
        if (lr_grad.my_rank == 0)
        {
            print_nac_result(lr_grad.ofs, coupling, ionic_step, bra, ket, request.spin_name);
        }
    }
}

template void run_nac_requests<std::complex<double>>(const NacvInputs<std::complex<double>> &nac_batch, int ionic_step);

template std::vector<double> collect_nac_eigenpairs<double, HamiltLR<double>>(
    const HamiltLR<double> &hamiltonian,
    const double *tda_amp,
    const double *omega_ry,
    int nloc,
    int nstates,
    bool need_nac,
    int ionic_step,
    const std::string &spin_name,
    int rank,
    std::ostream &output);

template std::vector<double> collect_nac_eigenpairs<double, HamiltULR<double>>(
    const HamiltULR<double> &hamiltonian,
    const double *tda_amp,
    const double *omega_ry,
    int nloc,
    int nstates,
    bool need_nac,
    int ionic_step,
    const std::string &spin_name,
    int rank,
    std::ostream &output);

template std::vector<double> collect_nac_eigenpairs<std::complex<double>, HamiltLR<std::complex<double>>>(
    const HamiltLR<std::complex<double>> &hamiltonian,
    const std::complex<double> *tda_amp,
    const double *omega_ry,
    int nloc,
    int nstates,
    bool need_nac,
    int ionic_step,
    const std::string &spin_name,
    int rank,
    std::ostream &output);

template std::vector<double> collect_nac_eigenpairs<std::complex<double>, HamiltULR<std::complex<double>>>(
    const HamiltULR<std::complex<double>> &hamiltonian,
    const std::complex<double> *tda_amp,
    const double *omega_ry,
    int nloc,
    int nstates,
    bool need_nac,
    int ionic_step,
    const std::string &spin_name,
    int rank,
    std::ostream &output);

} // namespace LR
