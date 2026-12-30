/** @file nacv_tools.cpp
 * @brief Assemble NAC results and report pair and eigenvalue diagnostics.
 */
#include "nacv_tools.h"
#include "source_base/parallel_cell.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "utils/lr_util.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace LR
{
NacvTimerScope::NacvTimerScope(const char *module_label, const char *function_label)
    : module_label_(module_label), function_label_(function_label)
{
    ModuleBase::timer::start(module_label_, function_label_);
}
NacvTimerScope::~NacvTimerScope() { ModuleBase::timer::end(module_label_, function_label_); }
} // namespace LR

namespace LR
{
void validate_nac_surfaces(const std::vector<int> &pairs, int nstates)
{
    for (const int state : pairs)
    {
        if (state > nstates)
        {
            throw std::invalid_argument("lr_nac_pairs exceeds the resolved number of LR states");
        }
    }
}

void validate_nac_window(int occupied, int virtuals, int basis)
{
    if (occupied <= 0 || virtuals <= 0 || basis <= occupied || virtuals != basis - occupied)
    {
        throw std::invalid_argument("Analytic NAC requires the complete occupied/virtual orbital window");
    }
}

void validate_nac_occupations(
    const ModuleBase::matrix &weights,
    int occupied,
    int basis,
    int spin_channels)
{
    if ((spin_channels != 1 && spin_channels != 2) || occupied <= 0 || occupied >= basis ||
        weights.nr != spin_channels || weights.nc != basis)
    {
        throw std::invalid_argument("Analytic NAC requires complete closed-shell Gamma occupation weights");
    }
    const double full_weight = 2.0 / spin_channels;
    const double roundoff = 64.0 * std::numeric_limits<double>::epsilon() * full_weight;
    for (int spin = 0; spin < spin_channels; ++spin)
    {
        for (int band = 0; band < basis; ++band)
        {
            double expected = 0.0;
            if (band < occupied)
            {
                expected = full_weight;
            }
            const double actual = weights(spin, band);
            const double occupation_error = actual - expected;
            if (!std::isfinite(actual) || std::abs(occupation_error) > roundoff)
            {
                throw std::invalid_argument(
                    "Analytic auxiliary TDA NAC requires integer closed-shell occupations; "
                    "fractional-occupation response is not implemented");
            }
        }
    }
}

void validate_nac_occupations(const ModuleBase::matrix &weights, const std::vector<int> &occupied, int basis)
{
    if (occupied.size() != 2 || weights.nr != 2 || weights.nc != basis)
    {
        throw std::invalid_argument("Unrestricted analytic NAC requires two complete spin occupation rows");
    }
    const double roundoff = 64.0 * std::numeric_limits<double>::epsilon();
    for (int spin = 0; spin < 2; ++spin)
    {
        if (occupied[spin] <= 0 || occupied[spin] >= basis)
        {
            throw std::invalid_argument("Unrestricted analytic NAC requires occupied and virtual bands in both spins");
        }
        for (int band = 0; band < basis; ++band)
        {
            double expected = 0.0;
            if (band < occupied[spin])
            {
                expected = 1.0;
            }
            const double actual = weights(spin, band);
            const double occupation_error = actual - expected;
            if (!std::isfinite(actual) || std::abs(occupation_error) > roundoff)
            {
                throw std::invalid_argument("Unrestricted analytic NAC requires integer spin occupations");
            }
        }
    }
}

void validate_nac_functionals(const std::string &reference_xc, const std::string &response_xc)
{
    const std::string reference = LR_Util::canonical_xc_name(reference_xc);
    const std::string response = LR_Util::canonical_xc_name(response_xc);
    const bool reference_supported = LR_Util::has_local_xc(reference) || reference == "hf" || reference == "none";
    const bool response_supported = LR_Util::has_local_xc(response) || response == "hf" || response == "rpa";
    if (!reference_supported || !response_supported)
    {
        throw std::invalid_argument("Analytic NAC requires implemented KS orbital-response and LR XC derivatives");
    }
}

double nacv_gap_resolution(
    double bra_energy,
    double ket_energy,
    double bra_residual,
    double ket_residual)
{
    const double bra_magnitude = std::abs(bra_energy);
    const double ket_magnitude = std::abs(ket_energy);
    const double energy_scale = std::max(bra_magnitude, ket_magnitude);
    const double roundoff_resolution = 16.0 * std::numeric_limits<double>::epsilon() * energy_scale;
    const double resolution = bra_residual + ket_residual + roundoff_resolution;
    return resolution;
}

/**
 * @brief Form raw/ETF numerators and divide only electronically resolved gaps.
 * @param[in,out] pair_nac Pair gap in Ry and AO connection; output matrices are reset.
 * @param[in] force_correction Pair force contraction, atom-major nat-by-3 in Ry/bohr.
 * @param[in] resolution Nonnegative gap-resolution bound in Ry.
 * @details Numerators retain Ry/bohr; resolved vectors have units bohr^-1.
 * Unresolved divided vectors remain zero and their finite numerators are retained.
 */
void assemble_nacv_result(NacvResult &pair_nac, const ModuleBase::matrix &force_correction, double resolution)
{
    const double gap = pair_nac.gap_rydberg;
    const int atoms = force_correction.nr;
    pair_nac.raw.create(atoms, 3);
    pair_nac.etf.create(atoms, 3);
    pair_nac.numerator_raw.create(atoms, 3);
    pair_nac.numerator_etf.create(atoms, 3);
    pair_nac.gap_resolved = std::abs(gap) > resolution;
    for (int atom = 0; atom < force_correction.nr; ++atom)
    {
        for (int axis = 0; axis < 3; ++axis)
        {
            const double etf_numerator = -force_correction(atom, axis);
            const double connection = pair_nac.ao_connection(atom, axis);
            const double raw_numerator = etf_numerator + gap * connection;
            if (!std::isfinite(connection) || !std::isfinite(etf_numerator) || !std::isfinite(raw_numerator))
            {
                ModuleBase::WARNING_QUIT(
                    "LR::assemble_nacv_result", "Analytic auxiliary TDA NAC produced a nonfinite numerator");
            }
            pair_nac.numerator_etf(atom, axis) = etf_numerator;
            pair_nac.numerator_raw(atom, axis) = raw_numerator;
            if (pair_nac.gap_resolved)
            {
                pair_nac.etf(atom, axis) = etf_numerator / gap;
                pair_nac.raw(atom, axis) = raw_numerator / gap;
                if (!std::isfinite(pair_nac.etf(atom, axis)) || !std::isfinite(pair_nac.raw(atom, axis)))
                {
                    ModuleBase::WARNING_QUIT(
                        "LR::assemble_nacv_result", "Resolved analytic NAC division produced a nonfinite vector");
                }
            }
        }
    }
}

std::vector<double> normalize_nac_residuals(std::vector<double> &norm_sums)
{
    const int reduction_count = static_cast<int>(norm_sums.size());
    if (reduction_count > 0)
    {
        const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
        domain.sum(norm_sums.data(), reduction_count);
    }
    const int nstates = reduction_count / 2;
    std::vector<double> residuals(nstates);
    for (int state = 0; state < nstates; ++state)
    {
        const double residual_square = norm_sums[2 * state];
        const double norm_square = norm_sums[2 * state + 1];
        if (!std::isfinite(residual_square) || !std::isfinite(norm_square) || norm_square <= 0.0)
        {
            ModuleBase::WARNING_QUIT("LR::normalize_nac_residuals", "Invalid LR eigenpair residual for analytic NAC");
        }
        const double normalized_square = residual_square / norm_square;
        residuals[state] = std::sqrt(normalized_square);
    }
    return residuals;
}

void print_nac_eigenpairs(
    std::ostream &output,
    int rank,
    int ionic_step,
    const std::string &spin_name,
    const double *energies_ry,
    const std::vector<double> &residuals_ry)
{
    int write_failed = 0;
    if (rank == 0)
    {
        const std::streamsize precision = output.precision();
        const std::ios::fmtflags flags = output.flags();
        output << std::scientific << std::setprecision(17);
        for (std::size_t state = 0; state < residuals_ry.size(); ++state)
        {
            output << "LR_EIGENPAIR " << ionic_step << ' ' << spin_name << ' ' << state + 1 << ' '
                   << 0.5 * energies_ry[state] << ' ' << 0.5 * residuals_ry[state] << '\n';
        }
        output.flags(flags);
        output.precision(precision);
        output.flush();
        write_failed = !output.good();
    }
    const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
    if (domain.max(write_failed) != 0)
    {
        ModuleBase::WARNING_QUIT("LR::print_nac_eigenpairs", "Could not write LR eigenpair diagnostics");
    }
}

void reverse_nac_pair(NacvResult &pair_nac)
{
    pair_nac.gap_rydberg = -pair_nac.gap_rydberg;
    pair_nac.raw *= -1.0;
    pair_nac.etf *= -1.0;
    pair_nac.ao_connection *= -1.0;
}

void print_nac_result(
    std::ostream &output,
    int rank,
    const NacvResult &pair_nac,
    int ionic_step,
    int bra_state,
    int ket_state,
    const std::string &spin_name)
{
    int write_failed = 0;
    if (rank == 0)
    {
        const std::streamsize precision = output.precision();
        const std::ios::fmtflags flags = output.flags();
        output << std::scientific << std::setprecision(17);
        const double gap_hartree = 0.5 * pair_nac.gap_rydberg;
        output << "NACV_BEGIN " << ionic_step << ' ' << bra_state << ' ' << ket_state << ' ' << spin_name << ' '
               << pair_nac.gap_resolved << ' ' << gap_hartree << '\n';
        output << "NACV_DEFINITION auxiliary_TDA_determinant raw_and_ETF\n";
        for (int atom = 0; atom < pair_nac.raw.nr; ++atom)
        {
            for (int axis = 0; axis < 3; ++axis)
            {
                output << "NACV_COMPONENT " << atom << ' ' << axis << ' ' << pair_nac.raw(atom, axis) << ' '
                       << pair_nac.etf(atom, axis) << ' ' << pair_nac.ao_connection(atom, axis) << ' '
                       << 0.5 * pair_nac.numerator_raw(atom, axis) << ' ' << 0.5 * pair_nac.numerator_etf(atom, axis)
                       << '\n';
            }
        }
        output << "NACV_END\n";
        output.flags(flags);
        output.precision(precision);
        output.flush();
        write_failed = !output.good();
    }
    const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
    if (domain.max(write_failed) != 0)
    {
        ModuleBase::WARNING_QUIT("LR::print_nac_result", "Could not write the analytic NAC record");
    }
}
} // namespace LR
