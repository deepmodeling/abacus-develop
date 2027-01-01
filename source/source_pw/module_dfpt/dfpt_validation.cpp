#include "dfpt_validation.h"

#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

namespace ModuleDFPT
{

void validate_response_symmetry(const ModuleBase::Vector3<double> &q_fractional, bool ibz_requested)
{
    if (ibz_requested && !is_gamma_q(q_fractional))
    {
        ModuleBase::WARNING_QUIT(
            "DFPT", "non-Gamma response symmetry requires the original uniform Monkhorst-Pack mesh; "
                    "this k list cannot supply a complete response mesh. Use a uniform mesh or use symmetry -1");
    }
}

void validate_scf_convergence(bool converged)
{
    if (!converged)
    {
        ModuleBase::WARNING_QUIT(
            "DFPT", "the ground-state SCF did not converge; DFPT requires a converged ground state");
    }
}

void validate_insulating_occupations(const ModuleBase::matrix &weights, const ModuleBase::matrix &eigenvalues)
{
    if (weights.nr == 0 || weights.nc == 0)
    {
        return;
    }
    if (weights.nr != eigenvalues.nr || weights.nc != eigenvalues.nc)
    {
        ModuleBase::WARNING_QUIT("DFPT", "occupation and eigenvalue matrix shapes differ");
    }
    const double fraction_tolerance = 1.0e-3; ///< negligible smearing tails relative to the full k weight
    const double gap_floor = 1.0e-10;         ///< Ry: resolve the occupied/empty boundary above numerical degeneracy
    double highest_occupied = -std::numeric_limits<double>::infinity();
    double lowest_empty = std::numeric_limits<double>::infinity();
    for (int ik = 0; ik < weights.nr; ++ik)
    {
        const double reference = weights(ik, 0);
        if (!std::isfinite(reference) || reference < 0.0)
        {
            ModuleBase::WARNING_QUIT("DFPT", "invalid reference occupation");
        }
        if (reference == 0.0)
        {
            // The projector still reads these weights, but this k point
            // contributes no eigenvalues to the insulating gap.
            for (int ib = 1; ib < weights.nc; ++ib)
            {
                if (!std::isfinite(weights(ik, ib)))
                {
                    ModuleBase::WARNING_QUIT("DFPT", "invalid band occupation at zero k weight");
                }
            }
            continue;
        }
        double occupied_edge = -std::numeric_limits<double>::infinity();
        double empty_edge = std::numeric_limits<double>::infinity();
        for (int ib = 0; ib < weights.nc; ++ib)
        {
            const double weight = weights(ik, ib);
            const double energy = eigenvalues(ik, ib);
            if (!std::isfinite(weight) || !std::isfinite(energy) || weight < 0.0)
            {
                ModuleBase::WARNING_QUIT("DFPT", "invalid band occupation or eigenvalue");
            }
            const double fraction = weight / reference;
            if (fraction > fraction_tolerance && fraction < 1.0 - fraction_tolerance)
            {
                ModuleBase::WARNING_QUIT("DFPT", "fractional band occupation: metallic DFPT is not supported");
            }
            // Match the majority classifier used by the occupied projector.
            if (fraction > 0.5)
            {
                occupied_edge = std::max(occupied_edge, energy);
            }
            else
            {
                empty_edge = std::min(empty_edge, energy);
            }
        }
        if (empty_edge - occupied_edge <= gap_floor)
        {
            std::ostringstream message;
            message << "the occupied/empty gap at k index " << ik + 1 << " is " << empty_edge - occupied_edge
                    << " Ry; DFPT requires an insulating occupied subspace. Fixed occupations cannot split a "
                       "degenerate band multiplet; check the cutoff and the ground-state band structure.";
            ModuleBase::WARNING_QUIT("DFPT", message.str());
        }
        highest_occupied = std::max(highest_occupied, occupied_edge);
        lowest_empty = std::min(lowest_empty, empty_edge);
    }
    if (lowest_empty - highest_occupied <= gap_floor)
    {
        ModuleBase::WARNING_QUIT("DFPT", "the occupied/empty indirect gap is closed; metallic DFPT is not supported");
    }
}

int response_band_count(int requested, int occupied, int capacity)
{
    if (occupied < 1 || requested < occupied || capacity < occupied)
    {
        return 0;
    }
    return std::min(requested, capacity);
}

std::string response_spectrum_error(const std::vector<std::vector<double>> &spectra, int occupied)
{
    if (occupied < 1 || spectra.empty())
    {
        return "missing occupied response spectrum";
    }
    double highest_occupied = -std::numeric_limits<double>::infinity();
    double lowest_empty = std::numeric_limits<double>::infinity();
    for (const std::vector<double> &row : spectra)
    {
        const int size = static_cast<int>(row.size());
        if (size < occupied)
        {
            return "response spectrum has fewer states than occupied bands";
        }
        for (int band = 0; band < size; ++band)
        {
            const double energy = row[band];
            if (!std::isfinite(energy))
            {
                return "nonfinite response eigenvalue";
            }
            if (band < occupied)
            {
                highest_occupied = std::max(highest_occupied, energy);
            }
            else
            {
                lowest_empty = std::min(lowest_empty, energy);
            }
        }
    }
    const double gap_floor = 1.0e-10; // Same insulating boundary as the ground-state validator, in Ry.
    if (lowest_empty - highest_occupied <= gap_floor)
    {
        return "the occupied/empty gap across k and k+q spectra is closed";
    }
    return {};
}

} // namespace ModuleDFPT
