#include "band_window.h"

#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_base/module_parallel/para_band_output.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace elecstate
{
namespace
{

// Each record stores global k, weight, direct coordinates, spin, eigenvalues, and occupations.
const int record_metadata_size = 6;
const int max_reported_kpoints = 4;

std::vector<double> gather_band_window_records(const ModuleBase::matrix& ekb,
                                               const ModuleBase::matrix& wg,
                                               const K_Vectors* klist,
                                               const int global_nbands,
                                               bool& is_root)
{
    const Parallel::ParaBandOutput band_output(ekb.nc, global_nbands, Parallel::make_band_world());
    const ModuleBase::matrix local_ekb = band_output.gather_matrix(ekb);
    const ModuleBase::matrix local_wg = band_output.gather_matrix(wg);

    const int record_size = record_metadata_size + 2 * global_nbands;
    const int nkstot = klist->get_nkstot();
    std::vector<double> gathered(static_cast<std::size_t>(nkstot) * record_size, 0.0);
    const bool contribute = klist->para_k.rank_in_pool == 0 && band_output.band_group() == 0;
    // The representative rank of pool 0 is the global root.
    is_root = contribute && klist->para_k.my_pool == 0;
    if (contribute)
    {
        for (int ik = 0; ik < ekb.nr; ++ik)
        {
            const int global_k = klist->ik2iktot[ik];
            const std::size_t record_start = static_cast<std::size_t>(global_k) * record_size;
            gathered[record_start] = static_cast<double>(global_k);
            gathered[record_start + 1] = klist->wk[ik];
            gathered[record_start + 2] = klist->kvec_d[ik].x;
            gathered[record_start + 3] = klist->kvec_d[ik].y;
            gathered[record_start + 4] = klist->kvec_d[ik].z;
            gathered[record_start + 5] = static_cast<double>(klist->isk[ik]);
            for (int ib = 0; ib < global_nbands; ++ib)
            {
                gathered[record_start + record_metadata_size + ib] = local_ekb(ik, ib);
                gathered[record_start + record_metadata_size + global_nbands + ib] = local_wg(ik, ib);
            }
        }
    }
    const int gathered_size = static_cast<int>(gathered.size());
    Parallel_Reduce::reduce_all(gathered.data(), gathered_size);
    return gathered;
}

} // namespace

std::pair<int, int> analyze_band_window(const std::vector<double>& records,
                                        const int nkstot,
                                        const int nbands,
                                        const int nspin,
                                        const double smearing_sigma,
                                        const bool converged,
                                        const Efermi& efermi,
                                        std::ostream& warning_details,
                                        std::ostream& info_details)
{
    if (nkstot <= 0 || nbands <= 0)
    {
        ModuleBase::WARNING_QUIT("analyze_band_window", "k-point and band counts must be positive");
    }
    if (nspin != 1 && nspin != 2 && nspin != 4)
    {
        ModuleBase::WARNING_QUIT("analyze_band_window", "nspin must be 1, 2, or 4");
    }

    const int record_size = record_metadata_size + 2 * nbands;
    if (records.size() % static_cast<std::size_t>(record_size) != 0)
    {
        ModuleBase::WARNING_QUIT("analyze_band_window", "inconsistent band-window record size");
    }

    const double empty_occ_thr = 1.0e-4;
    const double partial_occ_thr = 1.0e-3;
    const double full_occ_thr = 0.99;
    const double degeneracy_thr = std::max(1.0e-4 / ModuleBase::Ry_to_eV, 0.1 * smearing_sigma);
    int warning_count = 0;
    int info_count = 0;
    std::vector<int> record_index(nkstot, -1);
    for (std::size_t record_start = 0; record_start < records.size(); record_start += record_size)
    {
        const int global_k = static_cast<int>(records[record_start]);
        if (global_k < 0 || global_k >= nkstot || record_index[global_k] >= 0)
        {
            ModuleBase::WARNING_QUIT("analyze_band_window", "invalid or duplicate global k-point record");
        }
        record_index[global_k] = static_cast<int>(record_start / record_size);
    }
    if (std::find(record_index.begin(), record_index.end(), -1) != record_index.end())
    {
        ModuleBase::WARNING_QUIT("analyze_band_window", "incomplete distributed band-window data");
    }

    for (int global_k = 0; global_k < nkstot; ++global_k)
    {
        const std::size_t record_start = static_cast<std::size_t>(record_index[global_k]) * record_size;
        const double weight = records[record_start + 1];
        if (weight <= 0.0)
        {
            continue;
        }

        const std::size_t top_energy = record_start + record_metadata_size + nbands - 1;
        const std::size_t top_occupation = top_energy + nbands;
        // K_Vectors::wk already includes the spin-degeneracy normalization.
        const double normalized_occupation = records[top_occupation] / weight;
        if (normalized_occupation <= empty_occ_thr)
        {
            continue;
        }

        const bool partial = normalized_occupation < full_occ_thr;
        const bool warn = !converged || (normalized_occupation > partial_occ_thr && partial);
        int first_band = nbands - 1;
        while (first_band > 0)
        {
            const std::size_t current_energy = record_start + record_metadata_size + first_band;
            const double splitting = std::abs(records[current_energy - 1] - records[current_energy]);
            if (splitting > degeneracy_thr)
            {
                break;
            }
            --first_band;
        }
        const bool report_full = converged && !partial && first_band < nbands - 1;
        if (!warn && !report_full)
        {
            continue;
        }

        std::ostream* details = &info_details;
        if (warn)
        {
            ++warning_count;
            details = &warning_details;
            if (warning_count == 1)
            {
                warning_details << "[BAND-WINDOW WARNING]\n";
                if (!converged)
                {
                    warning_details << "SCF did not converge, and the highest computed band has non-negligible occupation.\n";
                }
                warning_details << "The current band window may truncate occupied states.\n"
                                << "The continuation outside the computed window is unknown.\n\n";
            }
            if (warning_count > max_reported_kpoints)
            {
                continue;
            }
        }
        else
        {
            ++info_count;
            if (info_count == 1)
            {
                info_details << "[BAND-WINDOW INFO]\n"
                             << "The highest computed band is occupied and belongs to a near-degenerate group reaching the "
                                "NBANDS boundary.\n"
                             << "The current spectrum alone cannot establish whether this group continues into uncomputed "
                                "states.\n\n";
            }
            if (info_count > max_reported_kpoints)
            {
                continue;
            }
        }

        const int spin = static_cast<int>(records[record_start + 5]);
        int kpoint_index = global_k + 1;
        if (nspin == 2 && spin == 1)
        {
            kpoint_index = global_k + 1 - nkstot / 2;
        }
        const double fermi_energy = efermi.get_efval(spin);

        *details << "spin=" << spin + 1 << ", k-point=" << kpoint_index << ", direct=(" << std::fixed
                 << std::setprecision(3) << records[record_start + 2] << "," << records[record_start + 3] << ","
                 << records[record_start + 4] << ")\n";
        *details << "Highest computed band: " << nbands << "\n";
        *details << std::setprecision(6) << "Band energy: " << records[top_energy] * ModuleBase::Ry_to_eV << " eV\n";
        *details << "Fermi energy: " << fermi_energy * ModuleBase::Ry_to_eV << " eV\n";
        *details << "Weighted occupation: " << records[top_occupation] << "\n";
        *details << "Normalized occupation: " << normalized_occupation << "\n";
        if (first_band < nbands - 1)
        {
            *details << "Boundary group: bands " << first_band + 1 << "-" << nbands << "\n";
        }
        if (partial)
        {
            *details << "The highest computed band is partially occupied.\n";
        }
        *details << "\n";
    }

    if (warning_count > max_reported_kpoints)
    {
        warning_details << warning_count - max_reported_kpoints
                        << " additional affected k-point(s) omitted from this summary.\n\n";
    }
    if (warning_count > 0)
    {
        warning_details << "Increase NBANDS and repeat the calculation.\n"
                        << "Compare the occupations of the existing bands and the newly included states, especially near "
                           "the Fermi level.\n"
                        << "Repeat this check until no occupied state reaches the band-window boundary, and verify that "
                           "the density and total energy are stable.\n";
    }
    if (info_count > max_reported_kpoints)
    {
        info_details << info_count - max_reported_kpoints
                     << " additional affected k-point(s) omitted from this summary.\n\n";
    }
    if (info_count > 0)
    {
        info_details << "Consider a verification calculation with more bands.\n"
                     << "Compare the occupations of the shared states and the newly included states before deciding "
                        "whether the current NBANDS is sufficient.\n";
    }
    return std::make_pair(warning_count, info_count);
}

void report_band_window(const ElecState* pelec,
                        const Input_para& input,
                        const bool converged,
                        std::ostream& running_log,
                        std::ostream& warning_log,
                        std::ostream& screen_log)
{
    const bool scf_calculation = input.calculation == "scf" || input.calculation == "relax"
                                 || input.calculation == "cell-relax" || input.calculation == "md";
    if (!scf_calculation || input.esolver_type != "ksdft" || input.smearing_method == "fixed")
    {
        return;
    }
    if (pelec == nullptr || input.nbands <= 0)
    {
        ModuleBase::WARNING_QUIT("report_band_window", "invalid band-window diagnostic input");
    }
    if (pelec->skip_weights)
    {
        return;
    }
    if (pelec->klist == nullptr)
    {
        ModuleBase::WARNING_QUIT("report_band_window", "invalid band-window diagnostic input");
    }

    bool is_root = false;
    const std::vector<double> records = gather_band_window_records(pelec->ekb, pelec->wg, pelec->klist,
                                                                    input.nbands, is_root);
    std::ostringstream warning_details;
    std::ostringstream info_details;
    const std::pair<int, int> counts = analyze_band_window(records,
                                                           pelec->klist->get_nkstot(),
                                                           input.nbands,
                                                           input.nspin,
                                                           input.smearing_sigma,
                                                           converged,
                                                           pelec->eferm,
                                                           warning_details,
                                                           info_details);
    if (!is_root)
    {
        return;
    }
    if (counts.first > 0)
    {
        screen_log << "[BAND-WINDOW WARNING] Occupied states reach the NBANDS boundary at " << counts.first
                   << " k-point(s).\n"
                   << "The current band window may be incomplete. See the running log and warning log for details.\n"
                   << "Increase NBANDS and compare the occupations of existing and newly included states.\n"
                   << std::flush;
        warning_log << warning_details.str() << std::flush;
        running_log << warning_details.str();
    }
    if (counts.first > 0 && counts.second > 0)
    {
        running_log << "\n";
    }
    if (counts.second > 0)
    {
        running_log << info_details.str();
    }
    running_log << std::flush;
}
} // namespace elecstate
