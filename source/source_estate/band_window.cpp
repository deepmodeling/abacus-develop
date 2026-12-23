#include "band_window.h"

#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_base/module_parallel/para_band_output.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numeric>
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
    const Parallel::ParaWorld band_world = Parallel::make_band_world();
    const Parallel::ParaWorld pw_world = Parallel::make_pw_world();
    const Parallel::ParaBandOutput band_output(ekb.nc, global_nbands, band_world);
    const ModuleBase::matrix local_ekb = band_output.gather_matrix(ekb);
    const ModuleBase::matrix local_wg = band_output.gather_matrix(wg);

    const int record_size = record_metadata_size + 2 * global_nbands;
    std::vector<double> local_records;
    const bool contribute = pw_world.rank() == 0 && band_world.rank() == 0;
    if (contribute)
    {
        local_records.reserve(static_cast<std::size_t>(ekb.nr) * record_size);
        for (int ik = 0; ik < ekb.nr; ++ik)
        {
            local_records.push_back(static_cast<double>(klist->ik2iktot[ik]));
            local_records.push_back(klist->wk[ik]);
            local_records.push_back(klist->kvec_d[ik].x);
            local_records.push_back(klist->kvec_d[ik].y);
            local_records.push_back(klist->kvec_d[ik].z);
            local_records.push_back(static_cast<double>(klist->isk[ik]));
            for (int ib = 0; ib < global_nbands; ++ib)
            {
                local_records.push_back(local_ekb(ik, ib));
            }
            for (int ib = 0; ib < global_nbands; ++ib)
            {
                local_records.push_back(local_wg(ik, ib));
            }
        }
    }

#ifdef __MPI
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("band_window", MPI_COMM_WORLD);
#else
    const Parallel::ParaWorld world = Parallel::ParaWorld::serial("band_window");
#endif
    int local_count = static_cast<int>(local_records.size());
    std::vector<int> counts(world.size(), 0);
    Parallel::allgather_int(local_count, counts.data(), world);
    std::vector<int> offsets(world.size(), 0);
    for (int rank = 1; rank < world.size(); ++rank)
    {
        offsets[rank] = offsets[rank - 1] + counts[rank - 1];
    }
    const int total_count = std::accumulate(counts.begin(), counts.end(), 0);
    std::vector<double> gathered(static_cast<std::size_t>(total_count), 0.0);
    Parallel::allgatherv_double(local_records.data(),
                                local_count,
                                gathered.data(),
                                counts.data(),
                                offsets.data(),
                                world);
    is_root = world.rank() == 0;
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
        double fermi_energy = efermi.ef;
        if (efermi.two_efermi)
        {
            fermi_energy = spin == 0 ? efermi.ef_up : efermi.ef_dw;
        }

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
